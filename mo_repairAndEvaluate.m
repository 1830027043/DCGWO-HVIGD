function [WolfPops, Tracks, ConsVec, DataCell, F] = mo_repairAndEvaluate(WolfPops, UAV)
% mo_repairAndEvaluate
% 修复(自适应轮数 + 锁住已可行解) -> 端点纳入的几何平滑(不增点) -> 评价

%----------------- 参数设置 -----------------%
maxLoopsCap = 5;     % 自适应上限（1~5）
smoothIter  = 12;
alpha_mid   = 0.55;
alpha_end   = 0.77;
anchor_w    = 0.22;
anchor_end  = 0.22;

% 检查是否高度一致（用于调整平滑参数）
is_height_consistent = true;
if UAV.PointDim >= 3
    for u = 1:UAV.num
        if abs(UAV.S(u,3) - UAV.G(u,3)) > 1e-6
            is_height_consistent = false;
            break;
        end
    end
end

% 高度一致时增强平滑
if is_height_consistent
    smoothIter = 18;  % 增加平滑迭代次数
    alpha_mid = 0.65; % 增强中间点平滑
    alpha_end = 0.82; % 增强端点平滑
end

nAgents = size(WolfPops.Pos, 1);

%==============================================================
% 1) 修复：自适应轮数 + 锁住好解（避免修坏）
%==============================================================
% 先做一轮检测，计算每个 agent 的问题点比例 -> 分配修复轮数
Tracks_pre = Pops2Tracks(WolfPops, UAV);

ProbPoints0   = cell(nAgents,1);
ratioProb     = zeros(nAgents,1);
anyProbAgent  = false(nAgents,1);

for i = 1:nAgents
    rep = TrackDetect(Tracks_pre{i}, UAV);
    ProbPoints0{i} = rep.ProbPoint;

    [ratioProb(i), anyProbAgent(i)] = calcProbRatio(ProbPoints0{i}, UAV);
end

% 映射到 1~5 轮：ratio 越大，轮数越多
% 经验：ratio >= 0.35 说明问题点很多，给到上限 5；ratio 很小给 1~2
targetLoops = zeros(nAgents,1);
for i = 1:nAgents
    x = min(max(ratioProb(i) / 0.35, 0), 1);  % 0~1
    targetLoops(i) = 1 + floor((maxLoopsCap-1) * x); % 1..maxLoopsCap
end
maxLoops = max(targetLoops);
maxLoops = max(1, min(maxLoops, maxLoopsCap));

% active=true 表示还需要修复
active = anyProbAgent;

% 第1轮先按 ProbPoints0 修一次（仅对 active 的修）
ProbPoints = cell(nAgents,1);
for i = 1:nAgents
    if active(i)
        ProbPoints{i} = ProbPoints0{i};
    else
        ProbPoints{i} = makeAllFalseProb(UAV);
    end
end
[WolfPops, Tracks] = BoundAdjust(WolfPops, ProbPoints, UAV);

% 后续轮：仅对仍 active 且 lp <= targetLoops(i) 的 agent 修
for lp = 2:maxLoops
    if ~any(active)
        break;
    end

    Tracks_pre = Pops2Tracks(WolfPops, UAV);
    ProbPoints = cell(nAgents,1);

    for i = 1:nAgents
        if ~active(i) || lp > targetLoops(i)
            ProbPoints{i} = makeAllFalseProb(UAV);
            continue;
        end

        rep = TrackDetect(Tracks_pre{i}, UAV);
        ProbPoints{i} = rep.ProbPoint;

        % 如果已无问题点，锁住
        [~, hasProb] = calcProbRatio(ProbPoints{i}, UAV);
        if ~hasProb
            active(i) = false;
            ProbPoints{i} = makeAllFalseProb(UAV);
        end
    end

    [WolfPops, Tracks] = BoundAdjust(WolfPops, ProbPoints, UAV);
end

%==============================================================
% 2) 平滑：把 S/G 纳入链条做“端点固定的弹性带”
%==============================================================
for agent = 1:nAgents
    tr = Tracks{agent};
    for u = 1:UAV.num
        P = tr.P{u};  % dim×K
        P_s = smoothWithEndpoints(P, UAV.S(u,1:UAV.PointDim).', UAV.G(u,1:UAV.PointDim).', ...
                                  smoothIter, alpha_mid, alpha_end, anchor_w, anchor_end);
        P_s = clampPoints(P_s, UAV, u);
        tr.P{u} = P_s;
    end
    Tracks{agent} = tr;
end

%==============================================================
% 2.5) 平滑后的 Tracks -> 回写 WolfPops.Pos（接回反馈链）
%==============================================================
UAVnum = UAV.num;
dim    = UAV.PointDim;

% 保留原速度段（最后 UAVnum 列）
v_tail = WolfPops.Pos(:, end-UAVnum+1:end);

% 重新拼接轨迹段
pos_head_len = 0;
for u = 1:UAVnum
    pos_head_len = pos_head_len + dim * UAV.PointNum(u);
end
pos_head = zeros(nAgents, pos_head_len);

for agent = 1:nAgents
    row = [];
    tr = Tracks{agent};
    for u = 1:UAVnum
        Pu = tr.P{u}; % dim×PointNum
        Pn = UAV.PointNum(u);

        % 防御：尺寸不对则裁剪/补齐
        if size(Pu,1) ~= dim
            Pu = Pu(1:min(size(Pu,1),dim),:);
            if size(Pu,1) < dim
                Pu = [Pu; repmat(Pu(end,:), dim-size(Pu,1), 1)];
            end
        end
        if size(Pu,2) ~= Pn
            if size(Pu,2) > Pn
                Pu = Pu(:,1:Pn);
            else
                Pu = [Pu, repmat(Pu(:,end), 1, Pn-size(Pu,2))];
            end
        end

        row = [row, Pu(:)'];
    end
    pos_head(agent,:) = row;
end

WolfPops.Pos = [pos_head, v_tail];
WolfPops.Pos = min(max(WolfPops.Pos, WolfPops.lb), WolfPops.ub);

%==============================================================
% 3) 评价：调用 ObjFunMO
%==============================================================
F        = zeros(nAgents, 4);
ConsVec  = zeros(nAgents, 1);
DataCell = cell(nAgents, 1);

for i = 1:nAgents
    [Fi, ~, Di] = ObjFunMO(Tracks{i}, UAV);
    F(i,:) = Fi;

    % -------- 连续约束（更稳）---------
    if isfield(Di, 'c')
        col_times = Di.c;
    else
        col_times = 0;
    end

    if isfield(Di,'J') && isfield(Di.J,'J2_threat')
        threat_violate = max(0, Di.J.J2_threat);
    else
        % 兜底：退化成计数（不推荐，但防报错）
        threat_cnt = 0;
        if isfield(Di, 'Threat')
            for u = 1:UAV.num
                if u <= numel(Di.Threat) && ~isempty(Di.Threat{u})
                    threat_cnt = threat_cnt + nnz(Di.Threat{u});
                end
            end
        end
        threat_violate = threat_cnt;
    end

    w_col    = 1000;  % 碰撞硬约束
    w_threat = 100;   % 威胁软约束（连续）
    ConsVec(i,1) = w_col*max(0,col_times) + w_threat*threat_violate;

    DataCell{i}  = Di;
end

end


%==================================================================
% 计算某个 agent 的问题点比例
%==================================================================
function [ratio, hasProb] = calcProbRatio(ProbPointCell, UAV)
tot = 0;
bad = 0;
for u = 1:UAV.num
    P = ProbPointCell{u};
    tot = tot + numel(P);
    bad = bad + nnz(P);
end
ratio = bad / max(tot,1);
hasProb = (bad > 0);
end

%==================================================================
% 构造“全 false”的 ProbPoint（用于锁住不修）
%==================================================================
function Pcell = makeAllFalseProb(UAV)
Pcell = cell(UAV.num,1);
for u = 1:UAV.num
    Pcell{u} = false(1, UAV.PointNum(u)+1);
end
end

%==================================================================
% 平滑：端点纳入链条 [S, P, G]，不增点，只更新 P
%==================================================================
function P_out = smoothWithEndpoints(P_mid, S, G, nIter, a_mid, a_end, w_anchor, w_end)
P0 = P_mid;
dim = size(P_mid,1);
K   = size(P_mid,2);
if K < 1
    P_out = P_mid;
    return;
end

P = [S, P_mid, G];

% 检查高度维度是否需要特殊处理
has_height_change = false;
if dim >= 3
    z_start = S(3);
    z_end = G(3);
    has_height_change = abs(z_end - z_start) > 1e-6;
end

for it = 1:nIter
    P_old = P;
    for k = 2:K+1
        if k==2 || k==K+1
            a = a_end;
            w = w_end;
        else
            a = a_mid;
            w = w_anchor;
        end
        
        lap = 0.5*(P_old(:,k-1) + P_old(:,k+1));
        P(:,k) = (1.0-a)*P_old(:,k) + a*lap;
        
        % 高度维度特殊处理
        if dim >= 3
            if has_height_change
                % 如果起点终点高度不一致，增强平滑，使高度变化更平滑
                a_z = min(a * 1.3, 0.95);  % 高度维度平滑强度增加30%
                P(3,k) = (1.0-a_z)*P_old(3,k) + a_z*lap(3);
            else
                % 如果起点终点高度一致，大幅增强平滑，使高度更稳定
                a_z = min(a * 1.4, 0.92);  % 高度维度平滑强度增加40%
                % 同时向目标高度拉回（软约束）
                z_target = S(3);
                z_current = P(3,k);
                z_pull = 0.15;  % 15%的拉回强度
                P(3,k) = (1.0-a_z)*P_old(3,k) + a_z*lap(3);
                P(3,k) = (1-z_pull)*P(3,k) + z_pull*z_target;
            end
        end
        
        P(:,k) = (1-w)*P(:,k) + w*P0(:,k-1);
    end
    P(:,1)   = S;
    P(:,K+2) = G;
end

P_out = P(:,2:K+1);
end

%==================================================================
% 边界裁剪：把中间点限制在 UAV.limt 内
%==================================================================
function P = clampPoints(P, UAV, u)
dim = UAV.PointDim;
if dim >= 1
    P(1,:) = min(max(P(1,:), UAV.limt.x(u,1)), UAV.limt.x(u,2));
end
if dim >= 2
    P(2,:) = min(max(P(2,:), UAV.limt.y(u,1)), UAV.limt.y(u,2));
end
if dim >= 3
    P(3,:) = min(max(P(3,:), UAV.limt.z(u,1)), UAV.limt.z(u,2));

    % DEM 场景：强制中间航点不低于地形面（加净空），避免“穿山”
    if isfield(UAV,'DEM') && isfield(UAV.DEM,'X') && isfield(UAV.DEM,'Y') && isfield(UAV.DEM,'Zkm')
        z_terr = interp2(UAV.DEM.X, UAV.DEM.Y, UAV.DEM.Zkm, P(1,:), P(2,:), 'linear');
        if any(isnan(z_terr))
            z_terr(isnan(z_terr)) = min(UAV.DEM.Zkm(:));
        end

        clr = 0.35; % km，地形净空下限
        if isfield(UAV.DEM,'clearance_min')
            clr = UAV.DEM.clearance_min;
        end

        z_floor = z_terr + clr;
        P(3,:) = max(P(3,:), z_floor);
        P(3,:) = min(P(3,:), UAV.limt.z(u,2));
    end
end
end
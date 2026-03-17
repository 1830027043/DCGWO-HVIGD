function [F, subF, Data] = ObjFunMO(Track, UAV)
% ObjFunMO —— 论文级（Corridor Attraction + 连续威胁惩罚 + 多机分离）
%
% J1：路径长度冗余度 + 走廊吸引项（微弱，引导贴近 S->G 直线走廊）
% J2：连续威胁势场（线段最近距离） + 多机分离惩罚（同步索引）
% J3：高度偏差
% J4：二阶曲率能量（主） + 角度能量（辅）
%
% 本版关键改动（对症）：
% - 威胁项由“线段内点采样”改为“线段到威胁区最近距离惩罚”（连续，堵采样漏洞）
% - 分离项采用“提前区 ds_soft”避免贴线并行，但惩罚保持柔和（不逼迫大绕路）
% - 威胁惩罚采用 2+4 混合（边缘更硬但不至于顶飞）
%
% 你只需覆盖本文件，不需要新增其他文件。

report = TrackDetect(Track, UAV);
dim = UAV.PointDim;

% ================= 威胁集合 =================
M = [UAV.Menace.radar; UAV.Menace.other];   % [x y (z) r]
O = M(:,1:end-1);
R = M(:,end);
if dim == 2
    O = O(:,1:2);
end

%% ============================================================
% J1：长度冗余度（基础） + Corridor Attraction（并入）
% =============================================================
SG = UAV.G(:,1:dim) - UAV.S(:,1:dim);
L_ref = sum(sqrt(sum(SG.^2, 2)));
L_ref = max(L_ref, eps);

if isfield(report,'L')
    L_total = sum(report.L(:));
else
    L_total = 0;
    for u = 1:UAV.num
        P = Track.P{u};
        if size(P,2) > 1
            dP = diff(P, 1, 2);
            L_total = L_total + sum(sqrt(sum(dP.^2, 1)));
        end
    end
end
J1_len = max((L_total - L_ref)/L_ref, 0);

% ---------- Corridor Attraction：鼓励贴近 S->G 直线走廊 ----------
lambda_corr = 0.05;  % 0.03~0.08 之间都可；你当前先用 0.05

corr_sum = 0;
corr_cnt = 0;
for u = 1:UAV.num
    Su = UAV.S(u,1:dim).';
    Gu = UAV.G(u,1:dim).';
    sg = Gu - Su;
    sg_len = max(norm(sg), 1e-12);

    Pmid = Track.P{u}; % dim×K
    for k = 1:size(Pmid,2)
        p = Pmid(:,k);
        dperp = pointLineDist(p, Su, Gu);
        corr_sum = corr_sum + (dperp / sg_len);
        corr_cnt = corr_cnt + 1;
    end
end
J1_corr = corr_sum / max(corr_cnt,1);

J1 = J1_len + lambda_corr * J1_corr;

%% ============================================================
% J2：连续威胁势场（线段最近距离） + 多机分离
% =============================================================
% ---- 2.1 连续威胁势场：对条线段按“最近距离”惩罚 ----
margin  = 14.0;     % 8~16 可调；先按你原来的 14

exp_sum = 0;
exp_cnt = 0;
J2_terrain = 0;

% 预构建完整轨迹（含端点），供 J2/J2_terrain 复用，避免重复拼接
Pfull = cell(UAV.num,1);
for u = 1:UAV.num
    Pmid = Track.P{u};
    S = UAV.S(u,1:dim).';
    G = UAV.G(u,1:dim).';
    Pfull{u} = [S, Pmid, G];
end

for u = 1:UAV.num
    P = Pfull{u};
    Kfull = size(P,2);

    for k = 1:Kfull-1
        A = P(:,k).';
        B = P(:,k+1).';
        exp_sum = exp_sum + localThreatPenaltySeg(A, B, O, R, margin);
        exp_cnt = exp_cnt + 1;
    end
end

J2_threat = exp_sum / max(exp_cnt,1);

% ---- 2.1b DEM 地形穿越惩罚（仅在 UAV_SetUp2 等含 DEM 场景启用）----
if dim > 2 && isfield(UAV,'DEM') && isfield(UAV.DEM,'X') && isfield(UAV.DEM,'Y') && isfield(UAV.DEM,'Zkm')
    dem_clr = 0.35;
    if isfield(UAV.DEM,'clearance_min'), dem_clr = UAV.DEM.clearance_min; end

    terr_sum = 0; terr_cnt = 0;
    ns = 5;  % 每段内部采样数（不含端点）
    tvec = (1:ns).'/(ns+1); % 采样比率，保持与原实现一致
    dem_zmin = min(UAV.DEM.Zkm(:));

    for u = 1:UAV.num
        P = Pfull{u};

        A = P(:,1:end-1);                 % dim×Kseg
        B = P(:,2:end);                   % dim×Kseg
        AB = B - A;                       % dim×Kseg
        Kseg = size(AB,2);
        if Kseg < 1, continue; end

        % 按段批量生成采样点（与原逻辑完全等价）
        qx = A(1,:) + tvec * AB(1,:);     % ns×Kseg
        qy = A(2,:) + tvec * AB(2,:);     % ns×Kseg
        qz = A(3,:) + tvec * AB(3,:);     % ns×Kseg

        zt = interp2(UAV.DEM.X, UAV.DEM.Y, UAV.DEM.Zkm, qx, qy, 'linear');
        zt(isnan(zt)) = dem_zmin;

        pen = max(0, (zt + dem_clr) - qz);
        terr_sum = terr_sum + sum(pen(:).^2);
        terr_cnt = terr_cnt + numel(pen);
    end

    J2_terrain = terr_sum / max(terr_cnt,1);
    J2_threat = J2_threat + 3.0 * J2_terrain;
end

% ---- 2.2 多机分离（同步索引） ----
ds = UAV.ds;
ds_soft = 1.12 * ds;     % 提前区：1.10~1.15 先用 1.12（避免贴线并行）

sep_sum = 0;
sep_cnt = 0;
min_pair_dist = inf;

for u = 1:UAV.num-1
    Pu = Track.P{u};
    for v = u+1:UAV.num
        Pv = Track.P{v};
        K = min(size(Pu,2), size(Pv,2));
        for k = 1:K
            d = norm(Pu(:,k) - Pv(:,k));
            min_pair_dist = min(min_pair_dist, d);

            if d < ds_soft
                % 柔和惩罚：一次 hinge（不逼迫大绕路，但能推开贴线）
                sep_sum = sep_sum + ((ds_soft - d)/ds_soft);
            end
            sep_cnt = sep_cnt + 1;
        end
    end
end

J2_sep = sep_sum / max(sep_cnt,1);

% 合成 J2（保持你的结构）
J2 = 1.0*J2_threat + 1.0*J2_sep;

%% ============================================================
% J3：高度偏差
% =============================================================
if dim > 2 && isfield(UAV,'limt') && isfield(UAV.limt,'h')
    dev_sum = 0;
    dev_cnt = 0;
    for u = 1:UAV.num
        z = Track.P{u}(3,:);  % 中间点的高度
        z_start = UAV.S(u,3); % 起点高度
        z_end = UAV.G(u,3);   % 终点高度
        K = numel(z);
        
        if K > 0
            % 计算期望的渐进高度变化（线性插值）
            z_expected = linspace(z_start, z_end, K+2);  % 包含起点和终点
            z_expected = z_expected(2:end-1);  % 只取中间点
            
            % 计算实际高度与期望高度的偏差（归一化）
            h_diff = abs(z_end - z_start);  % 起点终点高度差
            if h_diff < 1e-6
                % 如果起点终点高度相同，鼓励保持接近目标高度
                z_target = z_start;  % 目标高度（起点和终点相同）
                h_min = UAV.limt.h(u,1);
                h_max = UAV.limt.h(u,2);
                hspan = max(h_max-h_min, eps);
                % 计算与目标高度的偏差（归一化到高度范围）
                dev = abs(z - z_target) / hspan;
                % 使用更强的惩罚（立方），使高度更稳定
                dev = dev.^3;
            else
                % 计算与期望高度的偏差（使用实际高度差归一化）
                dev = abs(z - z_expected) / h_diff;
                % 使用平方惩罚，使接近期望高度的路径更受鼓励
                dev = dev.^2;
            end
            
            dev_sum = dev_sum + sum(dev);
            dev_cnt = dev_cnt + numel(z);
        end
    end
    J3 = dev_sum / max(dev_cnt,1);
else
    J3 = 0;
end

%% ============================================================
% J4：曲率能量 + 角度能量（提高角度权重抑制“回环/扭结”）
% =============================================================
curv_sum = 0; curv_cnt = 0;
ang_sum  = 0; ang_cnt  = 0;

for u = 1:UAV.num
    P = Track.P{u};
    K = size(P,2);

    if K > 1
        dP = diff(P, 1, 2);
        segL = mean(sqrt(sum(dP.^2, 1)));
    else
        segL = 0;
    end
    s2 = max(segL^2, 1e-6);

    for k = 2:K-1
        a = P(:,k-1) - 2*P(:,k) + P(:,k+1);

        if dim > 2
            a(3) = 0.4 * a(3);
        end

        curv_sum = curv_sum + (norm(a)^2)/s2;
        curv_cnt = curv_cnt + 1;

        v1 = P(:,k) - P(:,k-1);
        v2 = P(:,k+1) - P(:,k);
        if norm(v1)>1e-12 && norm(v2)>1e-12
            cosang = dot(v1,v2)/(norm(v1)*norm(v2));
            cosang = min(max(cosang,-1),1);
            ang = acos(cosang)/pi;
            ang_sum = ang_sum + ang^2;
            ang_cnt = ang_cnt + 1;
        end
    end
end

J4_curv = curv_sum / max(curv_cnt,1);
J4_ang  = ang_sum  / max(ang_cnt,1);

% 提高角度占比，抑制明显“回环/拐折”
J4 = 0.75*J4_curv + 0.25*J4_ang;

%% ============================================================
% 输出
% =============================================================
F    = [J1, J2, J3, J4];
subF = F;

Data = struct();
if isfield(report,'ProbPoint'), Data.ProbPoint = report.ProbPoint; end
if isfield(report,'AngleProb'), Data.AngleProb = report.AngleProb; end
if isfield(report,'TrajProb'),  Data.TrajProb  = report.TrajProb;  end
if isfield(report,'Threat'),    Data.Threat    = report.Threat; else, Data.Threat = {}; end
if isfield(report,'col_times'), Data.c = report.col_times; else, Data.c = 0; end
if isfield(report,'L'),         Data.L = report.L; end
if isfield(report,'time'),      Data.t = report.time; else, Data.t = 0; end

Data.J = struct('J1',J1,'J2',J2,'J3',J3,'J4',J4,...
                'J1_len',J1_len,'J1_corr',J1_corr,'lambda_corr',lambda_corr,...
                'J2_threat',J2_threat,'J2_sep',J2_sep,'J2_terrain',J2_terrain,...
                'J4_curv',J4_curv,'J4_ang',J4_ang);
Data.ds      = ds;
Data.ds_soft = ds_soft;
Data.minDist = min_pair_dist;
Data.margin  = margin;
Data.report  = report;

end


% ================= 线段到威胁区的惩罚（连续，堵采样漏洞） =================
function p = localThreatPenaltySeg(A, B, O, R, margin)
% A,B: 1×dim
% O  : N×dim
% R  : N×1
% 线段到圆/球心的最近距离 dmin，进入 (R+margin) 则惩罚
% 向量化实现：与逐威胁循环等价，但显著降低计算开销
if isempty(O)
    p = 0;
    return;
end

AB = B - A;                          % 1×dim
AB2 = sum(AB.^2) + 1e-12;            % 标量

AC = bsxfun(@minus, O, A);           % N×dim
t  = (AC * AB.') ./ AB2;             % N×1
t  = min(max(t, 0), 1);              % 截断到线段
proj = bsxfun(@plus, A, t .* AB);    % N×dim

dmin = sqrt(sum((O - proj).^2, 2)) + 1e-12;   % N×1
d0   = R + margin;                               % N×1

mask = dmin < d0;
if ~any(mask)
    p = 0;
    return;
end

q = (d0(mask) - dmin(mask)) ./ d0(mask);
% 2+4 混合：边缘更硬但不至于“顶飞”
p = sum(0.6*q.^2 + 0.4*q.^4);
end


% ================= 点到直线距离（正交距离） =================
function d = pointLineDist(p, a, b)
% p,a,b: dim×1
ab = b - a;
ap = p - a;
den = max(norm(ab), 1e-12);
t = dot(ap, ab) / (den^2);
proj = a + t * ab;
d = norm(p - proj);
end
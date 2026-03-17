function solution = MOGWO_BWO(UAV, SearchAgents, Max_iter)
% 多目标灰狼 + 白鲸扰动 + 约束支配外部存档

MaxArchive = min(220, 3*SearchAgents);
lambda = -2*pi; kpi = pi; amax = 2; amin = 0;

% 场景自适应参数：复杂 DEM 场景前期探索更强，平原场景更偏收敛
isComplexScene = isfield(UAV, 'DEM');
if isComplexScene
    pLevy0 = 0.32; pLevy1 = 0.16;
    Bf0 = 0.045; Wf0 = 0.04;
    eliteKeep = max(2, round(0.10*SearchAgents));
else
    pLevy0 = 0.24; pLevy1 = 0.09;
    Bf0 = 0.028; Wf0 = 0.015;
    eliteKeep = max(1, round(0.06*SearchAgents));
end

[WolfPops, ~] = PopsInit(UAV, SearchAgents, false);
dim = WolfPops.PosDim;

% 直线暖启动（比例 0.65）
WolfPops = straightenWarmStart(WolfPops, UAV, round(SearchAgents*0.65));

% 初评估（修复-平滑-再修复）
[WolfPops, Tracks, Cons, DataCell, F] = mo_repairAndEvaluate(WolfPops, UAV);
[archive, arF] = updateArchiveCons( ...
    struct('Pos',WolfPops.Pos,'F',F,'Cons',Cons,'Tracks',{Tracks},'Data',{DataCell}), ...
    [], MaxArchive);

w_plot = [0.35, 0.30, 0.10, 0.25];
Fitness_list = zeros(Max_iter,1);
showCLI = true; lastLineLen = 0; t0 = tic;

for iter = 1:Max_iter
    a = (amax+amin)/2 + (amax-amin)/2 * tanh(lambda*(iter/Max_iter) + kpi);
    pLevy = pLevy0 - (pLevy0-pLevy1)*(iter/Max_iter);

    % 领导者：优先可行；前15代加权暖启动
    if iter <= 15
        w_init = [0.10, 0.50, 0.25, 0.15]';
        feas = find(archive.Cons<=0);
        if ~isempty(feas)
            [~, ord] = sort(archive.F(feas,:)*w_init, 'ascend');
            sel = feas(ord(1:min(3, numel(ord))));
        else
            [~, ord] = sort(archive.Cons, 'ascend');
            sel = ord(1:min(3, numel(ord)));
        end
    else
        feas = find(archive.Cons<=0);
        pool = 1:size(archive.Pos,1);
        if ~isempty(feas), pool = feas; end
        fronts = fastNonDominatedSort(archive.F(pool,:));
        base = pool(fronts{1});
        cd = crowdingDistance(archive.F(base,:), 1:numel(base));
        picks = rouletteByCrowding(cd, 3);
        sel = base(picks);
    end

    alpha_pos = archive.Pos(sel(1),:);
    beta_pos  = archive.Pos(sel(min(2,numel(sel))),:);
    delta_pos = archive.Pos(sel(min(3,numel(sel))),:);

    % 灰狼更新 + 稳扰动
    for i = 1:SearchAgents
        X = WolfPops.Pos(i,:);

        r1 = rand(1,dim); r2 = rand(1,dim); A1 = 2*a*r1-a; C1 = 2*r2;
        D_alpha = abs(C1.*alpha_pos - X); X1 = alpha_pos - A1.*D_alpha;

        r1 = rand(1,dim); r2 = rand(1,dim); A2 = 2*a*r1-a; C2 = 2*r2;
        D_beta = abs(C2.*beta_pos - X); X2 = beta_pos - A2.*D_beta;

        r1 = rand(1,dim); r2 = rand(1,dim); A3 = 2*a*r1-a; C3 = 2*r2;
        D_delta = abs(C3.*delta_pos - X); X3 = delta_pos - A3.*D_delta;

        Xnew = (X1 + X2 + X3) / 3;
        if rand() < pLevy
            step = levyStep(dim, 1.5, 0.0015*(WolfPops.ub - WolfPops.lb));
            Xnew = Xnew + step;
        else
            r = randi(SearchAgents); Xr = WolfPops.Pos(r,:);
            Bf = Bf0*(1 - iter/Max_iter);
            Wf = Wf0 + 0.5*(iter/Max_iter);
            if rand() < Wf
                step = 0.01*(WolfPops.ub - WolfPops.lb).*randn(1,dim);
                Xnew = Xnew - rand()*(X - Xr) + step + Bf*(rand(1,dim)-0.5);
            end
        end

        WolfPops.Pos(i,:) = min(max(Xnew, WolfPops.lb), WolfPops.ub);
    end

    % 精英注入：用外部档案精英替换“当前较差个体”，降低每代退化风险
    WolfPops.Pos = injectElites(WolfPops.Pos, archive, eliteKeep, WolfPops.lb, WolfPops.ub, UAV);

    % 再评估 + 约束支配存档
    [WolfPops, Tracks, Cons, DataCell, F] = mo_repairAndEvaluate(WolfPops, UAV);
    [archive, arF] = updateArchiveCons( ...
        struct('Pos',WolfPops.Pos,'F',F,'Cons',Cons,'Tracks',{Tracks},'Data',{DataCell}), ...
        archive, MaxArchive);

    Fitness_list(iter) = min(arF * w_plot(:));

    if showCLI
        pct = iter/Max_iter;
        eta = (toc(t0)/max(iter,1))*(Max_iter-iter);
        msg = sprintf('[%3d%%%%] iter %d/%d  ETA %.1fs  feas=%d/%d  arch=%d', ...
            round(pct*100), iter, Max_iter, eta, ...
            sum(archive.Cons<=0), size(archive.Cons,1), size(archive.Pos,1));
        if lastLineLen > 0, fprintf(repmat('\b',1,lastLineLen)); end
        fprintf('%s', msg);
        lastLineLen = length(msg);
        if iter == Max_iter, fprintf('\n'); end
    end
end

% 代表解优先：可行 + 第一前沿 + 偏好航迹更平滑（J4 更小）
feas = find(archive.Cons<=0);
if ~isempty(feas)
    fronts = fastNonDominatedSort(archive.F(feas,:));
    base = feas(fronts{1});
else
    [~, ord] = sort(archive.Cons, 'ascend');
    base = ord(1:min(3, numel(ord)));
end

% 在 base 中尝试选“J1~J3 近似最优且 J4 最小”的解
% F 列顺序为 [J1, J2, J3, J4]，越小越好
Fbase = archive.F(base,:);
J123_min = min(Fbase(:,1:3), [], 1);
tau = 0.05;  % 允许 5% 冗余

good_mask = all(bsxfun(@le, Fbase(:,1:3), (1+tau).*J123_min), 2);
cand = base(good_mask);

if ~isempty(cand)
    Fcand = archive.F(cand,:);
    [~, idx_minJ4] = min(Fcand(:,4));
    pick_local = cand(idx_minJ4);
else
    cd = crowdingDistance(archive.F(base,:), 1:numel(base));
    [~, mx] = max(cd);
    pick_local = base(mx);
end

solution.Tracks = archive.Tracks;
solution.Alpha_Data = archive.Data{pick_local};
solution.Fitness_list = Fitness_list;
solution.Alpha_no = pick_local;
solution.Beta_no = max(1, mod(pick_local, size(archive.Pos,1)));
solution.Delta_no = max(1, mod(pick_local+1, size(archive.Pos,1)));
end


function WolfPops = straightenWarmStart(WolfPops, UAV, n_st)
SearchAgents = size(WolfPops.Pos,1);
n_st = min(max(1,n_st), SearchAgents);
UAVnum = UAV.num; dim = UAV.PointDim;
v_tail = WolfPops.Pos(:, end-UAVnum+1:end);

for agent = 1:n_st
    pos_head = [];
    for i = 1:UAVnum
        Pn = UAV.PointNum(i);
        S = UAV.S(i,1:dim);
        G = UAV.G(i,1:dim);

        P = zeros(dim, Pn);
        for k = 1:Pn
            t = k / max(1, (Pn+1));
            P(:,k) = S + t*(G-S);
        end

        diag_len = sqrt( ...
            (max(UAV.limt.x(:,2))-min(UAV.limt.x(:,1)))^2 + ...
            (max(UAV.limt.y(:,2))-min(UAV.limt.y(:,1)))^2 + ...
            (dim>2)*((max(UAV.limt.z(:,2))-min(UAV.limt.z(:,1)))^2));

        noise = 0.004*diag_len * randn(dim,Pn);

        lower = [min(UAV.limt.x(:,1)); min(UAV.limt.y(:,1))];
        upper = [max(UAV.limt.x(:,2)); max(UAV.limt.y(:,2))];
        if dim > 2
            lower = [lower; min(UAV.limt.z(:,1))];
            upper = [upper; max(UAV.limt.z(:,2))];
        end

        P = min(max(P+noise, lower), upper);
        pos_head = [pos_head, reshape(P,1,[])]; %#ok<AGROW>
    end
    WolfPops.Pos(agent,:) = [pos_head, v_tail(agent,:)];
end

WolfPops.Pos = min(max(WolfPops.Pos, WolfPops.lb), WolfPops.ub);
end


function Pos = injectElites(Pos, archive, k, lb, ub, UAV)
N = size(Pos,1);
if N == 0 || isempty(archive) || ~isfield(archive,'Pos') || isempty(archive.Pos)
    return;
end
k = min(max(1,k), N);

% 1) 选精英（可行第一前沿优先）
feas = find(archive.Cons<=0);
if isempty(feas)
    [~, ord] = sort(archive.Cons, 'ascend');
    eliteIdx = ord(1:min(k, numel(ord)));
else
    fronts = fastNonDominatedSort(archive.F(feas,:));
    base = feas(fronts{1});
    if numel(base) <= k
        eliteIdx = base;
    else
        cd = crowdingDistance(archive.F(base,:), 1:numel(base));
        [~, ord] = sort(cd, 'descend');
        eliteIdx = base(ord(1:k));
    end
end

elitePos = archive.Pos(eliteIdx,:);

% 2) 评估当前群体，定位较差个体进行替换（避免随机打乱）
Tmp = struct('Pos', Pos, 'lb', lb, 'ub', ub, 'PosDim', size(Pos,2));
[~, ~, cNow, ~, fNow] = mo_repairAndEvaluate(Tmp, UAV);

feasNow = (cNow <= 0);
score = zeros(N,1);
if any(feasNow)
    fMin = min(fNow(feasNow,:), [], 1);
    fMax = max(fNow(feasNow,:), [], 1);
    den = max(fMax - fMin, 1e-12);
    normCost = sum((fNow - fMin)./den, 2);
else
    normCost = sum(fNow,2);
end

score(~feasNow) = 1e6 + cNow(~feasNow);    % 不可行个体优先被替换
score(feasNow)  = normCost(feasNow);       % 可行中替换综合目标较差者

[~, ordWorst] = sort(score, 'descend');
replaceIdx = ordWorst(1:min(numel(eliteIdx), N));
Pos(replaceIdx,:) = elitePos(1:numel(replaceIdx),:);
end
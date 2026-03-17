function solution = MOGWO_Original(UAV, SearchAgents, Max_iter)
% MOGWO_Original 原版多目标灰狼优化（基础版）
% 参数：
%   UAV          - 场景结构体
%   SearchAgents - 种群规模（建议 20~60）
%   Max_iter     - 迭代次数（建议 >= 50）

MaxArchive = min(220, 3*SearchAgents);
[WolfPops, ~] = PopsInit(UAV, SearchAgents, false);
dim = WolfPops.PosDim;

[WolfPops, Tracks, Cons, DataCell, F] = mo_repairAndEvaluate(WolfPops, UAV);
[archive, arF] = updateArchiveCons(struct('Pos',WolfPops.Pos,'F',F,'Cons',Cons,'Tracks',{Tracks},'Data',{DataCell}), [], MaxArchive);

w_plot = [0.35,0.30,0.10,0.25];
Fitness_list = zeros(Max_iter,1);

for iter = 1:Max_iter
    a = 2 - 2*(iter/Max_iter);

    feas = find(archive.Cons<=0);
    pool = 1:size(archive.Pos,1);
    if ~isempty(feas), pool = feas; end
    fronts = fastNonDominatedSort(archive.F(pool,:));
    base = pool(fronts{1});
    cd = crowdingDistance(archive.F(base,:), 1:numel(base));
    picks = rouletteByCrowding(cd, 3);
    sel = base(picks);

    alpha_pos = archive.Pos(sel(1),:);
    beta_pos  = archive.Pos(sel(min(2,numel(sel))),:);
    delta_pos = archive.Pos(sel(min(3,numel(sel))),:);

    for i = 1:SearchAgents
        X = WolfPops.Pos(i,:);

        r1=rand(1,dim); r2=rand(1,dim); A1=2*a*r1-a; C1=2*r2;
        D_alpha = abs(C1.*alpha_pos - X); X1 = alpha_pos - A1.*D_alpha;

        r1=rand(1,dim); r2=rand(1,dim); A2=2*a*r1-a; C2=2*r2;
        D_beta  = abs(C2.*beta_pos - X); X2 = beta_pos  - A2.*D_beta;

        r1=rand(1,dim); r2=rand(1,dim); A3=2*a*r1-a; C3=2*r2;
        D_delta = abs(C3.*delta_pos - X); X3 = delta_pos - A3.*D_delta;

        Xnew = (X1 + X2 + X3)/3;
        WolfPops.Pos(i,:) = min(max(Xnew, WolfPops.lb), WolfPops.ub);
    end

    [WolfPops, Tracks, Cons, DataCell, F] = mo_repairAndEvaluate(WolfPops, UAV);
    [archive, arF] = updateArchiveCons(struct('Pos',WolfPops.Pos,'F',F,'Cons',Cons,'Tracks',{Tracks},'Data',{DataCell}), archive, MaxArchive);
    Fitness_list(iter) = min(arF * w_plot(:));
end

solution = buildRepresentativeSolution(archive, Fitness_list);
end

function solution = buildRepresentativeSolution(archive, Fitness_list)
feas = find(archive.Cons<=0);
if ~isempty(feas)
    fronts = fastNonDominatedSort(archive.F(feas,:));
    base = feas(fronts{1});
else
    [~, ord] = sort(archive.Cons, 'ascend');
    base = ord(1:min(3, numel(ord)));
end

Fbase = archive.F(base,:);
J123_min = min(Fbase(:,1:3), [], 1);
tau = 0.05;
good_mask = all( bsxfun(@le, Fbase(:,1:3), (1+tau).*J123_min), 2 );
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
solution.Beta_no = max(1, mod(pick_local,   size(archive.Pos,1)));
solution.Delta_no = max(1, mod(pick_local+1, size(archive.Pos,1)));
end

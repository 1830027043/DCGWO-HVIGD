function solution = NSGA2_UAV(UAV, PopSize, Max_iter)
% NSGA2_UAV NSGA-II 多目标路径规划
% 参数：
%   UAV      - 场景结构体
%   PopSize  - 种群规模（建议 40~100）
%   Max_iter - 代数（建议 >= 60）

MaxArchive = min(260, 4*PopSize);
pc = 0.90;
pm = 0.15;
eta_c = 15;
mut_sigma = 0.08;

[Pops, ~] = PopsInit(UAV, PopSize, false);
[~, Tracks, Cons, DataCell, F] = mo_repairAndEvaluate(Pops, UAV);
[archive, arF] = updateArchiveCons(struct('Pos',Pops.Pos,'F',F,'Cons',Cons,'Tracks',{Tracks},'Data',{DataCell}), [], MaxArchive);

Fitness_list = zeros(Max_iter,1);
w_plot = [0.35,0.30,0.10,0.25];

for gen = 1:Max_iter
    matingIdx = tournamentSelection(F, Cons, PopSize);
    matingPool = Pops.Pos(matingIdx,:);

    OffPos = variationSBXGaussian(matingPool, Pops.lb, Pops.ub, pc, pm, eta_c, mut_sigma);
    Off = struct('Pos', OffPos, 'lb', Pops.lb, 'ub', Pops.ub, 'PosDim', size(OffPos,2));
    [Off, OffTracks, OffCons, OffData, OffF] = mo_repairAndEvaluate(Off, UAV);

    MixPos = [Pops.Pos; Off.Pos];
    MixF = [F; OffF];
    MixCons = [Cons; OffCons];
    [nextPos, keep] = environmentalSelection(MixPos, MixF, MixCons, PopSize);

    Pops.Pos = nextPos;
    F = MixF(keep,:);
    Cons = MixCons(keep,:);

    [archive, arF] = updateArchiveCons(struct('Pos',Off.Pos,'F',OffF,'Cons',OffCons,'Tracks',{OffTracks},'Data',{OffData}), archive, MaxArchive);

    Fitness_list(gen) = min(arF * w_plot(:));
end

solution = buildRepresentativeSolution(archive, Fitness_list);
end

function idx = tournamentSelection(F, Cons, n)
N = size(F,1);
idx = zeros(n,1);
for i = 1:n
    a = randi(N); b = randi(N);
    if dominatesCons(F(a,:), Cons(a), F(b,:), Cons(b))
        idx(i) = a;
    elseif dominatesCons(F(b,:), Cons(b), F(a,:), Cons(a))
        idx(i) = b;
    else
        idx(i) = a + (rand() >= 0.5) * (b-a);
    end
end
end

function tf = dominatesCons(f1,c1,f2,c2)
if c1<=0 && c2>0
    tf = true; return;
elseif c1>0 && c2<=0
    tf = false; return;
elseif c1>0 && c2>0
    tf = c1 < c2; return;
end
tf = all(f1<=f2) && any(f1<f2);
end

function OffPos = variationSBXGaussian(Parents, lb, ub, pc, pm, eta_c, mut_sigma)
N = size(Parents,1); D = size(Parents,2);
OffPos = zeros(N,D);
ord = randperm(N);
for i = 1:2:N
    p1 = Parents(ord(i),:);
    if i+1 <= N
        p2 = Parents(ord(i+1),:);
    else
        p2 = Parents(ord(i),:);
    end

    c1 = p1; c2 = p2;
    if rand() < pc
        u = rand(1,D);
        beta = zeros(1,D);
        beta(u<=0.5) = (2*u(u<=0.5)).^(1/(eta_c+1));
        beta(u>0.5)  = (1./(2*(1-u(u>0.5)))).^(1/(eta_c+1));
        c1 = 0.5*((1+beta).*p1 + (1-beta).*p2);
        c2 = 0.5*((1-beta).*p1 + (1+beta).*p2);
    end

    mutMask1 = rand(1,D) < pm;
    mutMask2 = rand(1,D) < pm;
    c1(mutMask1) = c1(mutMask1) + mut_sigma*(ub(mutMask1)-lb(mutMask1)).*randn(1,nnz(mutMask1));
    c2(mutMask2) = c2(mutMask2) + mut_sigma*(ub(mutMask2)-lb(mutMask2)).*randn(1,nnz(mutMask2));

    c1 = min(max(c1, lb), ub);
    c2 = min(max(c2, lb), ub);

    OffPos(i,:) = c1;
    if i+1 <= N, OffPos(i+1,:) = c2; end
end
end

function [nextPos, keep] = environmentalSelection(Pos, F, Cons, N)
feas = find(Cons<=0);
infe = find(Cons>0);
keep = [];

if ~isempty(feas)
    fronts = fastNonDominatedSort(F(feas,:));
    for fi = 1:numel(fronts)
        fidx = feas(fronts{fi});
        if numel(keep)+numel(fidx) <= N
            keep = [keep(:); fidx(:)]; %#ok<AGROW>
        else
            need = N - numel(keep);
            cd = crowdingDistance(F(fidx,:), 1:numel(fidx));
            [~,ord] = sort(cd,'descend');
            sel = fidx(ord(1:need));
            keep = [keep(:); sel(:)]; %#ok<AGROW>
            break;
        end
    end
end

if numel(keep) < N && ~isempty(infe)
    [~,ord] = sort(Cons(infe), 'ascend');
    need = min(N-numel(keep), numel(infe));
    sel = infe(ord(1:need));
    keep = [keep(:); sel(:)];
end

keep = unique(keep(:), 'stable');
if numel(keep) > N
    keep = keep(1:N);
elseif numel(keep) < N
    remain = setdiff((1:size(Pos,1)).', keep, 'stable');
    need = min(N-numel(keep), numel(remain));
    keep = [keep; remain(1:need)];
end

nextPos = Pos(keep,:);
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

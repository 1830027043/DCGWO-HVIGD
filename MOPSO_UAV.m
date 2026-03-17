function solution = MOPSO_UAV(UAV, SwarmSize, Max_iter)
% MOPSO_UAV 多目标粒子群路径规划
% 参数：
%   UAV       - 场景结构体
%   SwarmSize - 粒子数（建议 30~80）
%   Max_iter  - 迭代次数（建议 >= 60）

MaxArchive = min(260, 4*SwarmSize);
w_max = 0.9; w_min = 0.4;
c1 = 1.7; c2 = 1.7;

[Pops, ~] = PopsInit(UAV, SwarmSize, false);
dim = Pops.PosDim;
vel = 0.12 * (repmat(Pops.ub-Pops.lb, SwarmSize, 1).*(2*rand(SwarmSize,dim)-1));

[Pops, Tracks, Cons, DataCell, F] = mo_repairAndEvaluate(Pops, UAV);
[archive, arF] = updateArchiveCons(struct('Pos',Pops.Pos,'F',F,'Cons',Cons,'Tracks',{Tracks},'Data',{DataCell}), [], MaxArchive);

pbestPos = Pops.Pos;
pbestF = F;
pbestC = Cons;

Fitness_list = zeros(Max_iter,1);
w_plot = [0.35,0.30,0.10,0.25];

for iter = 1:Max_iter
    w = w_max - (w_max-w_min)*(iter/Max_iter);

    for i = 1:SwarmSize
        leader = chooseLeader(archive);
        r1 = rand(1,dim); r2 = rand(1,dim);
        vel(i,:) = w*vel(i,:) + c1*r1.*(pbestPos(i,:) - Pops.Pos(i,:)) + c2*r2.*(leader - Pops.Pos(i,:));
        Pops.Pos(i,:) = Pops.Pos(i,:) + vel(i,:);
        Pops.Pos(i,:) = min(max(Pops.Pos(i,:), Pops.lb), Pops.ub);
    end

    [Pops, Tracks, Cons, DataCell, F] = mo_repairAndEvaluate(Pops, UAV);

    for i = 1:SwarmSize
        if dominatesCons(F(i,:),Cons(i),pbestF(i,:),pbestC(i))
            pbestPos(i,:) = Pops.Pos(i,:);
            pbestF(i,:) = F(i,:);
            pbestC(i) = Cons(i);
        elseif ~dominatesCons(pbestF(i,:),pbestC(i),F(i,:),Cons(i)) && rand()<0.5
            pbestPos(i,:) = Pops.Pos(i,:);
            pbestF(i,:) = F(i,:);
            pbestC(i) = Cons(i);
        end
    end

    [archive, arF] = updateArchiveCons(struct('Pos',Pops.Pos,'F',F,'Cons',Cons,'Tracks',{Tracks},'Data',{DataCell}), archive, MaxArchive);
    Fitness_list(iter) = min(arF * w_plot(:));
end

solution = buildRepresentativeSolution(archive, Fitness_list);
end

function leader = chooseLeader(archive)
feas = find(archive.Cons<=0);
pool = 1:size(archive.Pos,1);
if ~isempty(feas), pool = feas; end
fronts = fastNonDominatedSort(archive.F(pool,:));
base = pool(fronts{1});
cd = crowdingDistance(archive.F(base,:),1:numel(base));
p = rouletteByCrowding(cd,1);
leader = archive.Pos(base(p),:);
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

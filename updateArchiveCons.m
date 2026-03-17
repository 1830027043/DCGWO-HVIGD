function [archive, Fout] = updateArchiveCons(curr, archive, MaxArchive)
% 带约束支配的外部存档更新（Deb 简化版）
% curr: struct('Pos',NxD,'F',NxM,'Cons',Nx1,'Tracks',{Nx1},'Data',{Nx1})

% 合并
if isempty(archive)
    A = curr;
else
    A.Pos    = [archive.Pos;    curr.Pos   ];
    A.F      = [archive.F;      curr.F     ];
    A.Cons   = [archive.Cons;   curr.Cons  ];
    A.Tracks = [archive.Tracks; curr.Tracks];
    A.Data   = [archive.Data;   curr.Data  ];
end

% 可行/不可行切分
feas = find(A.Cons<=0);
infe = find(A.Cons>0);
keep = [];

% 可行：非支配排序
if ~isempty(feas)
    fronts = fastNonDominatedSort(A.F(feas,:));
    feas_idx = feas([fronts{:}]);
    keep = [keep; feas_idx(:)];
end

% 不可行：按违反量补足
if numel(keep) < MaxArchive && ~isempty(infe)
    [~,ord] = sort(A.Cons(infe),'ascend');
    need = min(MaxArchive - numel(keep), numel(infe));
    keep = [keep; infe(ord(1:need))];
end

% 拥挤度截断
Fkeep = A.F(keep,:);
if size(Fkeep,1) > MaxArchive
    cd = crowdingDistance(Fkeep, 1:size(Fkeep,1));
    [~, order] = sort(cd, 'descend');
    keep = keep(order(1:MaxArchive));
end

% 输出
archive.Pos    = A.Pos(keep,:);
archive.F      = A.F(keep,:);
archive.Cons   = A.Cons(keep,:);
archive.Tracks = A.Tracks(keep);
archive.Data   = A.Data(keep);
Fout = archive.F;
end

function cd = crowdingDistance(F, idx)
if isempty(idx), cd=[]; return; end
m = size(F,2); L = numel(idx); cd = zeros(L,1);
for k=1:m
    [vals, ord] = sort(F(idx,k));
    fmin = vals(1); fmax = vals(end);
    d = zeros(L,1); d(1)=inf; d(end)=inf;
    if fmax-fmin > 1e-12
        for j=2:L-1
            d(j) = d(j) + (vals(j+1)-vals(j-1))/(fmax-fmin);
        end
    end
    cd(ord) = cd(ord) + d;
end
end

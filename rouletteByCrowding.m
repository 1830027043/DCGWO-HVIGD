function pick = rouletteByCrowding(cd, k)
if nargin<2, k=1; end
w = cd(:);
if all(~isfinite(w)), w = ones(size(w)); end
if any(~isfinite(w)), w(~isfinite(w)) = max(w(isfinite(w)))+1; end
w = w + eps; w = w / sum(w);
pick = zeros(1,k);
for i = 1:k
    r = rand(); c=0;
    for j=1:numel(w)
        c=c+w(j); if r<=c, pick(i)=j; break; end
    end
end
end

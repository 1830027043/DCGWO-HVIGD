function fronts = fastNonDominatedSort(F)
N = size(F,1);
S = cell(N,1); n = zeros(N,1); fronts = {}; rank = zeros(N,1); F1 = [];
for p=1:N
    S{p} = []; n(p)=0;
    for q=1:N
        if p==q, continue; end
        if all(F(p,:)<=F(q,:)) && any(F(p,:)<F(q,:)), S{p}=[S{p},q];
        elseif all(F(q,:)<=F(p,:)) && any(F(q,:)<F(p,:)), n(p)=n(p)+1;
        end
    end
    if n(p)==0, rank(p)=1; F1=[F1,p]; end
end
fronts{1}=F1; i=1;
while ~isempty(fronts{i})
    Q=[];
    for p=fronts{i}
        for q=S{p}
            n(q)=n(q)-1;
            if n(q)==0, rank(q)=i+1; Q=[Q,q]; end
        end
    end
    i=i+1; fronts{i}=Q;
end
end

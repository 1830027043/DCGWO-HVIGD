function Q = chaikinSmooth_simple(P, nIter)
% 对 Nx2/Nx3 点列做 Chaikin 平滑 nIter 次（保持端点）
if nargin<2, nIter=1; end
Q = P;
for it=1:nIter
    N = size(Q,1); if N < 3, break; end
    R = zeros(2*N-1, size(Q,2));
    R(1,:) = Q(1,:); R(end,:) = Q(end,:);
    for i=1:N-1
        R(2*i,:)   = 0.75*Q(i,:) + 0.25*Q(i+1,:);
        R(2*i+1,:) = 0.25*Q(i,:) + 0.75*Q(i+1,:);
    end
    Q = R;
end
end

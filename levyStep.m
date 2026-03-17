function step = levyStep(dim, beta, scale)
if nargin<2, beta=1.5; end
if nargin<3, scale=1.0; end
sigma_u = (gamma(1+beta)*sin(pi*beta/2)/(gamma((1+beta)/2)*beta*2^((beta-1)/2)))^(1/beta);
u = randn(1,dim)*sigma_u; v = randn(1,dim);
scale = reshape(scale,1,[]);
if numel(scale)==1, s=scale*ones(1,dim);
elseif numel(scale)==dim, s=scale;
else, s=mean(scale(:))*ones(1,dim);
end
step = s .* u ./ (abs(v).^(1/beta) + 1e-12);
end

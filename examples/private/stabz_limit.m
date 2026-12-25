function [c,K] = stabz_limit(A0,B0,sigma,beta)
%STABZ_LIMIT  Sharp flow rate for the data in the impulsive examples.
% The left eigenvector v is normalized by v*B0 = 1.
lambda = max(eig(A0));
v = [A0(2,1)/lambda 1];
assert(norm(v*A0-lambda*v) < 1e-12 && v*B0 == 1);
d = (1+sigma*beta)/beta^2;
K = -d*v;
c = beta^2*d^2 - 2*lambda - sigma^2;
F = mvst_liftsym(A0+B0*K,{sigma*eye(2)+beta*B0*K});
assert(abs(max(real(eig(F)))+c) < 1e-10,'Check the flow rate.');
end

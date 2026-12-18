function [tg, P, K, ok] = mvst_dre_ct_poisson(A, B, Cc, Dc, Jc, lam, Q, R, T, PT, nT)
%MVST_DRE_CT_POISSON  Backward LQ Riccati for GBM + Poissonian-jump systems.
%   [TG,P,K,OK] = MVST_DRE_CT_POISSON(A,B,CC,DC,JC,LAM,Q,R,T,PT,NT) integrates
%   the generalized differential Riccati equation
%       -Pdot = A'P + P A + sum_l Cc{l}'P Cc{l}
%               + sum_r LAM(r) (Jc{r}'P Jc{r} - P)
%               + Q - S' Theta^{-1} S,
%       Theta = R + sum_l Dc{l}'P Dc{l},  S = B'P + sum_l Dc{l}'P Cc{l},
%   backward on [0,T] from P(T)=PT (substitution s = T-t, forward in s).
%   CC,DC,JC are cell arrays (possibly empty), LAM a vector of rates.
%   TG is a 1 x NT time grid on [0,T]; P,K are n x n x NT and m x n x NT
%   sampled at TG (in forward time t).  No toolbox is required.
%
%   If integration stops early, OK is false and P and K are empty.
%   An incomplete integration raises an error when OK is omitted.
%
%   See also MVST_CARE_CT_POISSON, MVST_DRE_CT, MVST_GAME_DRE_CT_POISSON.
if size(A,1) ~= size(A,2)
    error('mvst:dre_ct_poisson:notSquare', ...
        'A must be square; got %d x %d.', size(A,1), size(A,2));
end
if size(B,1) ~= size(A,1)
    error('mvst:dre_ct_poisson:dim', 'B must have %d rows to match A.', size(A,1));
end
if ~isequal(size(Q), [size(A,1) size(A,1)])
    error('mvst:dre_ct_poisson:dim', 'Q must be %d x %d to match A.', size(A,1), size(A,1));
end
n = size(A,1); m = size(B,2);
validateattributes(T,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(nT,{'numeric'},{'scalar','integer','>=',2,'finite'});
validateattributes(PT,{'numeric'},{'real','finite','size',[n n]});
md = mvst_oc_poisson_mode(A,B,Cc,Dc,Jc,lam,Q,R);
tg = linspace(0,T,nT);
opts = odeset('RelTol',1e-8,'AbsTol',1e-10,'Events',@(t,p) mvst_odecap(p,1e100));
rhs = @(t,p) reshape(-mvst_ric_ct(reshape(p,n,n),md),[],1);
sol = ode45(rhs,[T 0],PT(:),opts);
ok = sol.x(end)==0 && isempty(sol.xe) && all(isfinite(sol.y(:)));
if ~ok
    if nargout<4
        error('mvst:dre_ct_poisson:incomplete','The integration did not reach time zero with finite data.');
    end
    P = []; K = []; return
end
P = reshape(deval(sol,tg),n,n,nT);
K = zeros(m,n,nT);
for k = 1:nT
    P(:,:,k) = (P(:,:,k)+P(:,:,k).')/2;
    [~,K(:,:,k)] = mvst_ric_ct(P(:,:,k),md);
end
end

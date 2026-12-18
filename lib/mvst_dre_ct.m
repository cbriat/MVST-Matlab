function [t, Pt, P0, Kt] = mvst_dre_ct(md, T, Pterm, reltol)
%MVST_DRE_CT  Backward solution of the continuous-time differential I-GRE.
%   [t,Pt,P0,Kt] = MVST_DRE_CT(MD,T,PTERM) integrates Pdot = -G(P) backward
%   on [0,T] from P(T)=PTERM, where G is the I-GRE residual (MVST_RIC_CT).
%   Returns increasing times t, the trajectory Pt(:,:,k)=P(t(k)), the
%   horizon-T dual variable P0=P(0), and the optimal gains Kt(:,:,k).
%   MVST_DRE_CT(...,RELTOL) sets the ODE relative tolerance (default 1e-8).
%
%   Example:
%       md = mvst_mode([-1 0.5; 0 -2], [1;1], eye(2), 1);
%       [t,Pt,P0] = mvst_dre_ct(md, 5);
%
%   See also MVST_RIC_CT, MVST_CARE_CT, MVST_DRE_CT_TV, MVST_SOLVE_FINITE.
if ~isstruct(md) || ~isfield(md, 'A')
    error('mvst:dre_ct:mode', ...
        'MD must be a mode struct from MVST_MODE (missing field .A).');
end
if nargin < 4 || isempty(reltol); reltol = 1e-8; end
if nargin < 3 || isempty(Pterm);  Pterm  = zeros(md.n); end
validateattributes(T,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(reltol,{'numeric'},{'scalar','real','finite','positive'});
n = md.n;
if ~isequal(size(Pterm), [n n])
    error('mvst:dre_ct:dim', 'PTERM must be %d x %d to match the mode.', n, n);
end
odefun = @(tt,pv) reshape(-mvst_ric_ct(reshape(pv,n,n), md), [], 1);
% A large finite value is possible even for a linear equation. Stop only
% to avoid overflow and require integration over the whole horizon.
opts = odeset('RelTol',reltol,'AbsTol',reltol*1e-2, ...
              'Events',@(tt,pv) mvst_odecap(pv,1e100));
[ts,Pv,te] = ode45(odefun,[T 0],Pterm(:),opts);
if ~isempty(te) || ts(end)~=0 || any(~isfinite(Pv(:)))
    error('mvst:dre_ct:incomplete','The backward integration did not reach time zero with finite data.');
end
[t, idx] = sort(ts);  Pv = Pv(idx,:);
Pt = zeros(n,n,numel(t));
Kt = zeros(md.m,n,numel(t));
for k = 1:numel(t)
    Pk = reshape(Pv(k,:), n, n);  Pk = (Pk+Pk.')/2;
    Pt(:,:,k) = Pk;
    [~, Kt(:,:,k)] = mvst_ric_ct(Pk, md);
end
P0 = Pt(:,:,1);
end

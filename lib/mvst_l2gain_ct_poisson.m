function gam = mvst_l2gain_ct_poisson(A, Bw, C, Dw, Cc, Dwc, Jc, lam, Dr, Thoriz, rtol)
%MVST_L2GAIN_CT_POISSON  Finite-horizon gain estimate with Poisson jumps.
%   GAM = MVST_L2GAIN_CT_POISSON(A,BW,C,DW,CC,DWC,JC,LAM,DR,THORIZ) returns
%   the mean-square L2-gain by bisection for the Ito system
%       dx = (A x + Bw w)dt + sum_l (Cc{l} x + Dwc{l} w) dW_l
%            + sum_r ((Jc{r} - I) x + Dr{r} w) dEta_r,
%   with output z = C x + Dw w, Poisson rates LAM(r).  The disturbance may
%   drive the spontaneous resets through the jump-disturbance channels Dr{r}
%   (a cell matching Jc; empty or omitted for state-only resets).  Feasibility
%   of a trial gamma is decided by integrating the stochastic bounded-real
%   Riccati equation
%       -Sdot = A'S + S A + sum_l Cc{l}'S Cc{l}
%               + sum_r LAM(r)(Jc{r}'S Jc{r} - S) + C'C
%               + v(S) Theta(S)^{-1} v(S)',
%       v(S)     = S Bw + sum_l Cc{l}'S Dwc{l}
%                        + sum_r LAM(r) Jc{r}'S Dr{r} + C'Dw,
%       Theta(S) = gamma^2 I - Dw'Dw - sum_l Dwc{l}'S Dwc{l}
%                        - sum_r LAM(r) Dr{r}'S Dr{r},
%   backward from S(T)=0 over THORIZ (default 60). The trial must reach
%   the endpoint with Theta positive definite. This finite-horizon estimate
%   need not bound the infinite-horizon gain from above. RTOL (default 1e-3)
%   controls the bisection. Missing trailing state or disturbance diffusion
%   channels are zero. The two lists use the same Brownian channel order.
%
%   See also MVST_L2GAIN_CT, MVST_GAME_GAMMA_CT_POISSON, MVST_CARE_CT_POISSON.
if size(A,1) ~= size(A,2)
    error('mvst:l2gain_ct_poisson:notSquare', 'A must be square.');
end
if size(Bw,1) ~= size(A,1)
    error('mvst:l2gain_ct_poisson:dim', 'BW must have %d rows to match A.', size(A,1));
end
if size(C,2) ~= size(A,1)
    error('mvst:l2gain_ct_poisson:dim', 'C must have %d columns to match A.', size(A,1));
end
if nargin < 10 || isempty(Thoriz); Thoriz = 60; end
% optional relative bisection tolerance RTOL (default 1e-3, added 2026-10-04)
if nargin < 11 || isempty(rtol); rtol = 1e-3; end
n = size(A,1); m = size(Bw,2);
if nargin < 9; Dr = {}; end
if isempty(Dw) || isequal(Dw,0); Dw = zeros(size(C,1),m); end
if ~isequal(size(Dw),[size(C,1) m]) || ~ismatrix(A) || ~ismatrix(C) || ~ismatrix(Bw)
    error('mvst:l2gain_ct_poisson:dim','Check the dimensions of A, Bw, C and Dw.');
end
Cc = channels(Cc,n,n,'Ac');
Dwc = channels(Dwc,n,m,'Dwc');
q = max(numel(Cc),numel(Dwc));
if numel(Cc)<q; Cc(end+1:q) = {zeros(n)}; end
if numel(Dwc)<q; Dwc(end+1:q) = {zeros(n,m)}; end
Jc = channels(Jc,n,n,'Jf');
Dr = channels(Dr,n,m,'Bdf');
if numel(lam)~=numel(Jc) || numel(Dr)>numel(Jc) || ...
        ~isnumeric(lam) || ~isreal(lam) || any(~isfinite(lam(:)) | lam(:)<0)
    error('mvst:l2gain_ct_poisson:jumps','Each jump needs one nonnegative rate and at most one disturbance matrix.');
end
if numel(Dr)<numel(Jc); Dr(end+1:numel(Jc)) = {zeros(n,m)}; end
validateattributes(Thoriz,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(rtol,{'numeric'},{'scalar','real','finite','positive'});
dnorm = norm(Dw);
lo = dnorm + 1e-6;
hi = max(2*lo, 1.0);
for kk = 1:60
    if feasible(hi); break; end
    hi = hi*2;
    if kk == 60
        warning('mvst:l2gain_ct_poisson:nohi','No feasible gamma bracketed.');
        gam = hi; return;
    end
end
while (hi - lo) > rtol*max(1,hi)
    mid = 0.5*(lo+hi);
    if feasible(mid); hi = mid; else; lo = mid; end
end
gam = hi;

    function ok = feasible(g)
        Rg = g^2*eye(m) - Dw.'*Dw;
        [~,pch] = chol((Rg+Rg.')/2);
        if pch ~= 0; ok = false; return; end
        big = 1e6;
        opts = odeset('RelTol',1e-6,'AbsTol',1e-8, ...
                      'Events',@(s,p) escape(p,Rg,big));
        try
            [ss,Y,te] = ode45(@(s,p) rhs(p,Rg), [0 Thoriz], zeros(n*n,1), opts);
            % The escape() event stops before Theta degenerates; the isfinite
            % backstop guards the corner where ode45 returns ss(end)=Thoriz with
            % a NaN state (a NaN derivative does not truncate the time span).
            ok = isempty(te) && ss(end) == Thoriz && all(isfinite(Y(end,:)));
        catch
            ok = false;                       % integrator failure = escape
        end
    end

    function dp = rhs(p, Rg)
        S = reshape(p,n,n); S = (S+S.')/2;
        mult = zeros(n); v = S*Bw + C.'*Dw; Th = Rg;
        for l = 1:numel(Cc)
            mult = mult + Cc{l}.'*S*Cc{l};
            v  = v  + Cc{l}.'*S*Dwc{l};
            Th = Th - Dwc{l}.'*S*Dwc{l};
        end
        pois = zeros(n);
        for r = 1:numel(Jc)
            pois = pois + lam(r)*(Jc{r}.'*S*Jc{r} - S);
            v  = v  + lam(r)*(Jc{r}.'*S*Dr{r});
            Th = Th - lam(r)*(Dr{r}.'*S*Dr{r});
        end
        G = A.'*S + S*A + mult + pois + C.'*C + v*(Th\v.');
        G = (G+G.')/2; dp = G(:);
    end

    function [val, terminate, dir] = escape(p, Rg, big)
        % stop on norm blow-up or loss of pivot positive-definiteness
        S = reshape(p,n,n); S = (S+S.')/2;
        Th = Rg;
        for l = 1:numel(Cc); Th = Th - Dwc{l}.'*S*Dwc{l}; end
        for r = 1:numel(Jc); Th = Th - lam(r)*(Dr{r}.'*S*Dr{r}); end
        val = [big - norm(p); min(eig((Th+Th.')/2)) - 1e-9];
        terminate = [1; 1]; dir = [-1; -1];
    end
end

function c = channels(x,n,m,name)
if isempty(x)
    c = {};
elseif iscell(x)
    c = reshape(x,1,[]);
elseif isnumeric(x) && ndims(x)<=3
    c = cell(1,size(x,3));
    for k=1:numel(c); c{k}=x(:,:,k); end
else
    error('mvst:l2gain_ct_poisson:dim','Invalid channel list for %s.',name);
end
for k=1:numel(c)
    if ~isnumeric(c{k}) || ~isreal(c{k}) || ~isequal(size(c{k}),[n m]) || any(~isfinite(c{k}(:)))
        error('mvst:l2gain_ct_poisson:dim','%s channel %d must be a finite real %d by %d matrix.',name,k,n,m);
    end
end
end

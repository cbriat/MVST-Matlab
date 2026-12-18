function [gstar, Pinf, info] = mvst_game_gamma_ct(Afun, Bu, Bw, Q, Ru, Tlong, Cc, Dwc, rtol, threl)
%MVST_GAME_GAMMA_CT  State-feedback H-infinity game with running weights Q and Ru.
%   For constant A, GSTAR is the smallest tested positive level for which
%   the algebraic game Riccati equation has passed the numerical checks.
%   PINF is the solution at GSTAR. INFO reports the relative equation error,
%   the smallest eigenvalue of the disturbance block, and the spectral
%   abscissae of the controlled and saddle second-moment dynamics.
%   Tlong is unused for constant A. RTOL and THREL default to 1e-6.
%   A failed trial can result from numerical difficulties. INFO.lo is
%   therefore not a proof of infeasibility.
%
%   For a function handle A(t), return only a FINITE-HORIZON estimate on
%   [0,Tlong] with zero terminal value, PINF = P(0) and INFO.mode = 'finite'.
%   No infinite-horizon conclusion follows in this case.
%
%   CC and DWC are the state and disturbance diffusion channels, respectively.
%   See also MVST_GAME_DRE_CT, MVST_GAME_GAMMA_SD_HELD.
if size(Q,1) ~= size(Q,2)
    error('mvst:game_gamma_ct:notSquare', 'Q must be square.');
end
if size(Bu,1) ~= size(Q,1) || size(Bw,1) ~= size(Q,1)
    error('mvst:game_gamma_ct:dim', 'BU and BW must have %d rows to match Q.', size(Q,1));
end
if nargin < 6 || isempty(Tlong); Tlong = 30; end
if nargin < 7; Cc  = {}; end
if nargin < 8; Dwc = {}; end
if nargin < 9; rtol = []; end
if nargin < 10 || isempty(threl); threl = 1e-6; end
if isempty(rtol); rtol = 1e-6; end
validateattributes(rtol,{'numeric'},{'real','scalar','positive','<',1});
validateattributes(threl,{'numeric'},{'real','scalar','positive','<',1});
validateattributes(Tlong,{'numeric'},{'real','scalar','positive','finite'});
n = size(Q,1); m = size(Bw,2);
if ~iscell(Cc); Cc = tocell3(Cc); end
if ~iscell(Dwc); Dwc = tocell3(Dwc); end
qd = max(numel(Cc),numel(Dwc));
Cc(end+1:qd) = {zeros(n)}; Dwc(end+1:qd) = {zeros(n,m)};
for l = 1:qd
    validateattributes(Cc{l},{'numeric'},{'real','finite','size',[n n]});
    validateattributes(Dwc{l},{'numeric'},{'real','finite','size',[n m]});
end
validateattributes(Q,{'numeric'},{'real','finite','nonempty'});
validateattributes(Ru,{'numeric'},{'real','finite','size',[size(Bu,2) size(Bu,2)]});
validateattributes(Bu,{'numeric'},{'real','finite','2d','nonempty'});
validateattributes(Bw,{'numeric'},{'real','finite','2d','nonempty'});
[~,flag] = chol(Ru);
if flag || ~issymmetric(Ru) || ~issymmetric(Q) || min(eig(Q)) < -100*eps(norm(Q))
    error('mvst:game_gamma_ct:weights','Require Q positive semidefinite and Ru positive definite.');
end
if isa(Afun,'function_handle')
    warning('mvst:game_gamma_ct:finite','A(t) gives only a finite-horizon estimate on [0,%g].',Tlong);
    [gstar,Pinf,info] = finitegame(Afun,Bu,Bw,Q,Ru,Tlong,Cc,Dwc,rtol,threl,1e6);
    return
end
validateattributes(Afun,{'numeric'},{'real','finite','size',[n n]});
A = Afun; U = Bu*(Ru\Bu.');
lo = 0; hi = 1; Pinf = [];
for it = 1:60
    [ok,Pinf,info] = algebraic(A,U,Bw,Q,Cc,Dwc,hi,threl,[]);
    if ok; break; end
    lo = hi; hi = hi*1.6;
end
if ~ok
    error('mvst:game_gamma_ct:nohi','No stabilizing algebraic solution was verified.');
end
for it = 1:100
    if hi-lo <= rtol*hi; break; end
    mid = (hi+lo)/2;
    [ok,P,candidate] = algebraic(A,U,Bw,Q,Cc,Dwc,mid,threl,Pinf);
    if ok
        hi = mid; Pinf = P; info = candidate;
    else
        lo = mid;
    end
end
gstar = hi;
info.lo = lo; info.hi = hi; info.threl = threl; info.mode = 'algebraic';
end

function [ok,P,info] = algebraic(A,U,B,Q,C,D,g,threl,seed)
% The stable invariant subspace gives the deterministic solution.
% Newton's equation uses the adjoint of the saddle covariance generator.
n = size(A,1); m = size(B,2); ok = false; P = []; info = [];
H = [A B*B.'/g^2-U; -Q -A.'];
if any(~isfinite(H(:))); return; end
[V,T] = schur(H,'complex');
select = real(diag(T)) < 0;
if nnz(select) ~= n; return; end
[V,~] = ordschur(V,T,select);
if rcond(V(1:n,1:n)) < 1e-14; return; end
P = V(n+1:end,1:n)/V(1:n,1:n);
P = real((P+P')/2);
if ~isempty(seed) && ~isempty(C); P = seed; end
for it = 1:60
    if any(~isfinite(P(:))); return; end
    Th = g^2*eye(m); W = P*B; F = A.'*P+P*A+Q-P*U*P;
    scale = 2*norm(A)*norm(P)+norm(Q)+norm(P*U*P);
    for l = 1:numel(C)
        Th = Th-D{l}.'*P*D{l};
        W = W+C{l}.'*P*D{l};
        X = C{l}.'*P*C{l}; F = F+X; scale = scale+norm(X);
    end
    Th = (Th+Th.')/2;
    theta = min(eig(Th));
    if theta < threl*g^2; return; end
    K = Th\W.'; F = F+W*K; F = (F+F.')/2;
    err = norm(F)/max(realmin,scale+norm(W*K));
    Ac = A-U*P; As = Ac+B*K;
    L = kron(eye(n),As.')+kron(As.',eye(n));
    for l = 1:numel(C)
        Z = C{l}+D{l}*K; L = L+kron(Z.',Z.');
    end
    if err <= 1e-11
        if min(eig(P)) < -1e-10*norm(P); return; end
        Lc = kron(eye(n),Ac.')+kron(Ac.',eye(n));
        for l = 1:numel(C); Lc = Lc+kron(C{l}.',C{l}.'); end
        sc = max(real(eig(Lc))); ss = max(real(eig(L)));
        ok = sc < -100*eps(norm(Lc)) && ss < -100*eps(norm(L));
        info = struct('equationError',err,'thetaMin',theta, ...
                      'controlAbscissa',sc,'saddleAbscissa',ss);
        return
    end
    if rcond(L) < 1e-14; return; end
    P = P-reshape(L\F(:),n,n); P = (P+P.')/2;
end
end

function [gstar, Pinf, info] = finitegame(Afun, Bu, Bw, Q, Ru, Tlong, Cc, Dwc, rtol, threl, cap)
%FINITEGAME  Bisection with the boundedness + uniform Isaacs-margin test.
if ~iscell(Cc);  Cc  = tocell3(Cc);  end
if ~iscell(Dwc); Dwc = tocell3(Dwc); end
n = size(Q,1); m = size(Bw,2);
qd = max(numel(Cc), numel(Dwc));
if numel(Cc)  < qd; Cc(end+1:qd)  = {zeros(n)};   end
if numel(Dwc) < qd; Dwc(end+1:qd) = {zeros(n,m)}; end
BuRu = Bu*(Ru\Bu.');

    function [ok, P0, thmin] = feasible(g)
        P0 = []; thmin = NaN;
        eps_th = threl*g^2;
        opts = odeset('RelTol',1e-7,'AbsTol',1e-9, ...
                      'Events',@(tt,p) ev(p,g,eps_th));
        try
            [tt, Y] = ode45(@(tt,p) -rhs(tt,p,g), [Tlong 0], zeros(n*n,1), opts);
        catch
            ok = false; return                % integrator failure = escape
        end
        ok = (tt(end) == 0) && all(isfinite(Y(:)));
        if ~ok; return; end
        th = zeros(numel(tt),1); nr = th;
        for k = 1:numel(tt)
            P = reshape(Y(k,:),n,n); P = (P+P.')/2;
            th(k) = min(eig(pivot(P,g))); nr(k) = norm(P);
        end
        thmin = min(th);
        ok = (thmin >= eps_th) && (max(nr) < cap);
        if ok; P0 = reshape(Y(end,:),n,n); P0 = (P0+P0.')/2; end
    end

    function Th = pivot(P, g)
        Th = g^2*eye(m);
        for l = 1:qd; Th = Th - Dwc{l}.'*P*Dwc{l}; end
        Th = (Th+Th.')/2;
    end

    function dP = rhs(t, p, g)
        A = mvst_evalc(Afun, t);
        P = reshape(p,n,n); P = (P+P.')/2;
        mult = zeros(n); v = P*Bw;
        for l = 1:qd
            mult = mult + Cc{l}.'*P*Cc{l};
            v = v + Cc{l}.'*P*Dwc{l};
        end
        Th = pivot(P, g);
        [~,pc] = chol(Th);
        if pc ~= 0; dP = nan(n*n,1); return; end
        G = A.'*P + P*A + Q + mult - P*BuRu*P + v*(Th\v.');
        G = (G+G.')/2; dP = G(:);
    end

    function [val, term, dir] = ev(p, g, eps_th)
        P = reshape(p,n,n); P = (P+P.')/2;
        val = [cap - norm(p); min(eig(pivot(P,g))) - eps_th];
        term = [1; 1]; dir = [-1; -1];
    end

lo = 0; hi = 1.0;
for it = 1:60
    if feasible(hi); break; end
    lo = hi; hi = hi*1.6;
    if it == 60
        error('mvst:game_gamma_ct:nohi','no feasible gamma found');
    end
end
while (hi - lo) > rtol*max(1,hi)
    mid = 0.5*(lo+hi);
    if feasible(mid); hi = mid; else; lo = mid; end
end
gstar = hi;
[~, Pinf, thmin] = feasible(hi);
info = struct('lo',lo,'hi',hi,'threl',threl,'thetaMin',thmin,'mode','finite','Tlong',Tlong);
end

% ------------------------------------------------------------------------
function c = tocell3(X)
%TOCELL3  Slice a 3-D array along its 3rd dimension into a row cell.
if iscell(X)
    c = X;
elseif isempty(X)
    c = {};
else
    p = size(X, 3);
    c = cell(1, p);
    for k = 1:p; c{k} = X(:,:,k); end
end
end

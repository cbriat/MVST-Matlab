function res = mvst_game_sos(sys, game, dwell, mode, opts)
%MVST_GAME_SOS  State-feedback attenuation by sum-of-squares synthesis.
%   RES = MVST_GAME_SOS(SYS,GAME,DWELL,MODE,OPTS) searches for a
%   bounded-real certificate Y=P^(-1), W=Ku*Y for the flow or step cost
%        x'*Q*x + u'*Ru*u - gamma^2*w'*w.
%   SYS.A0, Bu and Bw specify the dynamics. Pair multiplicative channels
%   Ac and Bc in the third dimension. The disturbance enters only the
%   drift or the deterministic part of the discrete transition.
%   The continuous-time model admits Poisson resets Jf with rates lamf
%   and control matrices BJf, and scheduled resets J with control
%   matrices BJ. Jump controls have no separate cost. All data are real.
%   GAME.Q is positive semidefinite and GAME.Ru is positive definite.
%
%   DWELL.type is 'arbitrary' (default), 'discrete', 'periodic',
%   'minimum' or 'range'. For the last three cases give Tbar or the
%   pair Tmin, Tmax and optionally deg (default 2). The default scheduled
%   reset in these three cases is the identity. DWELL.alpha is a
%   nonnegative flow shift (default 0).
%   MODE is 'gamma' for bisection (default) or 'feas' for a fixed
%   GAME.gamma (default 1). OPTS selects the solver via MVST_OPTS.
%
%   Check RES.feas first. On numerical acceptance, gamma and gammastar
%   give the trial level, P(tau) the storage matrix and Ku(tau) the
%   control gain at elapsed time tau. On flows Kw(tau)=Bw'*P(tau)/gamma^2
%   maximizes the disturbance term for this storage. In discrete time
%   Kw is empty. Feasibility alone does not establish a game saddle.
%   Kffun(tau) and KJfun(tau) give the Poisson and scheduled reset gains
%   when applicable. For minimum dwell-time the timer stops at Tbar.
%   Kf and KJ give matrices only for constant or fixed-time gains.
%   On failure the levels are NaN and storage and gains are empty.
%   RES.slack, RES.info.solverinfo and the bisection history RES.hist
%   describe the numerical tests. Numerical rejection is inconclusive.
%
%   See also MVST_GAME_GAMMA, MVST_DISSYN_SOS, MVST_GAME_SOS_SELFTEST.

if nargin == 1 && ischar(sys) && strcmp(sys,'selftest')
    res = mvst_game_sos_selftest(); return;
end
if nargin < 4 || isempty(mode); mode = 'gamma'; end
if nargin < 3 || isempty(dwell); dwell = struct('type','arbitrary'); end
if nargin < 5; opts = struct(); end
if ~isstruct(sys) || ~isscalar(sys)
    error('mvst:game_sos:input', ...
        'SYS must be a rich struct with fields .A0, .Bu, .Bw.');
end
for f = {'A0','Bu','Bw'}
    if ~isfield(sys,f{1}) || isempty(sys.(f{1}))
        error('mvst:game_sos:input', 'SYS.%s is required.', f{1});
    end
end
if nargin < 2 || ~isstruct(game) || ~isscalar(game)
    error('mvst:game_sos:input', ...
        'GAME must be a struct carrying the weights .Q and .Ru.');
end
[sys,game,dwell] = check_data(sys,game,dwell);
n = size(sys.A0,1); mu = size(sys.Bu,2); mw = size(sys.Bw,2);
solver = mvst_opts(opts,true,'sos');

switch mode
    case 'gamma'
        res = bisect_gamma(sys, game, dwell, n, mu, mw, solver);
    case 'feas'
        g = getf(game,'gamma',1);
        validateattributes(g,{'numeric'},{'real','finite','scalar','positive'});
        res = solve_once(sys, game, dwell, n, mu, mw, g, solver);
        res = finish_gains(res, sys, mu, mw, dwell);
    otherwise
        error('mvst:game_sos:mode','unknown mode "%s"', mode);
end
end

% =========================================================================
function res = bisect_gamma(sys, game, dwell, n, mu, mw, solver)
% Keep an accepted solution together with its own trial level.
lo = 1e-3; hi = 1; hist = [];
for k = 1:31
    res = solve_once(sys, game, dwell, n, mu, mw, hi, solver);
    hist(end+1,:) = [hi, res.slack]; %#ok<AGROW>
    if res.feas, break; end
    hi = 2*hi;
end
if res.feas
    for it = 1:26
        mid = 0.5*(lo + hi);
        r = solve_once(sys, game, dwell, n, mu, mw, mid, solver);
        hist(end+1,:) = [mid, r.slack]; %#ok<AGROW>
        if r.feas, hi = mid; res = r; else, lo = mid; end
    end
    res = finish_gains(res,sys,mu,mw,dwell);
end
res.hist = sortrows(hist,1);
end

% =========================================================================
function res = solve_once(sys, game, dwell, n, mu, mw, gam, solver)
tol    = 1e-7;
Rcap   = 1e4;                      % certificate-magnitude cap 0 < Y <= Rcap I
epsY   = 1e-6;                     % Y >= epsY I  (so P = Y^{-1} exists)
alpha  = getf(dwell,'alpha',0);
Cq = realsqrt_psd(game.Q);        % Q = Cq^*Cq
Cr = realsqrt_psd(game.Ru);       % Ru = Cr^*Cr

isTimer = any(strcmp(dwell.type,{'periodic','minimum','range'}));
deg = getf(dwell,'deg', 2*isTimer);
switch dwell.type
    case {'periodic','minimum'}; T = dwell.Tbar;
    case 'range';                T = dwell.Tmax;
    otherwise;                   T = 1;
end

pvar th; sl = dpvar('sl');
prog = sosprogram(th); prog = sosdecvar(prog, sl);
mons = monomials(th, 0:deg);
[prog, Y] = sospolymatrixvar(prog, mons, [n n], 'symmetric');
[prog, W] = sospolymatrixvar(prog, mons, [mu n]);
q  = size(sys.Ac,3);  pf = size(sys.Jf,3);  p = size(sys.J,3);
Wf = zeros(mu,n); WJ = zeros(mu,n);
if pf > 0; [prog, Wf] = sospolymatrixvar(prog, mons, [mu n]); end
if p  > 0; [prog, WJ] = sospolymatrixvar(prog, mons, [mu n]); end
gt = th*(1-th);

slk = sl;

% ------------------------------------------------ flow (or DT) game condition
if strcmp(dwell.type,'discrete')
    Phi = discrete_game(sys, Y, W, gam, Cq, Cr, n, mw, q);
    prog = matle(prog, Phi, slk);              % Phi <= -slk I
else
    Ydot = diff(Y, th)/T;
    Phi = flow_game(sys, Y, Ydot, W, Wf, alpha, gam, Cq, Cr, n, mu, mw, q, pf);
    switch dwell.type
        case 'arbitrary'
            prog = matle(prog, Phi, slk);
        case {'periodic','minimum','range'}
            nP = size(Phi,1);
            [prog, S1] = sospolymatrixvar(prog, monomials(th,0:2*deg), [nP nP], 'symmetric');
            prog = matsos(prog, -Phi - slk*eye(nP) - gt*S1);
            prog = matsos(prog, S1);
    end
    if strcmp(dwell.type,'minimum')            % frozen tail at theta = 1
        Phi0 = flow_game(sys, subs(Y,th,1), zeros(n), subs(W,th,1), subs(Wf,th,1), ...
                         alpha, gam, Cq, Cr, n, mu, mw, q, pf);
        prog = matle(prog, Phi0, slk);
    end
end

% ------------------------------------------------- scheduled-jump condition
if p > 0 && ~strcmp(dwell.type,'discrete')
    switch dwell.type
        case 'arbitrary'
            Dj = jump_game(sys, Y, Y, WJ, n, p);
            prog = matle(prog, Dj, slk);
        case {'periodic','minimum'}
            Dj = jump_game(sys, subs(Y,th,1), subs(Y,th,0), subs(WJ,th,1), n, p);
            prog = matle(prog, Dj, slk);
        case 'range'
            Dj = jump_game(sys, Y, subs(Y,th,0), WJ, n, p);
            gm = (th - dwell.Tmin/T)*(dwell.Tmax/T - th);
            nj = size(Dj,1);
            [prog, Sj] = sospolymatrixvar(prog, monomials(th,0:2*deg), [nj nj], 'symmetric');
            prog = matsos(prog, -Dj - slk*eye(nj) - gm*Sj);
            prog = matsos(prog, Sj);
    end
end

% Divide the upper bound by Rcap to avoid poorly scaled solver data.
% On the timer interval the free multiplier is scaled accordingly.
if isTimer
    [prog, Xlo] = sospolymatrixvar(prog, monomials(th,0:2*deg), [n n], 'symmetric');
    prog = matsos(prog, Y - epsY*eye(n) - gt*Xlo);   prog = matsos(prog, Xlo);
    [prog, Xhi] = sospolymatrixvar(prog, monomials(th,0:2*deg), [n n], 'symmetric');
    prog = matsos(prog, eye(n) - Y/Rcap - gt*Xhi);   prog = matsos(prog, Xhi);
else
    prog = matsos(prog, Y - epsY*eye(n));
    prog = matsos(prog, eye(n) - Y/Rcap);
end

prog = sossetobj(prog, -sl);
[prog, info] = mvst_sossolve(prog, mvst_sosopts(solver));
res = struct('type',dwell.type,'slack',NaN,'feas',false,'gamma',NaN, ...
    'gammastar',NaN,'P',[],'Ku',[],'Kw',[],'KJ',[],'Kf',[], ...
    'KJfun',[],'Kffun',[],'hist',[]);
res.info = struct('Y',[],'W',[],'Wf',[],'WJ',[],'T',T,'deg',deg, ...
    'alpha',alpha,'solverinfo',info,'trial',gam);
if ~mvst_sos_solution_available(prog,info), return; end
res.slack = double(sosgetsol(prog,sl));
if ~isfinite(res.slack) || res.slack <= tol, return; end

% Check the original inequalities, independently of the SOS multipliers.
Yv = sosgetsol(prog,Y);
coef = mvst_stabz_coefficients(Yv,deg);
if ~mvst_stabz_positive(coef,0,epsY/2), return; end
cap = -coef; cap(:,:,1) = cap(:,:,1) + Rcap*eye(n);
if ~mvst_stabz_positive(cap,0,-tol*Rcap), return; end
if ~check_block(prog,Phi,deg,0,tol), return; end
if strcmp(dwell.type,'minimum') && ~check_block(prog,Phi0,0,0,tol), return; end
if p > 0
    if strcmp(dwell.type,'range')
        if ~check_block(prog,Dj,deg,dwell.Tmin/T,tol), return; end
    elseif ~check_block(prog,Dj,0,0,tol)
        return
    end
end
res.info.Y = Yv; res.info.W = sosgetsol(prog,W);
if pf > 0, res.info.Wf = sosgetsol(prog,Wf); end
if p > 0, res.info.WJ = sosgetsol(prog,WJ); end
res.feas = true; res.gamma = gam; res.gammastar = gam;
end

function ok = check_block(prog,expr,deg,a,tol)
coef = mvst_stabz_coefficients(sosgetsol(prog,expr),deg);
ok = mvst_stabz_positive(-coef,a,tol);
end

function C = flow_game(sys, Y, Ydot, W, Wf, alpha, gam, Cq, Cr, n, mu, mw, q, pf)
% Bounded-real GAME flow synthesis block (require C <= 0).  Core state block
%   G11 = -Ydot + He(A0 Y + Bu W) + 2 alpha Y - (sum lamf) Y ,
% augmented with:
%   - disturbance w:  off-diag Bw at (state,w),  diag -gam^2 I
%       (Schur of the negative w-block adds + gam^{-2} Bw Bw^* to G11);
%   - state performance:  off-diag (Cq Y)^*, diag -I  (adds Y Q Y);
%   - control performance: off-diag (Cr W)^*, diag -I (adds W^* Ru W);
%   - Brownian second moment (l): off-diag (Ac_l Y + Bc_l W)^*, diag -Y;
%   - Poisson (r): off-diag lamf_r (Jf_r Y + BJf_r Wf)^*, diag -lamf_r Y.
% Each transition term enters through its second moment.
lamf = sys.lamf;
AY  = sys.A0*Y + sys.Bu*W;
G11 = -Ydot + (AY + AY.') + 2*alpha*Y;
if pf > 0; G11 = G11 - sum(lamf)*Y; end
g2  = gam^2;
% ---- gain core: state / disturbance / state-perf / control-perf ----
CqY = Cq*Y;   nq = size(Cq,1);
CrW = Cr*W;
core = [ G11,        sys.Bw,      CqY.',        CrW.'      ; ...
         sys.Bw.',  -g2*eye(mw),  zeros(mw,nq), zeros(mw,mu); ...
         CqY,        zeros(nq,mw),-eye(nq),      zeros(nq,mu); ...
         CrW,        zeros(mu,mw), zeros(mu,nq),-eye(mu)     ];
Ncore = size(core,1);
% ---- Brownian + Poisson second-moment Schur channels (couple to state) ----
Rrow = []; Dblk = [];
for l = 1:q
    V = sys.Ac(:,:,l)*Y + sys.Bc(:,:,l)*W;
    Rrow = [Rrow, V.'];               %#ok<AGROW> couples to state only
    Dblk = blkdiagcat(Dblk, -Y);
end
for r = 1:pf
    Z = sys.Jf(:,:,r)*Y + sys.BJf(:,:,r)*Wf;
    Rrow = [Rrow, lamf(r)*Z.'];       %#ok<AGROW>
    Dblk = blkdiagcat(Dblk, -lamf(r)*Y);
end
if isempty(Rrow)
    C = core;
else
    nc = size(Rrow,2);
    Rfull = [Rrow; zeros(Ncore-n, nc)];        % zeros against w / perf blocks
    C = [ core, Rfull ; Rfull.', Dblk ];
end
C = (C + C.')/2;
end

% -------------------------------------------------------------------------
function D = jump_game(sys, Yend, Y0, WJ, n, p)
% Scheduled-jump synthesis block (require D <= 0), state reset only:
%   [ -Yend , row_r[Z_r^*] ; col_r[Z_r] , -I_p (x) Y0 ], Z_r = J_r Yend + BJ_r WJ.
% Schur -> sum_r Z_r^* Y0^{-1} Z_r - Yend <= 0, the Y = P^{-1} image of the
% jump Riccati inequality (dwell-time game, th:game:periodic).  No jump-channel
% L2 term is carried (sampled-data games reset the state and score in flow).
Zrow = []; Zcol = [];
for r = 1:p
    Zr = sys.J(:,:,r)*Yend + sys.BJ(:,:,r)*WJ;
    Zrow = [Zrow, Zr.']; Zcol = [Zcol; Zr];   %#ok<AGROW>
end
D = [ -Yend, Zrow ; Zcol, -blkdiagrep(Y0,p) ];
D = (D + D.')/2;
end

% -------------------------------------------------------------------------
function D = discrete_game(sys, Y, W, gam, Cq, Cr, n, mw, q)
% The first row represents the state before the transition. The second
% represents the disturbance. Only the deterministic transition sees Bw.
% Eliminating the transition blocks gives the sum of the congruences
% by [A0*Y+Bu*W, Bw] and [Ac_l*Y+Bc_l*W, 0] against Y^(-1).
M = sys.A0*Y + sys.Bu*W;
Z = [M.'; sys.Bw.'];
for l = 1:q
    Ml = sys.Ac(:,:,l)*Y + sys.Bc(:,:,l)*W;
    Z = [Z, [Ml.'; zeros(mw,n)]]; %#ok<AGROW>
end
Cz = [Cq*Y; Cr*W]; nz = size(Cz,1);
G = [Cz.'; zeros(mw,nz)];
core = [-Y zeros(n,mw); zeros(mw,n) -gam^2*eye(mw)];
D = [core, Z, G; Z.', -blkdiagrep(Y,q+1), zeros(n*(q+1),nz); ...
     G.', zeros(nz,n*(q+1)), -eye(nz)];
D = (D+D.')/2;
end

function res = finish_gains(res, sys, mu, ~, dwell)
if ~res.feas, return; end
Y = res.info.Y; W = res.info.W; T = res.info.T; n = size(sys.A0,1);
pvar th;
if strcmp(dwell.type,'minimum')
    theta = @(tau) min(tau/T,1);
else
    theta = @(tau) tau/T;
end
Yfun = @(tau) evalmat(Y,th,theta(tau),n,n);
gain = @(M,tau) evalmat(M,th,theta(tau),mu,n)/Yfun(tau);
res.P = @(tau) inv(Yfun(tau));
res.Ku = @(tau) gain(W,tau);
if ~strcmp(dwell.type,'discrete')
    Bw = sys.Bw; gamma = res.gamma;
    res.Kw = @(tau) (Bw.'/Yfun(tau))/gamma^2;
end
if ~isempty(sys.Jf)
    Wf = res.info.Wf;
    res.Kffun = @(tau) gain(Wf,tau);
    if res.info.deg == 0, res.Kf = res.Kffun(0); end
end
if ~isempty(sys.J)
    WJ = res.info.WJ;
    res.KJfun = @(tau) gain(WJ,tau);
    if res.info.deg == 0 || ~strcmp(dwell.type,'range') || dwell.Tmin == T
        res.KJ = res.KJfun(T);
    end
end
end

function prog = matle(prog, EXPR, slk)
% EXPR <= -slk I  as a matrix SOS (constant multiplier: plain LMI).
nn = size(EXPR,1);
prog = sosmatrixineq(prog, -EXPR - slk*eye(nn));
end
function prog = matsos(prog, EXPR); prog = sosmatrixineq(prog, EXPR); end

function M = evalmat(P, th, theta, r, c)
if isnumeric(P); M = P; else; M = double(subs(P, th, theta)); end
M = reshape(M, r, c);
end

function S = realsqrt_psd(Q)
% Real symmetric PSD square root Q = S^*S (S returned, size n x n).
Q = (Q + Q.')/2;
[U,D] = eig(Q); d = max(real(diag(D)),0);
S = diag(sqrt(d))*U.';
S = real(S);
end

function B = blkdiagrep(Y, k)
n = size(Y,1); if k==0; B = zeros(0); return; end
B = [];
for i = 1:k
    row = [];
    for j = 1:k; if i==j; row=[row,Y]; else; row=[row,zeros(n)]; end; end %#ok<AGROW>
    B = [B; row]; %#ok<AGROW>
end
end

function B = blkdiagcat(B, X)
% Append X on the block diagonal of B (both square; sizes may differ).
if isempty(B); B = X; return; end
[a,~] = size(B); [c,~] = size(X);
B = [ B, zeros(a,c) ; zeros(c,a), X ];
end

function [sys,game,dwell] = check_data(sys,game,dwell)
if ~isstruct(dwell) || ~isscalar(dwell)
    error('mvst:game_sos:dwell','Expected a dwell-time structure.');
end
dwell.type = getf(dwell,'type','arbitrary');
timer = any(strcmp(dwell.type,{'minimum','periodic','range'}));
switch dwell.type
    case {'periodic','minimum'}
        validateattributes(getf(dwell,'Tbar',[]),{'numeric'},{'real','finite','scalar','positive'});
    case 'range'
        validateattributes(getf(dwell,'Tmin',[]),{'numeric'},{'real','finite','scalar','positive'});
        validateattributes(getf(dwell,'Tmax',[]),{'numeric'},{'real','finite','scalar','>=',dwell.Tmin});
    case {'arbitrary','discrete'}
        dwell.deg = 0;
    otherwise
        error('mvst:game_sos:dwell','Unsupported dwell-time type.');
end
validateattributes(getf(dwell,'deg',2*timer),{'numeric'},{'real','scalar','integer','nonnegative','finite'});
validateattributes(getf(dwell,'alpha',0),{'numeric'},{'real','scalar','nonnegative','finite'});
if strcmp(dwell.type,'discrete') && getf(dwell,'alpha',0)~=0
    error('mvst:game_sos:unsupported','A flow shift does not apply to a discrete transition.');
end
for data = {sys,game}
    for key = {'Dwc','Bwc','Dw','Bd','Bdf','Jw','BwJ','BwJf','BwJc','F', ...
            'DJ','DJw','DJu','CJ','S','Su','Sw','Ruw','QJ','SJ','RJ','Rdc', ...
            'Jc','lam','BuJc','modes','Pi','Pig','Ptr'}
        v = getf(data{1},key{1},[]);
        if ~isempty(v) && (~isnumeric(v) || any(v(:)~=0))
            error('mvst:game_sos:unsupported','Unsupported nonzero field %s.',key{1});
        end
    end
end
n = size(sys.A0,1); mu = size(sys.Bu,2); mw = size(sys.Bw,2);
validateattributes(sys.A0,{'numeric'},{'real','finite','size',[n n]});
validateattributes(sys.Bu,{'numeric'},{'real','finite','size',[n mu]});
validateattributes(sys.Bw,{'numeric'},{'real','finite','size',[n mw]});
game.Q = getf(game,'Q',zeros(n));
game.Ru = getf(game,'Ru',eye(mu));
validateattributes(game.Q,{'numeric'},{'real','finite','size',[n n]});
validateattributes(game.Ru,{'numeric'},{'real','finite','size',[mu mu]});
[~,flag] = chol(game.Ru);
if flag || ~issymmetric(game.Ru) || ~issymmetric(game.Q) || ...
        min(eig(game.Q)) < -100*eps(norm(game.Q))
    error('mvst:game_sos:weights','Q must be positive semidefinite and Ru positive definite.');
end

sys.Ac = channel(sys,'Ac',n,n);
sys.Bc = channel(sys,'Bc',n,mu);
if isempty(sys.Ac), sys.Ac = zeros(n,n,size(sys.Bc,3)); end
sys.Bc = paired(sys.Bc,sys.Ac,n,mu,'Bc');
sys.J = channel(sys,'J',n,n);
if isempty(sys.J) && timer, sys.J = eye(n); end
sys.BJ = paired(channel(sys,'BJ',n,mu),sys.J,n,mu,'BJ');
% A constant certificate is unchanged by an uncontrolled identity reset.
% Its jump inequality holds with equality for every Y.
if timer && getf(dwell,'deg',2)==0 && isequal(sys.J,eye(n)) && ~any(sys.BJ(:))
    sys.J=zeros(n,n,0); sys.BJ=zeros(n,mu,0);
end
sys.Jf = channel(sys,'Jf',n,n);
sys.BJf = paired(channel(sys,'BJf',n,mu),sys.Jf,n,mu,'BJf');
pf = size(sys.Jf,3);
rates = getf(sys,'lamf',ones(1,pf));
if ~isnumeric(rates) || ~isreal(rates) || (pf>0 && ~isvector(rates)) || ...
        numel(rates)~=pf || ~all(isfinite(rates(:))) || any(rates(:)<0)
    error('mvst:game_sos:rates','Specify one nonnegative finite rate per Poisson reset.');
end
if strcmp(dwell.type,'discrete') && (~isempty(sys.J) || pf>0)
    error('mvst:game_sos:unsupported','Use A0 for the discrete transition and omit jump channels.');
end
active = rates(:)>0;
sys.Jf = sys.Jf(:,:,active);
sys.BJf = sys.BJf(:,:,active);
sys.lamf = reshape(rates(active),1,[]);
end

function X = channel(sys,name,n,m)
X = getf(sys,name,zeros(n,m,0));
if ~isnumeric(X) || ~isreal(X) || ndims(X)>3 || ...
        size(X,1)~=n || size(X,2)~=m || ~all(isfinite(X(:)))
    error('mvst:game_sos:data','Invalid channel array %s.',name);
end
end

function B = paired(B,A,n,m,name)
if isempty(B), B = zeros(n,m,size(A,3)); end
if size(B,3)~=size(A,3)
    error('mvst:game_sos:data','Unmatched channel count for %s.',name);
end
end

function v = getf(s,f,d)
if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

function res = mvst_stabz_sd_range(sys, opts)
%MVST_STABZ_SD_RANGE  Held-input synthesis on a bounded sampling interval.
% SYS.A and SYS.Bu are the plant drift and input matrices. Omit both diffusion arrays
% for a deterministic plant. For q Brownian motions supply both SYS.Ac
% (n-by-n-by-q) and SYS.Bc (n-by-m-by-q). Page l of each corresponds
% to the same Brownian motion. Use a zero matrix for an absent term.
% Supply 0 < opts.Tmin <= opts.Tmax < Inf. The timer starts at zero after
% each update. The gain acts on [x;u] just before the next update.
%
% opts.mode selects the jump LMI, with J0 = diag(I,0) and BJ = [0;I].
%   scheduled (default)  Z = J0*Y(theta)+BJ*UJ(theta). Impose
%     [rho*Y(theta) Z'; Z Y(0)] >= s*I throughout the sampling window.
%     KJ(theta) = UJ(theta)/Y(theta), where theta is the elapsed period.
%   constant  Freeze Y at Tmin and use constant UJ in the same block.
%     When Tmax > Tmin, also impose the flow LMI without the derivative
%     over the frozen interval. At equality there is no such interval.
%   slack  Keep Y variable and set Z = J0*Ys+BJ*U with constant Ys,U.
%     [rho*Y(0) Z; Z' Ys+Ys'-Y(theta)] >= s*I. The gain KJ = U/Ys is
%     constant. Projection with [I -G], G = J0+BJ*KJ, gives
%     rho*Y(0)-G*Y(theta)*G' >= s*(I+G*G').
%
% The non-strict flow LMI includes alpha*Y. Strict decrease at updates
% suffices for bounded periods. Y <= I fixes the scale. Options include
% deg (default 4), alpha >= 0 (0), 0 < rho <= 1 (1), slack (0, requested jump margin)
% and solver (see mvst_sossolve). The objective is s - opts.slack.
%
% RES.feas requires solver success, objective above 1e-7 and numerical
% checks of the recovered inequalities on the timer interval. Inspect
% RES.solverInfo for numerical failures. A failed solve alone does not
% establish infeasibility. Evaluate RES.KJfun(theta) at the actual period.
% RES.KJ is empty when the gain may vary with the period. RES.info
% contains the recovered polynomial matrices in the normalized timer.
%
% See also EX_STABZ_SDRANGE, MVST_STABZ_SOS.

if nargin < 2; opts = struct(); end
oo = mvst_opts(opts);
if ~isfield(sys,'A')  || isempty(sys.A);  error('mvst:sdrange:A','SYS.A required.');  end
if ~isfield(sys,'Bu') || isempty(sys.Bu); error('mvst:sdrange:Bu','SYS.Bu required.'); end
A = sys.A; Bu = sys.Bu; n = size(A,1); m = size(Bu,2);
Ac = getf(sys,'Ac',[]); Bc = getf(sys,'Bc',[]);
if isempty(Ac) && isempty(Bc)
    q = 0;
elseif isempty(Ac) || isempty(Bc)
    error('mvst:sdrange:diffusionPair', ...
        'Supply both Ac and Bc. Use zeros(n,n,q) or zeros(n,m,q) for an absent term.');
else
    q = size(Ac,3);
    if ndims(Ac)>3 || ndims(Bc)>3 || size(Ac,1)~=n || size(Ac,2)~=n || ...
            size(Bc,1)~=n || size(Bc,2)~=m || size(Bc,3)~=q
        error('mvst:sdrange:diffusionSize', ...
            'Ac must be n-by-n-by-q and Bc n-by-m-by-q with the same channel count q.');
    end
end

Tmin = getf(opts,'Tmin',[]); Tmax = getf(opts,'Tmax',[]);
if isempty(Tmin) || isempty(Tmax); error('mvst:sdrange:T','OPTS.Tmin and OPTS.Tmax required.'); end
if ~(isscalar(Tmin) && isscalar(Tmax) && isfinite(Tmax) && Tmin > 0 && Tmax >= Tmin); error('mvst:sdrange:Trange','Need 0 < Tmin <= Tmax.'); end
mode  = lower(getf(opts,'mode','scheduled'));
deg   = getf(opts,'deg',4);
sreq  = getf(opts,'slack',0);
if ~(isscalar(sreq) && isfinite(sreq) && sreq >= 0)
    error('mvst:sdrange:slack','The requested jump margin must be finite and nonnegative.');
end
alpha = getf(opts,'alpha',0);
rho   = getf(opts,'rho',1);
if ~(isnumeric(alpha) && isreal(alpha) && isscalar(alpha) && isfinite(alpha) && alpha>=0 && ...
        isnumeric(rho) && isreal(rho) && isscalar(rho) && rho>0 && rho<=1)
    error('mvst:stabz:rate','Use finite alpha >= 0 and 0 < rho <= 1.');
end
tol   = 1e-7;

% ---------------------------------------------------- held-input lift
N  = n + m;
tA = [A Bu; zeros(m,N)];
tAl = cell(1,q);
for l = 1:q; tAl{l} = [Ac(:,:,l) Bc(:,:,l); zeros(m,N)]; end
J0 = [eye(n) zeros(n,m); zeros(m,N)];
BJ = [zeros(n,m); eye(m)];

isConst = strcmp(mode,'constant');
isSlack = strcmp(mode,'slack');
if ~(isConst || isSlack || strcmp(mode,'scheduled'))
    error('mvst:sdrange:mode','OPTS.mode must be scheduled | constant | slack.');
end
if isConst; T = Tmin; else; T = Tmax; end   % slack keeps Y free on [0,Tmax]

pvar th; sl = dpvar('sl');
prog = sosprogram(th); prog = sosdecvar(prog, sl);
mons = monomials(th, 0:deg);
[prog, Y]  = sospolymatrixvar(prog, mons, [N N], 'symmetric');
if isConst
    [prog, UJ] = sospolymatrixvar(prog, monomials(th,0), [m N]);   % constant refresh
elseif isSlack
    [prog, Ys] = sospolymatrixvar(prog, monomials(th,0), [N N]);   % constant slack (not symmetric)
    [prog, U]  = sospolymatrixvar(prog, monomials(th,0), [m N]);   % constant U, K_J = U Ys^{-1}
else
    [prog, UJ] = sospolymatrixvar(prog, mons, [m N]);              % scheduled refresh
end
gt = th*(1-th);
sfix = sl + sreq;                     % strict jump margin = optimized slack + request

% The whole decay margin is imposed at jumps. For positive window width
% the frozen flow block of the constant formulation cannot be strict.
% ------------------------------------------------------------- flow LMI
Yp = diff(Y, th);
Phif = flow_block(tA, tAl, Y, Yp/T, alpha, N, q);
[prog, S1] = sospolymatrixvar(prog, monomials(th,0:2*deg), size(Phif), 'symmetric');
prog = sosmatrixineq(prog, -Phif - gt*S1);   % non-expansive flow, no strict margin
prog = sosmatrixineq(prog, S1);

% -------------------------------------- frozen-tail flow LMI (constant mode)
if isConst && Tmax > Tmin
    Ymin  = subs(Y, th, 1);           % Y(Tmin) (flat certificate on the window)
    PhifT = flow_block(tA, tAl, Ymin, zeros(N), alpha, N, q);   % Ydot = 0
    prog  = sosmatrixineq(prog, -PhifT);                         % non-expansive
end

% ------------------------------------------------------------- jump LMI (strict)
Y0 = subs(Y, th, 0);
if isConst
    Yend = subs(Y, th, 1);            % Y(Tmin)
    Phij = jump_block(J0, BJ, Yend, Y0, UJ, rho);
    prog = sosmatrixineq(prog, -Phij - sfix*eye(size(Phij,1)));
elseif isSlack
    % Author's dilated (Finsler) constant-gain jump family over [Tmin,Tmax]:
    % Y(theta) FREE, constant slack Ys and constant U.  Phij is the <=0 block.
    if Tmax > Tmin
        Phij = slack_block(J0, BJ, Y, Y0, Ys, U, rho);   % Y = Y(theta) over window
        gm = (th - Tmin/T)*(Tmax/T - th);
        [prog, Sj] = sospolymatrixvar(prog, monomials(th,0:2*deg), size(Phij), 'symmetric');
        prog = sosmatrixineq(prog, -Phij - sfix*eye(size(Phij,1)) - gm*Sj);
        prog = sosmatrixineq(prog, Sj);
    else                               % degenerate window Tmin==Tmax: single LMI
        Yend = subs(Y, th, 1);         % th=1 maps to tau = T = Tmax
        Phij = slack_block(J0, BJ, Yend, Y0, Ys, U, rho);
        prog = sosmatrixineq(prog, -Phij - sfix*eye(size(Phij,1)));
    end
elseif Tmax > Tmin
    Phij = jump_block(J0, BJ, Y, Y0, UJ, rho);          % over [Tmin,Tmax]
    gm = (th - Tmin/T)*(Tmax/T - th);
    [prog, Sj] = sospolymatrixvar(prog, monomials(th,0:2*deg), size(Phij), 'symmetric');
    prog = sosmatrixineq(prog, -Phij - sfix*eye(size(Phij,1)) - gm*Sj);
    prog = sosmatrixineq(prog, Sj);
else                                   % degenerate window Tmin==Tmax: single LMI
    Yend = subs(Y, th, 1);             % th=1 maps to tau = T = Tmax
    Phij = jump_block(J0, BJ, Yend, Y0, subs(UJ,th,1), rho);
    prog = sosmatrixineq(prog, -Phij - sfix*eye(size(Phij,1)));
end

% ------------------------------------------- normalization Y <= I (scale-fix)
[prog, Xi] = sospolymatrixvar(prog, monomials(th,0:2*deg), [N N], 'symmetric');
prog = sosmatrixineq(prog, eye(N) - Y - gt*Xi);
prog = sosmatrixineq(prog, Xi);

prog = sossetobj(prog, -sl);
o = mvst_sosopts(oo);
[prog, solverInfo] = mvst_sossolve(prog, o);
res = struct('mode',mode,'Tmin',Tmin,'Tmax',Tmax,'solverInfo',solverInfo, ...
    'slack',NaN,'feas',false,'KJ',[],'KJfun',[],'info',struct());
[ok,res.status,res.slack] = mvst_stabz_solution(prog,solverInfo,sl,tol);
if ~ok, return; end
Yv   = sosgetsol(prog, Y);
if isSlack
    Ysv = sosgetsol(prog, Ys);
    Uv  = sosgetsol(prog, U);
else
    UJv = sosgetsol(prog, UJ);
end

if isConst
    Yend = evalmat(Yv, th, 1, N, N);      % Y(Tmin)
    UJc  = evalmat(UJv, th, 0, m, N);     % constant
    if rcond(Yend) < 1e-12, return; end
    Kc = UJc / Yend;
    gain = @(theta) Kc;
elseif isSlack
    Ysc = evalmat(Ysv, th, 0, N, N);      % constant slack Ys
    Uc  = evalmat(Uv,  th, 0, m, N);      % constant U
    if rcond(Ysc) < 1e-12, return; end
    Kc  = Uc / Ysc;                       % K_J = U Ys^{-1} (theta-independent)
    gain = @(theta) Kc;
else
    Kc = [];
    gain = @(theta) evalmat(UJv, th, theta/T, m, N) / evalmat(Yv, th, theta/T, N, N);
end
% Check the recovered inequalities before exposing any gain.
C = mvst_stabz_coefficients(Yv,deg);
if ~mvst_stabz_positive(C,0,1e-12), return; end
if isConst || isSlack
    H = zeros(m,N,deg+1);
    for k = 1:deg+1, H(:,:,k) = Kc*C(:,:,k); end
else
    H = mvst_stabz_coefficients(UJv,deg);
end
% In the dilated design the requested margin refers to the dilated
% jump block. Check that block and the recovered constant gain separately.
margin = sreq;
if isSlack
    G = zeros(2*N,2*N,deg+1);
    G(:,:,1) = -slack_block(J0,BJ,C(:,:,1),C(:,:,1),Ysc,Uc,rho);
    for k = 2:deg+1
        G(N+1:end,N+1:end,k) = -C(:,:,k);
    end
    if ~mvst_stabz_positive(G,Tmin/T,sreq+1e-12), return; end
    margin = 0;
end
if ~check_design(C,H,tA,tAl,J0,BJ,T,Tmin,Tmax,isConst,alpha,rho,margin)
    return
end
res.feas = true;
res.status = 'verified';
res.KJfun = gain;
if isConst || isSlack || Tmin == Tmax || deg == 0
    res.KJ = res.KJfun(Tmin);
end
if isSlack
    res.info = struct('Y',Yv,'UJ',Uv,'G',Ysv,'T',T,'deg',deg,'N',N,'n',n,'m',m,'th',th);
else
    res.info = struct('Y',Yv,'UJ',UJv,'T',T,'deg',deg,'N',N,'n',n,'m',m,'th',th);
end
end

% ==========================================================================
function ok = check_design(C,H,A,noise,J,B,T,Tmin,Tmax,frozen,alpha,rho,margin)
% Compare the recovered polynomial with the original flow and jump
% inequalities of the timer-dependent design. C is a polynomial in t/T.
ok = false;
n = size(C,1);
d = size(C,3)-1;
q = numel(noise);
F = zeros(n*(q+1),n*(q+1),d+1);
G = zeros(2*n,2*n,d+1);
for k = 1:d+1
    Y = C(:,:,k);
    F(:,:,k) = -flow_block(A,noise,Y,zeros(n),alpha,n,q);
    Z = J*Y+B*H(:,:,k);
    G(:,:,k) = [rho*Y Z.'; Z (k==1)*C(:,:,1)];
end
if frozen && Tmax>Tmin && ~mvst_stabz_positive(sum(F,3),0,0), return; end
for k = 1:d
    F(1:n,1:n,k) = F(1:n,1:n,k)+(k/T)*C(:,:,k+1);
end
if ~mvst_stabz_positive(F,0,0), return; end
ok = mvst_stabz_positive(G,Tmin/T,margin+1e-12);
end

function P = flow_block(tA, tAl, Y, Ydot, alpha, N, q)
% [ -Ydot + He(tilde A Y) + alpha Y , row_l (tilde A_l Y)^* ;
%    *                              , -I_q kron Y ]   (covariance-level +alpha Y)
AY = tA*Y;
P11 = -Ydot + (AY + AY.') + alpha*Y;
Vrow = []; Vcol = [];
for l = 1:q
    V = tAl{l}*Y; Vrow = [Vrow, V.']; Vcol = [Vcol; V]; %#ok<AGROW>
end
P = [ P11, Vrow ; Vcol, -blkdiagrep(Y, q) ];
end

function P = jump_block(J0, BJ, Yend, Y0, UJ, rho)
% [ -rho Yend , (J_0 Yend + B_J U_J)^* ; * , -Y0 ]   (covariance-level rho)
Z = J0*Yend + BJ*UJ;
P = [ -rho*Yend, Z.' ; Z, -Y0 ];
end

function P = slack_block(J0, BJ, Ytheta, Y0, Ys, U, rho)
% Dilated (single-slack Finsler) constant-gain jump block, covariance domain
% (<=0 convention: this returns P with -P the PSD dilated block).  With
% Z := J_0 Ys + B_J U = (J_0 + B_J K_J) Ys, K_J = U Ys^{-1}, He[W] := W + W^*:
%   -P = [ rho Y(0) ,   Z              ;
%          Z^*       ,   He[Ys] - Y(theta) ] >= 0.
% The (2,2) He-corner He[Ys] - Y(theta) is the slack corner (a -(Ys+Ys^*)-type
% term relative to +Y(theta)).  By He[Ys] - Y(theta) <= Ys^* Y(theta)^{-1} Ys
% (Young: (Ys - Y(theta))^* Y(theta)^{-1}(Ys - Y(theta)) >= 0) and a Schur
% complement on that corner, the slack CANCELS exactly (Ys Ys^{-1} = I) and the
% block implies the covariance jump contraction
%   (J_0 + B_J K_J) Y(theta) (J_0 + B_J K_J)^* <= rho Y(0)   (all theta),
% the very inequality certified by the scheduled block, but now with Y(theta)
% period-dependent (free SOS) and Ys, U (hence K_J) CONSTANT.
Z  = J0*Ys + BJ*U;
He = @(W) W + W.';
P  = [ -rho*Y0,   -Z            ;
       -Z.',       Ytheta - He(Ys) ];
end

function B = blkdiagrep(Y, k)
n = size(Y,1); if k == 0; B = zeros(0); return; end
B = [];
for i = 1:k
    row = [];
    for j = 1:k; if i==j; row=[row,Y]; else; row=[row,zeros(n)]; end; end %#ok<AGROW>
    B = [B; row]; %#ok<AGROW>
end
end

function M = evalmat(P, th, theta, r, c)
if isnumeric(P); M = P; else; M = double(subs(P, th, theta)); end
M = reshape(M, r, c);
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s,f) && ~isempty(s.(f)); v = s.(f); else; v = d; end
end

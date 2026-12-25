function res = mvst_stabz_sos(sys, dwell, opts)
%MVST_STABZ_SOS  Generic SOSTOOLS state-feedback stabilization synthesis for
%  linear impulsive Hermitian matrix-valued systems, covering every dwell-time
%  type of the Stabilization chapter.  Each stabilization example formats its
%  data into SYS, picks a dwell-time type in DWELL, and this function solves the
%  synthesis condition (the flow / jump / tail linear matrix inequalities of
%  Theorems th:stab:stabz, th:stab:stabzdwell, th:stab:stabzMDT,
%  th:stab:stabzRDT, th:stab:stabzpoisson) as a matrix sum-of-squares program
%  in the timer with SOSTOOLS + SeDuMi.
%
%  Single flow control u = K x and, where present, single spontaneous-jump
%  control uf = Kf x and single scheduled-jump control uJ = KJ x; the input
%  matrices act as selectors.
%
%  SYS fields (any omitted field defaults to "none"):
%    .A0  n x n         flow drift
%    .B0  n x m         flow input selector
%    .Ac  n x n x q     flow noise channels (Brownian OR Levy: pass sqrt(c_l) A_l,
%                       and fold the Levy mean drift sum_l mu_l A_l into A0)
%    .Bc  n x m x q     input-multiplicative noise selectors
%                       Ac or Bc alone supplies the channel count. The
%                       missing array is zero. If both occur, counts must agree.
%    .Jf  n x n x pf    SPONTANEOUS (Poisson) jump maps, rate-weighted into flow
%    .BJf n x m x pf    spontaneous-jump input selectors
%    .lamf 1 x pf       finite nonnegative Poisson rates (default one)
%    .J   n x n x p     SCHEDULED (dwell-time) jump maps (p>1 => noisy jumps)
%    .BJ  n x m x p     scheduled-jump input selectors
%  For periodic or range dwell-time, omitting J and BJ leaves the state
%  unchanged when the timer returns to zero. Supply J explicitly with BJ.
%
%  DWELL:
%    .type  'arbitrary' | 'discrete' | 'periodic' | 'minimum' | 'range'
%           ('arbitrary' = constant certificate / CT persistent flowing;
%            a purely spontaneous-Poisson system is 'arbitrary' with .Jf/.lamf
%            and no scheduled .J; 'discrete' = persistent-jumping DT synthesis.)
%    .Tbar  scalar (periodic, minimum) ;  .Tmin,.Tmax (range)
%    .deg   timer polynomial degree (default 2; forced 0 for arbitrary/discrete)
%    .alpha,.rho  alpha >= 0 and 0 < rho <= 1 (defaults 0, 1), at the COVARIANCE
%           level: the certified state decays as X ~ e^{-alpha t} rho^kappa,
%           so the flow (1,1) block carries +alpha Y and the jump (1,1) block
%           is scaled by rho (NOT 2 alpha / rho^2); reported rates are the
%           covariance rates directly, with no halving or rooting.
%
%  Check RES.feas before using the gains. RES.solverInfo contains the
%  backend diagnostics. RES.status is 'verified' on numerical success
%  or identifies the failed check ('solver', 'solution', 'slack' or
%  'verification'). Failure gives no proof of infeasibility.
%  RES.slack is the solver value. RES.verified requires numerical
%  checks of the original matrix inequalities over the timer interval.
%  A failed check leaves all gain fields empty.
%    Kfun(tau)   flow or discrete-time gain
%    Kffun(tau)  spontaneous-jump gain
%    KJfun(tau)  scheduled-jump gain
%  Use elapsed time since the last scheduled jump or the initial time.
%  Evaluate jump gains before the reset. A spontaneous jump leaves the
%  timer unchanged. For minimum dwell-time the gains freeze at Tbar.
%  Kf and KJ are empty when the corresponding gain may vary with time.
%  For a constant gain they contain the matrix. Absent jump channels
%  have empty handles and zero matrices. If .feas is false both jump gains are empty.
%
%  OPTS (struct or MVST.OPTIONS, optional): .solver selects the SDP backend
%  ('sedumi' (default) | 'sdpt3' | 'mosek' | 'nosdp'), normalized by MVST_OPTS.
%
%  SYS may also be a THIN mode/system struct (MVST_MODE / MVST_SYSTEM): if it
%  lacks the .A0 field it is routed through MVST_TORICH to the rich naming.

if nargin < 3; opts = struct(); end
if ~isfield(dwell,'type') || ~any(strcmp(dwell.type,{'arbitrary','discrete','periodic','minimum','range'}))
    error('mvst:stabz:type','Unknown dwell-time type.');
end
oo = mvst_opts(opts);
if isfield(sys,'modes') && isscalar(sys.modes)
    md = sys.modes{1};
    md.J = mvst_getf(sys,'J',mvst_getf(md,'J',[]));
    sys = md;
end
if ~isfield(sys,'A0'); sys = mvst_torich(sys); end
n = size(sys.A0,1);
if ~isfield(sys,'B0') || isempty(sys.B0)
    % The control may enter only through a noise or reset channel.
    m = 0;
    for field = {'Bc','BJf','BJ'}
        if isfield(sys,field{1}) && ~isempty(sys.(field{1}))
            m = size(sys.(field{1}),2);
            break
        end
    end
    sys.B0 = zeros(n,m);
end
m = size(sys.B0,2);
sys = fill_defaults(sys, n, m);
if isempty(sys.J) && any(strcmp(dwell.type,{'periodic','range'}))
    sys.J = eye(n);
    sys.BJ = zeros(n,m);
end
q = size(sys.Ac,3);  pf = size(sys.Jf,3);  p = size(sys.J,3);
alpha = getf(dwell,'alpha',0);  rho = getf(dwell,'rho',1);  tol = 1e-7;
if ~(isnumeric(alpha) && isreal(alpha) && isscalar(alpha) && isfinite(alpha) && alpha>=0 && ...
        isnumeric(rho) && isreal(rho) && isscalar(rho) && rho>0 && rho<=1)
    error('mvst:stabz:rate','Use finite alpha >= 0 and 0 < rho <= 1.');
end
% Persistent-flowing / persistent-jumping switches (th:stab:relax /
% th:stab:persjump): the "persistent" side is only required non-expansive
% (no strict slack), so all decay is carried by the other side.
persist = getf(dwell,'persist','none');
% A purely discrete test has only a jump inequality. A flow without
% scheduled resets must also provide its own strict decrease.
if strcmp(dwell.type,'discrete') || p == 0
    persist = 'none';
end
flowSlack = double(~strcmp(persist,'jumping'));    % flow strict unless persistent jumping
jumpSlack = double(~strcmp(persist,'flowing'));    % jump strict unless persistent flowing
% Levy flow noise enters the second moment only through its variance rate:
% the caller passes Ac = sqrt(c_l) A_l (Brownian is c=1) and folds the Levy
% mean-rate drift sum_l mu_l A_l into A0.  Levy/Poisson/noisy JUMPS are the
% Jf/lamf (spontaneous) and multi-channel J (scheduled) data.

isTimer = any(strcmp(dwell.type,{'periodic','minimum','range'}));
deg = 0;
if isTimer, deg = getf(dwell,'deg',2); end
switch dwell.type
    case {'periodic','minimum'}; T = dwell.Tbar;
    case 'range';                T = dwell.Tmax;
    otherwise;                   T = 1;
end

pvar th; sl = dpvar('sl');
prog = sosprogram(th); prog = sosdecvar(prog, sl);
mons = monomials(th, 0:deg);
[prog, Y] = sospolymatrixvar(prog, mons, [n n], 'symmetric');
[prog, U] = sospolymatrixvar(prog, mons, [m n]);
Uf = zeros(m,n); UJ = zeros(m,n);
if pf > 0; [prog, Uf] = sospolymatrixvar(prog, mons, [m n]); end
if p  > 0; [prog, UJ] = sospolymatrixvar(prog, mons, [m n]); end
gt = th*(1-th);

% ------------------------------------------------------------- flow condition
if strcmp(dwell.type,'discrete')
    Phi = discrete_block(sys, Y, U, rho, n, q);
    prog = matsos(prog, -Phi - (flowSlack*sl)*eye(size(Phi,1)));
else
    Yp = diff(Y, th);
    Phif = flow_block(sys, Y, Yp/T, U, Uf, alpha, n, q, pf);
    fsl = flowSlack*sl;
    switch dwell.type
        case 'arbitrary'
            prog = matsos(prog, -Phif - fsl*eye(size(Phif,1)));
        case {'periodic','minimum','range'}
            [prog, S1] = sospolymatrixvar(prog, monomials(th,0:2*deg), size(Phif), 'symmetric');
            prog = matsos(prog, -Phif - fsl*eye(size(Phif,1)) - gt*S1);
            prog = matsos(prog, S1);
    end
    if strcmp(dwell.type,'minimum')                    % frozen tail at theta=1
        PhifT = flow_block(sys, subs(Y,th,1), zeros(n), subs(U,th,1), subs(Uf,th,1), alpha, n, q, pf);
        prog = matsos(prog, -PhifT - fsl*eye(size(PhifT,1)));
    end
end

% -------------------------------------------------- scheduled-jump condition
if p > 0 && ~strcmp(dwell.type,'discrete')
    jsl = jumpSlack*sl;
    switch dwell.type
        case 'arbitrary'
            Phij = jump_block(sys, Y, Y, UJ, rho, n, p);
            prog = matsos(prog, -Phij - jsl*eye(size(Phij,1)));
        case {'periodic','minimum'}
            Phij = jump_block(sys, subs(Y,th,1), subs(Y,th,0), subs(UJ,th,1), rho, n, p);
            prog = matsos(prog, -Phij - jsl*eye(size(Phij,1)));
        case 'range'
            Phij = jump_block(sys, Y, subs(Y,th,0), UJ, rho, n, p);
            gm = (th - dwell.Tmin/T)*(dwell.Tmax/T - th);
            [prog, Sj] = sospolymatrixvar(prog, monomials(th,0:2*deg), size(Phij), 'symmetric');
            prog = matsos(prog, -Phij - jsl*eye(size(Phij,1)) - gm*Sj);
            prog = matsos(prog, Sj);
    end
end

% A strict flow block with a noise channel, or a strict discrete block,
% already contains -Y on the whole domain. Otherwise impose positivity
% separately. The reset alone need not constrain Y between updates.
needLower = ~strcmp(dwell.type,'discrete') && (~flowSlack || q+pf == 0);
if needLower
    if isTimer
        [prog, Xlo] = sospolymatrixvar(prog, monomials(th,0:2*deg), [n n], 'symmetric');
        prog = matsos(prog, Y - sl*eye(n) - gt*Xlo);
        prog = matsos(prog, Xlo);
    elseif n > 1
        prog = matsos(prog, Y - sl*eye(n));
    end
end

% ------------------------------------------- normalization Y <= I (scale-fix)
if isTimer
    [prog, Xi] = sospolymatrixvar(prog, monomials(th,0:2*deg), [n n], 'symmetric');
    prog = matsos(prog, eye(n) - Y - gt*Xi);  prog = matsos(prog, Xi);
elseif n == 1 && needLower
    % Keep an SDP block for SeDuMi even when all constraints are scalar.
    prog = matsos(prog, [Y-sl,0;0,1-Y]);
else
    prog = matsos(prog, eye(n) - Y);
end

prog = sossetobj(prog, -sl);
o = mvst_sosopts(oo);
[prog,info] = mvst_sossolve(prog, o);
res = struct('type',dwell.type,'solverInfo',info,'status','solver', ...
    'feas',false,'verified',false,'slack',NaN,'info',struct(), ...
    'Kfun',[],'Kffun',[],'KJfun',[],'Kf',[],'KJ',[]);
[ok,res.status,res.slack] = mvst_stabz_solution(prog,info,sl,tol);
if ~ok, return; end
Yv = sosgetsol(prog, Y);
Uv = zeros(m,n); Ufv = Uv; UJv = Uv;
if m > 0
    Uv = sosgetsol(prog, U);
    if pf > 0, Ufv = sosgetsol(prog, Uf); end
    if p > 0, UJv = sosgetsol(prog, UJ); end
end

candidate = struct('Y',Yv,'U',Uv,'Uf',Ufv,'UJ',UJv,'T',T,'deg',deg);
if ~verify_solution(sys,dwell,candidate,alpha,rho,flowSlack,jumpSlack,res.slack), return; end
res.info = candidate;
res.status = 'verified';
res.verified = true;
res.feas = true;
theta = @(tau) tau/T;
if strcmp(dwell.type,'minimum'); theta = @(tau) min(tau/T,1); end
res.Kfun  = @(tau) evalmat(Uv,th,theta(tau),m,n) / evalmat(Yv,th,theta(tau),n,n);
res.Kf = zeros(m,n); res.KJ = zeros(m,n);
if ~strcmp(dwell.type,'discrete')
    if pf > 0
        active = any(sys.BJf(:,:,sys.lamf > 0),'all');
        [res.Kffun,res.Kf] = jump_gain(Ufv,Yv,th,m,n,dwell,T,deg,false,active);
    end
    if p > 0
        active = any(sys.BJ(:));
        [res.KJfun,res.KJ] = jump_gain(UJv,Yv,th,m,n,dwell,T,deg,true,active);
    end
end
end

% ==========================================================================
function P = flow_block(sys, Y, Ydot, U, Uf, alpha, n, q, pf)
% [ -Ydot+He(A0Y+B0U)+aY-(sum lamf)Y , row_l[V_l'] , row_r[sqrt(lamf_r) Zf_r'] ;
%   col_l[V_l] , -I_q kron Y , 0 ;
%   col_r[sqrt(lamf_r) Zf_r] , 0 , -I_pf kron Y ]   (covariance-level shift +aY)
AY = sys.A0*Y + sys.B0*U; lamf = sys.lamf;
P11 = -Ydot + (AY+AY.') + alpha*Y - sum(lamf)*Y;
Vrow=[];Vcol=[]; for l=1:q; V=sys.Ac(:,:,l)*Y+sys.Bc(:,:,l)*U; Vrow=[Vrow,V.']; Vcol=[Vcol;V]; end %#ok<AGROW>
Zrow = []; Zcol = [];
for r = 1:pf
    Z = sqrt(lamf(r))*(sys.Jf(:,:,r)*Y + sys.BJf(:,:,r)*Uf);
    Zrow = [Zrow,Z.']; Zcol = [Zcol;Z]; %#ok<AGROW>
end
P = [ P11, Vrow ; Vcol, -blkdiagrep(Y,q) ];
if pf > 0
    D = blkdiagrep(Y, pf);
    if q == 0
        % Poisson jumps without a Brownian diffusion.
        P = [P11, Zrow; Zcol, -D];
        return
    end
    zt = zeros(q*n, pf*n);
    P = [ P11, Vrow, Zrow ; Vcol, -blkdiagrep(Y,q), zt ; Zcol, zt.', -D ];
end
end

function P = jump_block(sys, Yend, Y0, UJ, rho, n, p)
% [ -rho Yend , row_r[Z_r'] ; col_r[Z_r] , -I_p kron Y0 ], Z_r=J_r Yend+BJ_r UJ
% (covariance-level jump scaling rho)
Zrow=[];Zcol=[];
for r=1:p; Zr=sys.J(:,:,r)*Yend+sys.BJ(:,:,r)*UJ; Zrow=[Zrow,Zr.']; Zcol=[Zcol;Zr]; end %#ok<AGROW>
P = [ -rho*Yend, Zrow ; Zcol, -blkdiagrep(Y0,p) ];
end

function P = discrete_block(sys, Y, U, rho, n, q)
% DT persistent-jumping synthesis: [ -rho Y , row_{l=0..q}[M_l'] ; col , -I kron Y ]
% (covariance-level jump scaling rho)
M0 = sys.A0*Y + sys.B0*U; Mrow = M0.'; Mcol = M0;
for l=1:q; Ml=sys.Ac(:,:,l)*Y+sys.Bc(:,:,l)*U; Mrow=[Mrow, Ml.']; Mcol=[Mcol; Ml]; end %#ok<AGROW>
P = [ -rho*Y, Mrow ; Mcol, -blkdiagrep(Y, 1+q) ];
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

function prog = matsos(prog, EXPR); prog = sosmatrixineq(prog, EXPR); end

function ok = verify_solution(sys,dwell,sol,alpha,rho,flowSlack,jumpSlack,slack)
% Rebuild the original LMIs from the recovered matrices in the normalized
% timer. All terms are affine, so the same blocks apply coefficient by
% coefficient. Check the whole interval including both limiting values.
ok = false;
n = size(sys.A0,1); q = size(sys.Ac,3);
pf = size(sys.Jf,3); p = size(sys.J,3);
T = sol.T; d = sol.deg;
Y = mvst_stabz_coefficients(sol.Y,d);
U = mvst_stabz_coefficients(sol.U,d);
Uf = mvst_stabz_coefficients(sol.Uf,d);
UJ = mvst_stabz_coefficients(sol.UJ,d);
if ~all(isfinite([Y(:); U(:); Uf(:); UJ(:)])), return; end
% All solver slacks use the normalization Y <= I. Check at least half
% the reported strict margin and a positive lower bound on Y.
% Allow a tolerance only for the upper normalization of Y.
tol = 1e-8;
margin = slack/2;
I = zeros(size(Y)); I(:,:,1) = eye(n);
if ~mvst_stabz_positive(Y,0,margin) || ~mvst_stabz_positive(I-Y,0,-tol), return; end
if strcmp(dwell.type,'discrete')
    ok = mvst_stabz_positive(-discrete_block(sys,Y,U,rho,n,q),0,margin);
    return
end
if ~flowSlack, flowMin = 0; else, flowMin = margin; end
if ~jumpSlack, jumpMin = 0; else, jumpMin = margin; end
D = zeros(size(Y));
for k = 1:d
    D(:,:,k) = (k/T)*Y(:,:,k+1);
end
F = zeros(n*(1+q+pf),n*(1+q+pf),d+1);
for k = 1:d+1
    F(:,:,k) = -flow_block(sys,Y(:,:,k),D(:,:,k),U(:,:,k),Uf(:,:,k),alpha,n,q,pf);
end
if ~mvst_stabz_positive(F,0,flowMin), return; end
if strcmp(dwell.type,'minimum')
    Fend = -flow_block(sys,sum(Y,3),zeros(n),sum(U,3),sum(Uf,3),alpha,n,q,pf);
    if ~mvst_stabz_positive(Fend,0,flowMin), return; end
end
if p == 0, ok = true; return; end
if strcmp(dwell.type,'range')
    J = zeros(n*(1+p),n*(1+p),d+1);
    for k = 1:d+1
        J(:,:,k) = -jump_block(sys,Y(:,:,k),(k==1)*Y(:,:,1),UJ(:,:,k),rho,n,p);
    end
    ok = mvst_stabz_positive(J,dwell.Tmin/T,jumpMin);
else
    J = -jump_block(sys,sum(Y,3),Y(:,:,1),sum(UJ,3),rho,n,p);
    ok = mvst_stabz_positive(J,0,jumpMin);
end
end

function [gain,K] = jump_gain(U,Y,th,m,n,dwell,T,deg,scheduled,active)
% At a scheduled jump the timer has a single value for periodic and
% minimum dwell-time. At a spontaneous jump it can be anywhere on the flow.
lo = 0; hi = Inf;
switch dwell.type
    case 'periodic'
        hi = T;
        if scheduled, lo = T; end
    case 'minimum'
        if scheduled, lo = T; end
    case 'range'
        hi = T;
        if scheduled, lo = dwell.Tmin; end
end
at = @(z) evalmat(U,th,z,m,n) / evalmat(Y,th,z,n,n);
if ~active
    K = zeros(m,n);
elseif deg == 0 || lo >= T
    K = at(min(lo/T,1));
else
    K = [];
    gain = @(tau) at(timer_value(tau,lo,hi,T));
    return
end
gain = @(tau) constant_gain(K,tau,lo,hi,T);
end

function K = constant_gain(K,tau,lo,hi,T)
timer_value(tau,lo,hi,T);
end

function z = timer_value(tau,lo,hi,T)
% Allow for roundoff when computing elapsed time from two jump times.
if ~isnumeric(tau) || ~isscalar(tau) || ~isreal(tau) || ~isfinite(tau) || tau < 0 || ...
        double(tau) < lo-8*eps(lo) || (isfinite(hi) && double(tau) > hi+8*eps(hi))
    error('mvst:stabz:timer','Supply an admissible elapsed time for this jump.');
end
z = min(max(double(tau),lo),T)/T;
end

function M = evalmat(P, th, theta, r, c)
if isnumeric(P); M = P; else; M = double(subs(P, th, theta)); end
M = reshape(M, r, c);
end

function sys = fill_defaults(sys, n, m)
if ~isfield(sys,'Ac') || isempty(sys.Ac)
    q = 0;
    if isfield(sys,'Bc') && ~isempty(sys.Bc), q = size(sys.Bc,3); end
    sys.Ac = zeros(n,n,q);
end
if ~isfield(sys,'Jf') || isempty(sys.Jf), sys.Jf = zeros(n,n,0); end
if ~isfield(sys,'J') || isempty(sys.J), sys.J = zeros(n,n,0); end
pairs = {'Ac','Bc'; 'Jf','BJf'; 'J','BJ'};
for i = 1:size(pairs,1)
    a = pairs{i,1}; b = pairs{i,2};
    count = size(sys.(a),3);
    if ~isfield(sys,b) || isempty(sys.(b))
        sys.(b) = zeros(n,m,count);
    end
    if ndims(sys.(a)) > 3 || size(sys.(a),1) ~= n || size(sys.(a),2) ~= n || ...
            ndims(sys.(b)) > 3 || size(sys.(b),1) ~= n || size(sys.(b),2) ~= m || ...
            size(sys.(b),3) ~= count
        error('mvst:stabz:channels','Incompatible sizes or channel counts for %s and %s.',a,b);
    end
end
pf = size(sys.Jf,3);
if ~isfield(sys,'lamf') || isempty(sys.lamf)
    sys.lamf = ones(1,pf);
elseif ~isnumeric(sys.lamf) || ~isreal(sys.lamf) || ~isvector(sys.lamf) || ...
        numel(sys.lamf) ~= pf || any(~isfinite(sys.lamf)) || any(sys.lamf < 0)
    error('mvst:stabz:rates','Supply one finite nonnegative rate per Poisson channel.');
end
end

function v = getf(s, f, d); if isfield(s,f)&&~isempty(s.(f)); v=s.(f); else; v=d; end; end

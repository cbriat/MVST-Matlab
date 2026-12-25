function res = mvst_dissyn_sos(sys, supply, dwell, mode, opts)
%MVST_DISSYN_SOS  Generic SOSTOOLS dissipative state-feedback SYNTHESIS program
%  for linear impulsive Hermitian matrix-valued systems: the synthesis
%  counterpart of the dissipativity ANALYSIS routine MVST_DISS_SOS and the
%  state-feedback sibling of the output-feedback routine MVST_DOF_SOS.  It
%  searches (SOSTOOLS + SeDuMi, matrix-SOS in the timer) for a state-feedback
%  gain K(tau) (and a jump gain K_J) rendering the closed loop dissipative with
%  respect to the quadratic supply priced by a port weight, over every
%  dwell-time regime of the chapter "Dissipativity-Based Synthesis".
%
%  ---------------------------------------------------------------------------
%  WHAT IS SOLVED (the book's convexified conditions).
%  ---------------------------------------------------------------------------
%  The closed-loop dissipation DLMIs (eq:disssyn:clDLMI) are bilinear in the
%  storage matrix S = -P and the gain K.  Following the same chapter
%  (Section~sec:disssyn:convex, Lemmas lem:disssyn:flow / lem:disssyn:jump) the
%  Schur STACKING of the completely positive channels, the CONGRUENCE by the
%  inverse storage matrix, and the CHANGE OF VARIABLES
%
%        W := S^{-1},   Y := K W,   Y_J := K_J W^-        (eq:disssyn:cov:flow,
%                                                          eq:disssyn:cov:jump)
%
%  turn them into the affine "synthesis blocks".  With the shorthands
%  (eq:disssyn:short:flow)
%        G0    = C W + Du Y,          V_l  = A_l W + B_l Y,
%        Phi11 = -Wdot + He(A0 W + B0 Y),
%        Phi12 = Bw - G0^* Pi2,       Phi22 = -Pi3 - He(Dw^* Pi2),
%  the FLOW synthesis block (eq:disssyn:Phif) is
%
%     Phi_f = [ Phi11     Phi12     row_l[V_l^*]    (N G0)^*  ]
%             [ *         Phi22     row_l[Bwl^*]    (N Dw)^*  ]  <= 0,
%             [ *         *         -I_q (x) W       0        ]
%             [ *         *         *               -I_nu     ]
%
%  and, with G_J = C_J W^- + DJu Y_J, Z_r = J_r W^- + BJ_r Y_J, the JUMP
%  synthesis block (eq:disssyn:Phij) is
%
%     Phi_j = [ -W^-      -G_J^* PiJ2    row_r[Z_r^*]      (N_J G_J)^*  ]
%             [ *          PhiJ22        row_r[Jwr^*]      (N_J DJw)^*  ]  <= 0,
%             [ *          *            -I_{p+1}(x) W^+     0           ]
%             [ *          *             *                -I_nuJ        ]
%
%  PhiJ22 = -PiJ3 - He(DJw^* PiJ2).  The port weight
%  Pi = [Pi1 Pi2; Pi2^* Pi3] prices (z;w); it is CONVEXIFIABLE (Pi1 <= 0,
%  Definition def:disssyn:convexifiable) with full-row-rank factor -Pi1 = N^*N,
%  N in C^{nu x pz}.  The four dwell-time theorems assembled here are:
%    'arbitrary' fixed jump sequence / CT LTI, constant W  (th:disssyn:seq);
%    'periodic'  Delta_k = Tp, flow on [0,Tp], jump Phi_j(W(Tp),W(0))
%                                                          (th:disssyn:periodic);
%    'minimum'   Delta_k >= Tmin, flow on [0,Tmin] + frozen tail
%                Phi_f^0(Tmin) (Wdot=0) + jump Phi_j(W(Tmin),W(0))
%                                                          (th:disssyn:MDT);
%    'range'     Delta_k in [Tmin,Tmax], flow on [0,Tmax] + jump Phi_j(theta)
%                for theta in [Tmin,Tmax]                  (th:disssyn:RDT).
%  The gains are recovered by eq:disssyn:gains, K = Y W^{-1}, K_J = Y_J (W^-)^{-1}.
%
%  ---------------------------------------------------------------------------
%  MODEL (rich naming; any omitted field defaults away).
%  ---------------------------------------------------------------------------
%  SYS fields:
%    .A0   n x n         flow drift A0
%    .B0   n x mu        flow control input  B0        (state feedback u = K x)
%    .Bw   n x m         flow disturbance input Bw
%    .Ac   n x n x q     flow state-multiplicative (Brownian) channels A_l
%    .Bc   n x mu x q    control selectors B_l  (paired with .Ac; default 0)
%    .Bwc  n x m x q     disturbance-multiplicative channels B_{w,l}
%           .Dwc is an alias. Nonempty aliases must agree. Missing
%           state, control and disturbance noise channels are zero.
%    .C    pz x n        flow performance output C
%    .Du   pz x mu       control feedthrough  Du       (default 0)
%    .Dw   pz x m        disturbance feedthrough Dw    (default 0)
%    .J    n x n [x P]   scheduled-jump maps J_r (P = p+1 channels; default I
%                        when a jump condition is required)
%    .BJ   n x mu [x P]  jump control selectors B_{J,r} (default 0)
%    .Jw   n x m  [x P]  jump-disturbance channels J_{w,r} (default 0)
%    .CJ   pzj x n       jump performance output C_J   (default none)
%    .DJu  pzj x mu      jump control feedthrough      (default 0)
%    .DJw  pzj x m       jump disturbance feedthrough  (default 0)
%  A single mode may be passed directly, in mvst_system or as an
%  mvst.System. The fields above may be specified on the mode or
%  its wrapper. Nonempty values at both levels must agree. This
%  routine does not solve multiple-mode problems.
%
%  SUPPLY:
%    .type 'l2gain' | 'passivity' | 'qsr'
%          ('qsr' = general quadratic supply [z;w]'*[Q S;S' R]*[z;w]: fields
%                         .Q (pz x pz), .S (pz x m), .R (m x m), optional jump
%                         weights .Qk .Sk .Rk; port weight Pi1 = Q, Pi2 = S,
%                         Pi3 = R; synthesis needs Q <= 0 (convexifiable,
%                         -Q = N'N) and mode 'feas'; validated by MVST_QSR_SUPPLY;
%           'l2gain'    = port weight Pi = blkdiag(-I_pz, gamma^2 I_m),
%                         Pi2 = 0, Pi3 = gamma^2 I, N = I_pz, nu = pz
%                         (eq:disssyn:M, Prop prop:disssyn:supplyid(a));
%           'passivity' = Pi = [-rho I, I; I, -nu I] (requires pz = m),
%                         Pi2 = I_m, Pi3 = -nu I, N = sqrt(rho) I (OSP), with
%                         .nu (ISP index) and .rho (OSP index), default 0
%                         (Prop prop:disssyn:supplyid(b)).)
%    .gamma  L2-gain level (used in 'feas' mode; free variable in 'gamma' mode).
%    .nu,.rho  passivity indices (default 0).
%
%  DWELL:
%    .type 'arbitrary' | 'periodic' | 'minimum' | 'range'
%    .Tbar scalar (periodic, minimum) ; .Tmin,.Tmax (range)
%    .deg  timer polynomial degree of W (default 2; forced 0 for 'arbitrary')
%    .alpha  optional flow shift +2 alpha W (default 0)
%
%  MODE: 'gamma' (default; bisection on gamma for the L2-gain supply) |
%        'feas'  (feasibility at the fixed supply.gamma).
%
%  OPTS (5th arg, all optional; see FILL_OPTS for the documented defaults):
%    .feastol  slack threshold for feasibility (default 1e-6, coherent with the
%              achieved SeDuMi residual so a sub-residual slack is not trusted).
%    .restol   relative LMI residual tolerance for the post-solve gate (1e-6).
%    .gaptol   allowed gap of the exact re-analysis over the trial level
%              (default 5e-2: achieved <= gamma*(1+gaptol)).
%    .epsW,.Rcap  certificate floor / cap (defaults 1e-6 / 1e4).
%    .stabtol  relative tolerance on the closed-loop lifted abscissa (1e-7).
%    .ngrid    timer-grid points for the numeric checks (at least 2, default 11).
%    .validate master switch for the post-solve validation gate (default true).
%
%  With validation enabled, also check strict jump dissipation in the
%  original state coordinates after recovering the gain.
%  Check the certificate and the synthesis
%  inequalities numerically. Timer checks use a finite grid. In the
%  arbitrary case without jumps check the lifted spectral abscissa. For deterministic
%  continuous-time L2 synthesis without jumps or noise, the independent
%  gain estimate may exceed the trial level by up to gaptol in relative
%  terms. Numerical acceptance alone does not establish an exact bound.
%
%  RETURNS
%    .feas       true if the solver, slack and enabled checks pass.
%    .gamma      accepted trial level, also returned as .gammastar.
%    .slack      computed margin.
%    On failure .gamma and .gammastar are NaN, .K, .KJ, .S and .W are
%    empty, and .info.gate describes the failure at the last trial.
%    In gamma mode bisection requires an accepted upper trial.
%    .K          @(tau) -> flow state-feedback gain K(tau) = Y(tau) W(tau)^{-1}.
%    .KJ         jump gain K_J (empty when no scheduled jump); a function handle
%                @(theta) in the 'range' regime (dwell-dependent).
%    .S          @(tau) -> storage matrix S(tau) = W(tau)^{-1} = -P(tau) (>= 0).
%    .W          @(tau) -> the synthesis certificate W(tau) (>0).
%                For minimum dwell-time, W, S and K remain constant
%                for tau >= dwell.Tbar.
%    .info       raw solved variables and solver info.
%
%  VALIDATION (mvst_dissyn_sos_selftest, run by mvst_dissyn_sos('selftest')):
%    the synthesized closed loop is re-analysed by the exact backend
%    MVST_L2GAIN_CT and by the analysis routine MVST_DISS_SOS; the achieved
%    dissipativity level agrees with the returned estimate to the specified tolerance.
%
%  See also MVST_DISS_SOS, MVST_GAME_SOS, MVST_DOF_SOS, MVST_STABZ_SOS.

arguments
    sys
    supply struct = struct('type','l2gain')
    dwell  struct = struct('type','arbitrary')
    mode   char   = 'gamma'
    opts   struct = struct()
end

if ischar(sys) && strcmp(sys,'selftest')
    res = mvst_dissyn_sos_selftest(); return;
end

opts = fill_opts(opts);
if opts.validate && any(strcmp(dwell.type,{'minimum','periodic','range'}))
    validateattributes(opts.ngrid,{'numeric'},{'real','finite','scalar','integer','>=',2});
end

sys = single_mode(sys);
if ~isfield(sys,'B0') || isempty(sys.B0)
    error('mvst:dissyn:noB0', ...
        'SYS must carry a flow control input .B0 (state-feedback synthesis).');
end

n  = size(sys.A0,1);
mu = size(sys.B0,2);
m  = infer_m(sys, n);
sys = fill_defaults(sys, n, mu, m);
supply = check_supply(supply, sys, n, m);

switch mode
    case 'gamma'
        res = bisect_gamma(sys, supply, dwell, n, mu, m, opts);
    case 'feas'
        g = getf(supply,'gamma',1);
        res = solve_once(sys, supply, dwell, n, mu, m, g, opts);
        res = finish_gains(res, sys, mu, n, dwell);
    otherwise
        error('mvst:dissyn:mode','unknown mode "%s"', mode);
end
end

% =========================================================================
function res = bisect_gamma(sys, supply, dwell, n, mu, m, opts)
%BISECT_GAMMA  Keep the last accepted level and its validated variables.
if ~strcmp(supply.type,'l2gain')
    error('mvst:dissyn:gammamode','gamma mode requires the l2gain supply.');
end
lo = norm(sys.Dw) + 1e-4;
hi = max(2*lo, 1);
for grow = 0:30
    res = solve_once(sys, supply, dwell, n, mu, m, hi, opts);
    if res.feas, break; end
    hi = 2*hi;
end
if ~res.feas
    res.info.gate.reason = ['No upper trial passed. Last trial: ' res.info.gate.reason];
    return
end
for it = 1:26
    mid = 0.5*(lo + hi);
    r = solve_once(sys, supply, dwell, n, mu, m, mid, opts);
    if r.feas
        hi = mid;
        res = r;
    else
        lo = mid;
    end
end
res = finish_gains(res, sys, mu, n, dwell);
end

function res = solve_once(sys, supply, dwell, n, mu, m, gam, opts)
%SOLVE_ONCE  Maximize the slack and check the returned variables.
tol    = opts.feastol;  % slack threshold, coherent with the residual tolerance
Rcap   = opts.Rcap;     % certificate cap 0 < epsW I <= W <= Rcap I
epsW   = opts.epsW;
validateattributes(Rcap,{'numeric'},{'real','finite','scalar','positive'});
alpha  = getf(dwell,'alpha',0);
[Pf, Pj] = port_weights(supply, sys, gam, m);   % flow/jump port-weight data

isTimer = any(strcmp(dwell.type,{'periodic','minimum','range'}));
deg = getf(dwell,'deg', 2*isTimer);
switch dwell.type
    case {'periodic','minimum'}; T = dwell.Tbar;
    case 'range';                T = dwell.Tmax;
    otherwise;                   T = 1;
end

needJump = jump_present(sys, dwell);

pvar th; sl = dpvar('sl');
prog = sosprogram(th); prog = sosdecvar(prog, sl);
mons = monomials(th, 0:deg);
[prog, W] = sospolymatrixvar(prog, mons, [n n], 'symmetric');
[prog, Y] = sospolymatrixvar(prog, mons, [mu n]);
YJ = zeros(mu,n);
if needJump; [prog, YJ] = sospolymatrixvar(prog, mons, [mu n]); end
gt = th*(1-th);
slk = sl;

% -------------------------------------------------------------- flow condition
Wdot = diff(W, th)/T;
Phi  = flow_block(sys, W, Wdot, Y, Pf, alpha, n, mu, m);
switch dwell.type
    case 'arbitrary'
        prog = matle(prog, Phi, slk);
    case {'periodic','minimum','range'}
        nP = size(Phi,1);
        [prog, S1] = sospolymatrixvar(prog, monomials(th,0:2*deg), [nP nP], 'symmetric');
        prog = matsos(prog, -Phi - slk*eye(nP) - gt*S1);
        prog = matsos(prog, S1);
    otherwise
        error('mvst:dissyn:dwell','unknown dwell type "%s"', dwell.type);
end
if strcmp(dwell.type,'minimum')                % frozen tail Phi_f^0(Tmin)
    Phi0 = flow_block(sys, subs(W,th,1), zeros(n), subs(Y,th,1), Pf, alpha, n, mu, m);
    prog = matle(prog, Phi0, slk);
end

% -------------------------------------------------------------- scheduled jump
if needJump
    switch dwell.type
        case 'arbitrary'
            Dj = jump_block(sys, W, W, YJ, Pj, n, mu);
            prog = matle(prog, Dj, slk);
        case {'periodic','minimum'}
            Dj = jump_block(sys, subs(W,th,1), subs(W,th,0), subs(YJ,th,1), Pj, n, mu);
            prog = matle(prog, Dj, slk);
        case 'range'
            Dj = jump_block(sys, W, subs(W,th,0), YJ, Pj, n, mu);
            gm = (th - dwell.Tmin/T)*(dwell.Tmax/T - th);
            nj = size(Dj,1);
            [prog, Sj] = sospolymatrixvar(prog, monomials(th,0:2*deg), [nj nj], 'symmetric');
            prog = matsos(prog, -Dj - slk*eye(nj) - gm*Sj);
            prog = matsos(prog, Sj);
    end
end

% ---------------------------- certificate scaling 0 < epsW I <= W <= Rcap I
if isTimer
    [prog, Xlo] = sospolymatrixvar(prog, monomials(th,0:2*deg), [n n], 'symmetric');
    prog = matsos(prog, W - epsW*eye(n) - gt*Xlo);   prog = matsos(prog, Xlo);
    [prog, Xhi] = sospolymatrixvar(prog, monomials(th,0:2*deg), [n n], 'symmetric');
    % Divide the upper bound by Rcap and scale its free SOS multiplier
    % accordingly. This keeps the identity coefficient of order one.
    prog = matsos(prog, eye(n) - W/Rcap - gt*Xhi);   prog = matsos(prog, Xhi);
else
    prog = matsos(prog, W - epsW*eye(n));
    prog = matsos(prog, Rcap*eye(n) - W);
end

prog = sossetobj(prog, -sl);
o = mvst_sosopts(mvst_opts(opts, true, 'sos'));
[prog, info] = mvst_sossolve(prog, o);

% A failed backend can leave solinfo empty. Check before extraction.
res = struct('type',dwell.type,'slack',NaN,'feas',false,'gamma',NaN, ...
    'gammastar',NaN,'K',[],'KJ',[],'S',[],'W',[]);
res.info = struct('W',[],'Y',[],'YJ',[],'T',T,'deg',deg,'alpha',alpha, ...
    'needJump',needJump,'solverinfo',info);
res.info.gate = struct('ok',false,'gate','solver','gam',gam, ...
    'reason','The solver did not return a usable solution.');
if ~isstruct(info) || ~isscalar(info), return; end
for name = {'pinf','dinf','numerr'}
    v = getf(info,name{1},[]);
    if ~(isnumeric(v) || islogical(v)) || ~isreal(v) || ~isscalar(v) || ~isfinite(v)
        return
    end
end
if info.pinf~=0 || info.dinf~=0 || ~ismember(info.numerr,[0 1]), return; end
if ~isfield(prog,'solinfo') || ~isfield(prog.solinfo,'RRx'), return; end
x = prog.solinfo.RRx;
if ~isnumeric(x) || ~isreal(x) || ~isvector(x) || isempty(x) || ...
        numel(x)<numel(prog.decvartable) || ~all(isfinite(x(:)))
    return
end
res.slack = double(sosgetsol(prog, sl));
if ~isfinite(res.slack) || res.slack<=tol
    res.info.gate.gate = 'slack';
    res.info.gate.reason = 'No finite slack above the requested tolerance.';
    return
end
res.info.W = sosgetsol(prog, W);
res.info.Y = sosgetsol(prog, Y);
res.info.YJ = zeros(mu,n);
if needJump, res.info.YJ = sosgetsol(prog, YJ); end
if opts.validate
    [ok, res.info.gate] = validate_solution(res, sys, supply, dwell, n, mu, m, gam, opts);
    if ~ok
        res.info.W = []; res.info.Y = []; res.info.YJ = [];
        return
    end
else
    res.info.gate = struct('ok',true,'gate','','gam',gam,'reason','not-run');
end
res.feas = true;
res.gamma = gam;
res.gammastar = gam;
end

function opts = fill_opts(opts)
%FILL_OPTS  Documented defaults for the solver / validation tolerances.
%   .feastol  slack threshold deciding feasibility (default 1e-6).  Coherent
%             with the achieved SeDuMi accuracy: a claimed slack below the
%             solver residual is noise, so the threshold is not set tighter.
%   .restol   LMI residual tolerance for the numeric gate (default 1e-6),
%             applied RELATIVE to the block norm at each grid point.
%   .gaptol   allowed gap of the exact re-analysis over the trial level
%             (default 5e-2): achieved <= gamma*(1+gaptol).
%   .epsW     certificate floor 0 < epsW I <= W (default 1e-6); the PD gate
%             requires min eig(W) >= epsW/2 on the timer grid.
%   .Rcap     certificate cap W <= Rcap I (default 1e4).
%   .stabtol  relative tolerance on the closed-loop lifted spectral abscissa
%             (default 1e-7): abscissa must be < stabtol*max(1,||M||).
%   .ngrid    number of timer-grid points for the numeric checks (at least 2, default 11).
%   .validate master switch for the post-solve gate (default true).
d = struct('feastol',1e-6,'restol',1e-6,'gaptol',5e-2,'epsW',1e-6, ...
           'Rcap',1e4,'stabtol',1e-7,'ngrid',11,'validate',true);
fn = fieldnames(d);
for k = 1:numel(fn)
    if ~isfield(opts,fn{k}) || isempty(opts.(fn{k}))
        opts.(fn{k}) = d.(fn{k});
    end
end
end

% =========================================================================
function [ok, gi] = validate_solution(res, sys, supply, dwell, n, mu, m, gam, opts)
%VALIDATE_SOLUTION  Numeric certification of a returned synthesis solution.
%   Recomputes, at the RETURNED (W,Y,Y_J), the four gates of the fix:
%     (a) certificate positivity   min eig(W(tau)) >= epsW/2 on the grid;
%     (b) LMI residual             max eig(block(tau)) <= restol*||block||
%                                  for the flow block (grid), the frozen tail
%                                  (minimum dwell) and the jump block(s);
%     (c) closed-loop stability    for the CT LTI / SDE 'arbitrary' case the
%                                  lifted operator He(Acl X)+sum Ccl_l X Ccl_l'
%                                  (mvst_liftsym) must be Hurwitz.  For the
%                                  timer programs the tests are numerical
%                                  checks on a grid.
%     (d) exact re-analysis        for l2gain + pure-CT 'arbitrary' the closed
%                                  loop is re-analysed by mvst_l2gain_ct and
%                                  the achieved gain must be <= gam*(1+gaptol).
%   Returns ok=false and a populated GI (which gate, the offending value) on
%   the FIRST failing gate.
gi = struct('ok',true,'reason','pass','gate','', ...
            'mineigW',Inf,'maxeigLMI',-Inf,'abscissa',NaN,'achieved',NaN, ...
            'condW',NaN,'gam',gam);
ok = true;
pvar th;   % symbolic timer used by evalmat/diff on the returned polynomials
Wv = res.info.W; Yv = res.info.Y; YJv = res.info.YJ; T = res.info.T;
alpha = res.info.alpha; needJump = res.info.needJump;
epsW = opts.epsW; restol = opts.restol;
[Pf, Pj] = port_weights(supply, sys, gam, m);

isTimer = any(strcmp(dwell.type,{'periodic','minimum','range'}));
if isTimer; thgrid = linspace(0,1,opts.ngrid); else; thgrid = 0; end
if isnumeric(Wv); Wdotpoly = []; else; Wdotpoly = diff(Wv, th); end

% ---- (a) certificate positivity + (b) flow-block residual on the grid ----
for thk = thgrid
    Wk = symm(evalmat(Wv, th, thk, n, n));
    ew = min(eig(Wk));
    gi.mineigW = min(gi.mineigW, ew);
    gi.condW   = max(gi.condW, cond(Wk));
    if ew < epsW/2
        [ok,gi] = fail(gi,'certificate-PD', ...
            sprintf('min eig W(tau=%.3g)=%.3e < epsW/2=%.1e', thk*T, ew, epsW/2));
        return;
    end
    if isempty(Wdotpoly); Wdotk = zeros(n);
    else; Wdotk = evalmat(Wdotpoly, th, thk, n, n)/T; end
    Yk  = evalmat(Yv, th, thk, mu, n);
    Phi = symm(flow_block(sys, Wk, Wdotk, Yk, Pf, alpha, n, mu, m));
    [ok,gi] = check_le(Phi, restol, 'flow-LMI', thk*T, gi);
    if ~ok; return; end
end

% ---- (b) frozen-tail block for the minimum-dwell regime -----------------
if strcmp(dwell.type,'minimum')
    W1 = symm(evalmat(Wv, th, 1, n, n));
    Y1 = evalmat(Yv, th, 1, mu, n);
    Phi0 = symm(flow_block(sys, W1, zeros(n), Y1, Pf, alpha, n, mu, m));
    [ok,gi] = check_le(Phi0, restol, 'frozen-tail-LMI', T, gi);
    if ~ok; return; end
end

% ---- (b) jump-block residual --------------------------------------------
if needJump
    switch dwell.type
        case 'arbitrary'
            Wm = symm(evalmat(Wv,th,0,n,n)); YJk = evalmat(YJv,th,0,mu,n);
            [ok,gi] = check_jump(sys,Wm,Wm,YJk,Pj,n,mu,epsW,restol,0,gi); if ~ok; return; end
        case {'periodic','minimum'}
            Wm = symm(evalmat(Wv,th,1,n,n)); Wp = symm(evalmat(Wv,th,0,n,n));
            YJk = evalmat(YJv,th,1,mu,n);
            [ok,gi] = check_jump(sys,Wm,Wp,YJk,Pj,n,mu,epsW,restol,T,gi); if ~ok; return; end
        case 'range'
            Wp = symm(evalmat(Wv,th,0,n,n));
            for tj = linspace(dwell.Tmin/T, dwell.Tmax/T, opts.ngrid)
                Wm = symm(evalmat(Wv,th,tj,n,n)); YJk = evalmat(YJv,th,tj,mu,n);
                [ok,gi] = check_jump(sys,Wm,Wp,YJk,Pj,n,mu,epsW,restol,tj*T,gi);
                if ~ok; return; end
            end
    end
end

% ---- (c) closed-loop mean-square stability (CT LTI / SDE 'arbitrary') ---
if strcmp(dwell.type,'arbitrary') && ~needJump
    K0  = evalmat(Yv,th,0,mu,n) / symm(evalmat(Wv,th,0,n,n));
    Acl = sys.A0 + sys.B0*K0;
    q   = size(sys.Ac,3);
    Cc  = cell(1,q);
    for l = 1:q; Cc{l} = sys.Ac(:,:,l) + sys.Bc(:,:,l)*K0; end
    M   = mvst_liftsym(Acl, Cc);
    absc = max(real(eig(M)));
    gi.abscissa = absc;
    if absc > opts.stabtol*max(1,norm(M,'fro'))
        [ok,gi] = fail(gi,'closed-loop-stability', ...
            sprintf('lifted spectral abscissa %.4g >= 0 (unstable closed loop)', absc));
        return;
    end
end

% ---- (d) exact re-analysis for the l2gain pure-CT 'arbitrary' case ------
q = size(sys.Ac,3);
if strcmp(supply.type,'l2gain') && strcmp(dwell.type,'arbitrary') ...
        && ~needJump && q == 0
    K0  = evalmat(Yv,th,0,mu,n) / symm(evalmat(Wv,th,0,n,n));
    Acl = sys.A0 + sys.B0*K0;   Ccl = sys.C + sys.Du*K0;
    try
        achieved = mvst_l2gain_ct(Acl, sys.Bw, Ccl, sys.Dw);
    catch ME   % non-Hurwitz closed loop etc. -> gate failure
        [ok,gi] = fail(gi,'exact-reanalysis', ...
            sprintf('mvst_l2gain_ct rejected the closed loop (%s)', ME.message));
        return;
    end
    gi.achieved = achieved;
    if achieved > gam*(1+opts.gaptol)
        [ok,gi] = fail(gi,'exact-reanalysis', ...
            sprintf('achieved gain %.4g > gamma*(1+gaptol)=%.4g', ...
                    achieved, gam*(1+opts.gaptol)));
        return;
    end
end
end

% -------------------------------------------------------------------------
function [ok,gi] = check_jump(sys,Wm,Wp,YJ,Pj,n,mu,epsW,tol,tau,gi)
% The range of jump times need not use the same grid as the flow.
if any(~isfinite([Wm(:);Wp(:)]))
    [ok,gi] = fail(gi,'certificate-PD','Nonfinite jump storage.');
    return;
end
ew = min([eig(Wm);eig(Wp)]);
gi.mineigW = min(gi.mineigW,ew);
if ew <= 0 || ew < epsW/2
    [ok,gi] = fail(gi,'certificate-PD', ...
        sprintf('Inverse storage failed the jump test at timer %.6g.',tau));
    return;
end
gi.condW = max([gi.condW,cond(Wm),cond(Wp)]);
D = symm(jump_block(sys,Wm,Wp,YJ,Pj,n,mu));
[ok,gi] = check_le(D,tol,'jump-LMI',tau,gi);
if ~ok, return; end
% A small violation in inverse storage coordinates can mask a large
% violation after recovering the gain. Test the original strict inequality.
md = size(sys.Jw,2);
K = YJ/Wm;
G = [sys.CJ+sys.DJu*K, sys.DJw];
L = [zeros(md,n),eye(md)];
M = -G.'*Pj.Pi1*G - L.'*Pj.Pi3*L;
B = G.'*Pj.Pi2*L;
M = M-B-B.';
M(1:n,1:n) = M(1:n,1:n) - (Wm\eye(n));
for k = 1:size(sys.J,3)
    R = [sys.J(:,:,k)+sys.BJ(:,:,k)*K, sys.Jw(:,:,k)];
    M = M + R.'*(Wp\R);
end
if all(isfinite(M(:)))
    [~,flag] = chol(-symm(M));
else
    flag = 1;
end
if flag
    [ok,gi] = fail(gi,'jump-dissipation', ...
        sprintf('Strict jump dissipation failed at timer %.6g.',tau));
end
end

function [ok,gi] = check_le(B, restol, gatename, tau, gi)
%CHECK_LE  Certify B <= 0 numerically: max eig(B) <= restol*max(1,||B||).
lam = max(eig(B));
gi.maxeigLMI = max(gi.maxeigLMI, lam);
tolb = restol*max(1, norm(B,'fro'));
if lam > tolb
    [ok,gi] = fail(gi, gatename, ...
        sprintf('max eig block(tau=%.3g)=%.3e > tol=%.1e', tau, lam, tolb));
else
    ok = true;
end
end

function [ok,gi] = fail(gi, gatename, reason)
ok = false; gi.ok = false; gi.gate = gatename; gi.reason = reason;
end

function S = symm(A)
S = (A + A')/2;
end

% =========================================================================
function C = flow_block(sys, W, Wdot, Y, Pf, alpha, n, mu, m)
%FLOW_BLOCK  Flow synthesis block Phi_f (require <= 0), eq:disssyn:Phif.
q  = size(sys.Ac,3);
AW = sys.A0*W + sys.B0*Y;                     % A0 W + B0 Y
Phi11 = -Wdot + (AW + AW.') + 2*alpha*W;
G0  = sys.C*W + sys.Du*Y;                     % pz x n
Phi12 = sys.Bw - G0.'*Pf.Pi2;                 % n x m
Phi22 = -Pf.Pi3 - (sys.Dw.'*Pf.Pi2 + Pf.Pi2.'*sys.Dw);
core = [ Phi11,      Phi12 ; ...
         Phi12.',    Phi22 ];
% ---- Brownian / disturbance-multiplicative Schur channels -> -I_q (x) W ----
Vrow = []; Bwrow = []; Wpiv = [];
for l = 1:q
    V = sys.Ac(:,:,l)*W + sys.Bc(:,:,l)*Y;    % V_l
    Vrow  = [Vrow,  V.'];                      %#ok<AGROW>
    Bwrow = [Bwrow, sys.Bwc(:,:,l).'];         %#ok<AGROW>
    Wpiv  = blkdiagcat(Wpiv, -W);
end
if q == 0; Vrow = zeros(n,0); Bwrow = zeros(m,0); end
% ---- output channel -> -I_nu  (only when nu > 0) ----
if Pf.nu > 0
    Orow = [ (Pf.N*G0).' ; (Pf.N*sys.Dw).' ];   % (n+m) x nu
else
    Orow = zeros(n+m, 0);
end
NoiseTop = [Vrow ; Bwrow];                       % (n+m) x qn
C = [ core,          NoiseTop,               Orow ; ...
      NoiseTop.',    Wpiv,                   zeros(q*n, Pf.nu) ; ...
      Orow.',        zeros(Pf.nu, q*n),     -eye(Pf.nu) ];
C = (C + C.')/2;
end

% -------------------------------------------------------------------------
function D = jump_block(sys, Wm, Wp, YJ, Pj, n, mu) %#ok<INUSD>
%JUMP_BLOCK  Jump synthesis block Phi_j(W^-,W^+) (require <= 0), eq:disssyn:Phij.
%  Wm = W^- (pre-jump), Wp = W^+ (post-jump).  Channels r = 0..p from .J.  The
%  JUMP disturbance dimension md (columns of .Jw) is separate from the flow
%  disturbance m; when md = 0 (a pure state reset, no discrete disturbance) the
%  w-row/column is absent, exactly as the analysis block reduces (jump_dM).
P  = size(sys.J,3);
md = size(sys.Jw,2);
GJ = sys.CJ*Wm + sys.DJu*YJ;                  % pzj x n  (empty pzj -> 0 rows)
PhiJ12 = -GJ.'*Pj.Pi2;                         % n x md
PhiJ22 = -Pj.Pi3 - (sys.DJw.'*Pj.Pi2 + Pj.Pi2.'*sys.DJw);   % md x md
core = [ -Wm,         PhiJ12 ; ...
         PhiJ12.',    PhiJ22 ];
Zrow = []; Jwrow = []; Wpiv = [];
for r = 1:P
    Z = sys.J(:,:,r)*Wm + sys.BJ(:,:,r)*YJ;   % Z_r
    Zrow  = [Zrow,  Z.'];                      %#ok<AGROW>
    Jwrow = [Jwrow, sys.Jw(:,:,r).'];          %#ok<AGROW>
    Wpiv  = blkdiagcat(Wpiv, -Wp);
end
if P == 0; Zrow = zeros(n,0); Jwrow = zeros(md,0); end
if Pj.nu > 0
    Orow = [ (Pj.N*GJ).' ; (Pj.N*sys.DJw).' ];   % (n+md) x nuJ
else
    Orow = zeros(n+md, 0);
end
JumpTop = [Zrow ; Jwrow];                        % (n+md) x Pn
D = [ core,         JumpTop,               Orow ; ...
      JumpTop.',    Wpiv,                  zeros(P*n, Pj.nu) ; ...
      Orow.',       zeros(Pj.nu, P*n),    -eye(Pj.nu) ];
D = (D + D.')/2;
end

% =========================================================================
function [Pf, Pj] = port_weights(supply, sys, gam, m)
%PORT_WEIGHTS  Flow and jump port-weight data (Pi2, Pi3, factor N, rank nu),
%  eq:disssyn:port / Def def:disssyn:convexifiable / Prop prop:disssyn:supplyid.
pz  = size(sys.C,1);
Pf  = one_port(supply, gam, m, pz);
% jump supply on md (jump-disturbance dim) and pzj (jump-output dim); active iff
% a jump output or a jump disturbance is priced, else a pure Lyapunov reset.
pzj = size(sys.CJ,1);
md  = size(sys.Jw,2);
if pzj == 0 && md == 0
    Pj = struct('Pi1',zeros(0,0),'Pi2', zeros(0,0), 'Pi3', zeros(0,0), 'N', zeros(0,0), 'nu', 0);
else
    Pj = one_port(supply, gam, md, pzj, 'jump');
end
end

function Pp = one_port(supply, gam, m, pz, qwhere)
if nargin < 5; qwhere = 'flow'; end
%ONE_PORT  Port-weight blocks for one condition (flow or jump) with pz outputs.
nu_isp = getf(supply,'nu',0);  rho = getf(supply,'rho',0);
switch supply.type
    case 'l2gain'
        Pp.Pi1 = -eye(pz);
        Pp.Pi2 = zeros(pz, m);
        Pp.Pi3 = gam^2*eye(m);
        Pp.N   = eye(pz);        Pp.nu = pz;      % -Pi1 = I_pz = N^*N
    case 'passivity'
        if pz ~= m
            error('mvst:dissyn:passdim', ...
                'passivity requires pz = m (got pz=%d, m=%d).', pz, m);
        end
        Pp.Pi1 = -rho*eye(m);
        Pp.Pi2 = eye(m);
        Pp.Pi3 = -nu_isp*eye(m);
        if rho > 0                                % OSP: -Pi1 = rho I = N^*N
            Pp.N = sqrt(rho)*eye(pz); Pp.nu = pz;
        else
            Pp.N = zeros(0,pz);       Pp.nu = 0;
        end
    case 'qsr'
        % Pi1 = Q (must be <= 0: convexifiable), Pi2 = S, Pi3 = R.
        [Qs,Ss,Rs] = mvst_qsr_supply(supply, pz, m, qwhere);
        Qs = (Qs+Qs')/2;
        [V,D] = eig(Qs); dd = diag(D);
        tolq = 1e-10*max(1,norm(Qs,'fro'));
        if any(dd > tolq)
            error('mvst:dissyn:qsrconvex', ...
                ['qsr synthesis needs Q <= 0 (convexifiable supply, -Q = N''N); ' ...
                 'got lambda_max(Q) = %g.'], max(dd));
        end
        act = dd < -tolq;
        Pp.Pi1 = Qs;  Pp.Pi2 = Ss;  Pp.Pi3 = Rs;
        Pp.N   = diag(sqrt(-dd(act)))*V(:,act)';  Pp.nu = nnz(act);
    otherwise
        error('mvst:dissyn:supply','unknown supply "%s"', supply.type);
end
end

% =========================================================================
function res = finish_gains(res, sys, mu, n, dwell)
%FINISH_GAINS  Attach the recovered gains K = Y W^{-1}, K_J = Y_J (W^-)^{-1}.
if ~res.feas
    res.K = []; res.KJ = []; res.S = []; res.W = []; return;
end
Wv = res.info.W; Yv = res.info.Y; YJv = res.info.YJ; T = res.info.T;
pvar th;
if strcmp(dwell.type,'minimum')
    normalizedTime = @(tau) min(tau/T,1);
else
    normalizedTime = @(tau) tau/T;
end
W = @(tau) evalmat(Wv, th, normalizedTime(tau), n, n);
res.W = W;
res.S = @(tau) inv(W(tau));
res.K = @(tau) evalmat(Yv, th, normalizedTime(tau), mu, n) / W(tau);
res.KJ = [];
if res.info.needJump
    switch dwell.type
        case 'arbitrary'
            res.KJ = evalmat(YJv,th,0,mu,n) / evalmat(Wv,th,0,n,n);
        case {'periodic','minimum'}
            res.KJ = evalmat(YJv,th,1,mu,n) / evalmat(Wv,th,1,n,n);
        case 'range'
            % dwell-dependent jump gain K_J(Delta) = Y_J(Delta) W(Delta)^{-1}
            res.KJ = @(theta) evalmat(YJv,th,theta/T,mu,n) / evalmat(Wv,th,theta/T,n,n);
    end
end
end

% =========================================================================
function prog = matle(prog, EXPR, slk)
% EXPR <= -slk I  as a matrix SOS (constant multiplier: plain LMI).
nn = size(EXPR,1);
prog = sosmatrixineq(prog, -EXPR - slk*eye(nn));
end
function prog = matsos(prog, EXPR); prog = sosmatrixineq(prog, EXPR); end

function Mout = evalmat(P, th, theta, r, c)
if isnumeric(P); Mout = P; else; Mout = double(subs(P, th, theta)); end
Mout = reshape(Mout, r, c);
end

function B = blkdiagcat(B, X)
% Append X on the block diagonal of B (both square; sizes may differ).
if isempty(B); B = X; return; end
[a,~] = size(B); [c,~] = size(X);
B = [ B, zeros(a,c) ; zeros(c,a), X ];
end

% =========================================================================
function tf = jump_present(sys, dwell)
%JUMP_PRESENT  Whether a scheduled-jump condition must be enforced.
tf = any(strcmp(dwell.type,{'periodic','minimum','range'})) || ...
     (~isempty(sys.J) && ~isequal_id(sys.J)) || ...
     size(sys.CJ,1) > 0 || any(sys.Jw(:) ~= 0);
if strcmp(dwell.type,'arbitrary') && isequal_id(sys.J) ...
        && size(sys.CJ,1)==0 && ~any(sys.Jw(:) ~= 0)
    tf = false;                                   % pure CT: no jump condition
end
end

function tf = isequal_id(J)
% true iff J is a single identity channel
tf = (size(J,3) == 1) && isequal(J(:,:,1), eye(size(J,1)));
end

function sys = single_mode(sys)
% Convert locally so that mode-specific synthesis data reach the solver.
if isobject(sys), sys = obj2struct(sys); end
if ~isstruct(sys) || ~isscalar(sys)
    error('mvst:dissyn:singleMode','Expected a single mode or system.');
end
if isfield(sys,'modes')
    if ~iscell(sys.modes) || numel(sys.modes)~=1
        error('mvst:dissyn:singleMode','Synthesis requires exactly one mode.');
    end
    md = sys.modes{1};
    if ~isstruct(md) || ~isscalar(md) || isfield(md,'modes')
        error('mvst:dissyn:singleMode','Expected one mode struct.');
    end
else
    md = struct();
end
% Collect both naming conventions before applying defaults.
for field = {'A0','B0','Ac','Bc','Bw','C','Du','Dw','J','BJ','Jw','CJ','DJu','DJw'}
    key = field{1};
    a = getf(sys,key,[]);
    b = getf(md,key,[]);
    if ismember(key,{'A0','B0'})
        a = same_field(a,getf(sys,key(1),[]),key);
        b = same_field(b,getf(md,key(1),[]),key);
    elseif ismember(key,{'Ac','Bc'})
        a = channel_array(a);
        b = channel_array(b);
    end
    value = same_field(a,b,key);
    if ~isempty(value), sys.(key) = value; end
end
sys.Bwc = merge_noise(disturbance_noise(sys),disturbance_noise(md));
if ~isfield(sys,'A0') || isempty(sys.A0)
    error('mvst:dissyn:singleMode','Missing flow drift A or A0.');
end
if ~ismatrix(sys.A0) || ~ismatrix(getf(sys,'B0',[]))
    error('mvst:dissyn:singleMode','Synthesis requires a single drift and control matrix.');
end
end

function x = same_field(x,y,name)
if isempty(x)
    x = y;
elseif ~isempty(y) && ~isequal(x,y)
    error('mvst:dissyn:modeConflict','Conflicting values of %s.',name);
end
end

function x = channel_array(x)
if iscell(x)
    for k = 1:numel(x)
        if isempty(x{k}) || ~ismatrix(x{k})
            error('mvst:dissyn:noiseSize','Each cell must contain a nonempty channel matrix.');
        end
    end
    x = cat(3,x{:});
end
end

function x = disturbance_noise(sys)
x = merge_noise(channel_array(getf(sys,'Bwc',[])),channel_array(getf(sys,'Dwc',[])));
end

function x = merge_noise(x,y)
if isempty(x)
    x = y;
elseif ~isempty(y) && ~isequal(x,y)
    error('mvst:dissyn:noiseConflict','Bwc and Dwc must specify the same channels.');
end
end

function x = pad_noise(x,n,m,q)
if ~isnumeric(x) || ~isreal(x) || ndims(x)>3 || size(x,1)~=n || ...
        size(x,2)~=m || ~all(isfinite(x(:)))
    error('mvst:dissyn:noiseSize','Incompatible or nonfinite Brownian channel data.');
end
if size(x,3)<q, x(:,:,size(x,3)+1:q) = 0; end
end

function m = infer_m(sys, n)
if isfield(sys,'Bw') && ~isempty(sys.Bw); m = size(sys.Bw,2);
elseif isfield(sys,'Dw') && ~isempty(sys.Dw); m = size(sys.Dw,2);
elseif ~isempty(sys.Bwc); m = size(sys.Bwc,2);
else; m = 1; end
end

function supply = check_supply(supply, sys, n, m) %#ok<INUSD>
if ~isfield(supply,'type') || isempty(supply.type); supply.type = 'l2gain'; end
end

function sys = fill_defaults(sys, n, mu, m)
z = @(a,b,c) zeros(a,b,c);
if ~isfield(sys,'Bw') ||isempty(sys.Bw);  sys.Bw  = zeros(n,m);  end
% Pair all three coefficients of the same Brownian increment by index.
sys.Ac = channel_array(getf(sys,'Ac',[]));
sys.Bc = channel_array(getf(sys,'Bc',[]));
if isempty(sys.Ac), sys.Ac = z(n,n,0); end
if isempty(sys.Bc), sys.Bc = z(n,mu,0); end
if isempty(sys.Bwc), sys.Bwc = z(n,m,0); end
q = max([size(sys.Ac,3) size(sys.Bc,3) size(sys.Bwc,3)]);
sys.Ac = pad_noise(sys.Ac,n,n,q);
sys.Bc = pad_noise(sys.Bc,n,mu,q);
sys.Bwc = pad_noise(sys.Bwc,n,m,q);
if ~isfield(sys,'C')  ;                   sys.C   = zeros(0,n);  end
if ~isfield(sys,'Du') ||isempty(sys.Du);  sys.Du  = zeros(size(sys.C,1),mu); end
if ~isfield(sys,'Dw') ||isempty(sys.Dw);  sys.Dw  = zeros(size(sys.C,1),m);  end
% scheduled jump
if ~isfield(sys,'J')  ||isempty(sys.J);   sys.J   = eye(n);      end
P = size(sys.J,3);
if ~isfield(sys,'BJ') ||isempty(sys.BJ)||size(sys.BJ,3)~=P; sys.BJ = z(n,mu,P); end
if ~isfield(sys,'CJ') ;                   sys.CJ  = zeros(0,n);  end
pzj = size(sys.CJ,1);
% jump-disturbance dimension md is inferred from .Jw/.DJw (default 0: pure
% state reset).  It is INDEPENDENT of the flow disturbance dimension m.
Jw0  = getf(sys,'Jw',[]);  DJw0 = getf(sys,'DJw',[]);
if     ~isempty(Jw0);  md = size(Jw0,2);
elseif ~isempty(DJw0); md = size(DJw0,2);
else;                  md = 0; end
if ~isfield(sys,'Jw') ||isempty(sys.Jw)||size(sys.Jw,2)~=md||size(sys.Jw,3)~=P
    sys.Jw = z(n,md,P); end
if ~isfield(sys,'DJu')||isempty(sys.DJu); sys.DJu = zeros(pzj,mu); end
if ~isfield(sys,'DJw')||isempty(sys.DJw)||size(sys.DJw,2)~=md; sys.DJw = zeros(pzj,md); end
end

function s = obj2struct(obj)
% Best-effort mvst.System -> struct (field copy of public properties).
s = struct();
p = properties(obj);
for k = 1:numel(p); s.(p{k}) = obj.(p{k}); end
end

function v = getf(s, f, d); if isfield(s,f)&&~isempty(s.(f)); v=s.(f); else; v=d; end; end

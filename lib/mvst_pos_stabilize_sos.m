function res = mvst_pos_stabilize_sos(sys, opts)
%MVST_POS_STABILIZE_SOS  Timer-dependent copositive-SOS state-feedback synthesis
%   for positive impulsive systems under constant / minimum / range dwell-time,
%   the timer-dependent branch of MVST_POS_STABILIZE.  It designs a
%   flow gain Kc(tau) and a jump gain Kd (or Kd(theta)) using the change of
%   variables of Lemma lem:pos:cov (X = diag(lambda), Uc = Kc X, Ud = Kd X), so
%   the design conditions are linear in (lambda, Uc, Ud) at each timer value.
%
%   Two objectives:
%     * STABILIZATION (default): the timer-dependent conditions of
%       Thm th:pos:stabzfix(b) (constant) and Prop. prop:pos:stabzdwell
%       (minimum eq:pos:stabzMDT / range eq:pos:stabzRDT).  The routine
%       maximizes the copositive decrease slack and certifies feasibility.
%     * GAIN-OPTIMAL (when OPTS.norm = 'Linf' and disturbance/output data are
%       present): the SAME positivity change of variables together with the
%       closed-loop peak-gain rows of Cor. cor:pos:Linfslice (forward tube
%       xi = lambda), minimizing an upper bound on the Linf x ellinf gain.
%       The gain inequalities alone do not imply exponential stability
%       when disturbance channels vanish.
%
%   ROWS (exactly as displayed; forward timer tau = t - t_k of eq:pos:timer):
%     positivity  A(tau) X + Bc Uc + alpha I >= 0        (entrywise, on the
%                 dwell-time interval),  J X(theta) + Bd Ud >= 0  (entrywise);
%     decrease    [-dX/dtau + A X + Bc Uc] 1 <= -eps 1   (stabilization)
%                 or  [-dX/dtau + A X + Bc Uc] 1 + Ec 1 <= 0  (gain, the tube
%                 flow of the closed loop);
%     jump        [J X(theta) + Bd Ud - X(0)] 1 <= -eps 1  (stabilization)
%                 or  <= -Ed 1  (gain);
%     output      Cc X + Dc Uc >= 0 and Cd X(theta) + Dd Ud >= 0 entrywise,
%                 (Cc X + Dc Uc) 1 + Fc 1 <= gamma 1,  (Cd X(theta) + Dd Ud) 1
%                 + Fd 1 <= gamma 1   (gain only);
%     tail        minimum dwell-time adds the frozen tail
%                 [A(Tmin) X(Tmin) + Bc Uc(Tmin)] 1 <= (-eps 1 | -Ec 1)
%                 (eq:pos:szm:tail).
%   No differentiability pin (book form).  Range dwell-time imposes the jump
%   rows for all theta in [Tmin,Tmax] via the interval multiplier, with a
%   timer-dependent jump gain Ud(theta).
%
%   OPTIONAL script-side regularization (default OFF; NOT a book condition):
%   OPTS.Kmax caps the recovered flow gain magnitude by the copositive rows
%   Kmax X - Uc >= 0 and Uc + Kmax X >= 0 (the NAHS C5/C6 rows); documented as
%   a numerical regularizer only.
%
%   SYS FIELDS: .A (n x n or a handle @(tau)), .Bc/.B (n x mc),
%     .J (n x n), .Bd (n x md; default Bc); gain mode also reads
%     .Ec/.E/.Bw,.Cc/.C,.Fc/.F/.Dw,.Ed,.Cd,.Fd,.Dc,.Dd.
%     Ec and Fc have one column per flow disturbance. Ed and Fd have one
%     column per jump disturbance. Dc and Dd multiply the control inputs.
%   OPTS FIELDS: .dwell 'constant'|'min'|'range'; .Tbar/.Tmin/.Tmax; .norm
%     ('Linf' selects gain-optimal); .deg (timer degree, default 2); .eps
%     (positivity floor, default 1e-4);
%     .Kmax (optional gain cap, default []); .solver.
%
%   RES FIELDS: .feas; .gamma (gain mode); .slack (stabilization); .Kc @(tau),
%     .Kd (md x n, or @(theta) for range); .lambda @(tau); .Uc,.Ud (raw
%     polynomials); .class,.dwell,.info.
%
%   See also MVST_POS_STABILIZE, MVST_POS_GAIN_SOS, MVST_SOSMATRVAR,
%   MVST_SOSPOSMATRVAR.

    if nargin < 2; opts = struct(); end
    oo   = mvst_opts(opts);
    dwl  = lower(mvst_getf(opts,'dwell',''));
    deg  = mvst_getf(opts,'deg', 2);
    eps0 = mvst_getf(opts,'eps', 1e-4);
    Kmax = mvst_getf(opts,'Kmax', []);
    if ~isscalar(eps0) || ~isreal(eps0) || ~isfinite(eps0) || eps0<=0
        error('mvst:pos:gaindata','The positivity floor must be strictly positive.');
    end
    if ~any(strcmp(dwl,{'constant','min','range'}))
        error('mvst:pos:dwell','dwell must be ''constant'',''min'' or ''range''.');
    end

    A  = mvst_getf(sys,'A',[]);
    Bc = mvst_getf(sys,'Bc', mvst_getf(sys,'B',[]));
    if isempty(A) || isempty(Bc); error('mvst:pos:syn','SYS needs .A and .Bc/.B.'); end
    n  = matdim(A); mc = size(Bc,2);
    J  = mvst_getf(sys,'J', zeros(n));
    Bd = mvst_getf(sys,'Bd', Bc); md = size(Bd,2);

    if size(Bc,1)~=n || size(Bd,1)~=n || ~isequal(size(J),[n n])
        error('mvst:pos:gaindata','Inconsistent state dimensions for Bc, Bd or J.');
    end

    % A request for a gain bound requires disturbance and output data.
    Ec = mvst_getf(sys,'Ec', mvst_getf(sys,'E',mvst_getf(sys,'Bw',[])));
    Cc = mvst_getf(sys,'Cc', mvst_getf(sys,'C',[]));
    gainmode = strcmpi(mvst_getf(opts,'norm',''),'Linf');
    if gainmode && (isempty(Ec) || isempty(Cc))
        error('mvst:pos:gaindata','Linf synthesis requires a disturbance and a performance output.');
    end

    Tmin = mvst_getf(opts,'Tmin', mvst_getf(sys,'Tmin',[]));
    Tmax = mvst_getf(opts,'Tmax', mvst_getf(sys,'Tmax',[]));
    switch dwl
        case 'constant'
            T = mvst_getf(opts,'Tbar', mvst_getf(sys,'Tbar', Tmin));
            if isempty(T); error('mvst:pos:Tbar','dwell ''constant'' needs Tbar.'); end
        case 'min'
            if isempty(Tmin); error('mvst:pos:Tmin','dwell ''min'' needs Tmin.'); end
            T = Tmin;
        case 'range'
            if isempty(Tmin)||isempty(Tmax); error('mvst:pos:Trange','range needs Tmin,Tmax.'); end
            T = Tmax;
    end

    if gainmode
        [Fc,Ed,Cd,Fd,Dc,Dd,qc,qd] = gain_data(sys, Ec, Cc, n, mc, md);
        wc = ones(size(Ec,2),1);
        wd = ones(size(Ed,2),1);
    end

    pvar th;
    prog = sosprogram(th);
    mons  = monomials(th, 0:deg);
    [prog, lam] = mvst_sosmatrvar(prog, mons, [n 1]);
    [prog, Uc ] = mvst_sosmatrvar(prog, mons, [mc n]);
    if strcmp(dwl,'range')
        [prog, Ud] = mvst_sosmatrvar(prog, mons, [md n]);   % Ud(theta)
    else
        [prog, Ud] = mvst_sosmatrvar(prog, monomials(th,0), [md n]);  % constant Ud
    end
    [prog, al] = mvst_sosposmatrvar(prog, 1, 0, th);        % alpha >= 0
    if gainmode
        gv = dpvar('gam'); prog = sosdecvar(prog, gv);
    else
        sl = dpvar('sl');  prog = sosdecvar(prog, sl);       % decrease slack
        prog = sosineq(prog, 1 - sl);                        % slack <= 1: scaling a feasible (lambda,U,sl) by c>1 stays feasible (monotonicity), so the maximized slack is unbounded without this cap
    end

    onen = ones(n,1);
    g  = th*(1-th);
    lamdot = diff(lam,th)/T;
    lam0 = subs(lam,th,0); lamT = subs(lam,th,1); UcT = subs(Uc,th,1);
    Ath  = evalM(A, T*th);
    AX = @(L,M) M .* (ones(size(M,1),1)*L.');                 % (M diag(L))_{ij} = M_ij L_j

    % ---- positivity (entrywise) on the dwell-time interval --------------------- %
    Mmetz = AX(lam,Ath) + Bc*Uc + al*eye(n);
    prog  = intv_mat(prog, Mmetz, g, th, deg);
    % ---- flow / decrease on the dwell-time interval ---------------------------- %
    AXBU  = AX(lam,Ath) + Bc*Uc;
    if gainmode
        flow = -lamdot + AXBU*onen + Ec*wc;                    % <= 0
        prog = intv_vec(prog, -flow, g, th, deg, n);
        Yc = AX(lam,Cc) + Dc*Uc;
        if any(Dc(:)) || any(Cc(:)<0)
            prog = intv_mat(prog,Yc,g,th,deg);
        end
        outf = Yc*onen + Fc*wc - gv*ones(qc,1);
        prog = intv_vec(prog, -outf, g, th, deg, qc);
    else
        flow = -lamdot + AXBU*onen + sl*onen;                     % <= 0 (slack)
        prog = intv_vec(prog, -flow, g, th, deg, n);
    end
    % ---- positivity of the certificate ------------------------------------ %
    prog = intv_vec(prog, lam - eps0*onen, g, th, deg, n);
    % ---- optional gain cap (script-side regularizer, default off) --------- %
    if ~isempty(Kmax)
        Xrow = ones(mc,1)*lam.';                        % broadcast lambda over mc rows
        prog = intv_mat(prog, Kmax*Xrow - Uc, g, th, deg);
        prog = intv_mat(prog, Uc + Kmax*Xrow, g, th, deg);
    end

    % ---- jump rows (theta = T for constant/min; [Tmin,Tmax] for range) ---- %
    if strcmp(dwl,'range')
        Mj  = AX(lam,J) + Bd*Ud;                  % J X(theta) + Bd Ud(theta)
        prog = jmp_mat(prog, Mj, th, Tmin, T, deg);
        if gainmode
            jt = Mj*onen - lam0 + Ed*wd;       % <= 0
            prog = jmp_vec(prog, -jt, th, Tmin, T, deg, n);
            Yd = AX(lam,Cd) + Dd*Ud;
            if any(Dd(:)) || any(Cd(:)<0)
                prog = jmp_mat(prog,Yd,th,Tmin,T,deg);
            end
            oj = Yd*onen + Fd*wd - gv*ones(qd,1);
            prog = jmp_vec(prog, -oj, th, Tmin, T, deg, qd);
        else
            jt = Mj*onen - lam0 + sl*onen;        % <= 0 (slack)
            prog = jmp_vec(prog, -jt, th, Tmin, T, deg, n);
        end
    else
        Mj  = AX(lamT,J) + Bd*Ud;                 % J X(T) + Bd Ud
        for i=1:n; for j=1:n; prog = siq(prog, Mj(i,j)); end; end
        if gainmode
            jt = Mj*onen - lam0 + Ed*wd;  for i=1:n; prog=siq(prog,-jt(i)); end
            Yd = AX(lamT,Cd) + Dd*Ud;
            if any(Dd(:)) || any(Cd(:)<0)
                for i=1:qd; for j=1:n; prog=siq(prog,Yd(i,j)); end; end
            end
            oj = Yd*onen + Fd*wd - gv*ones(qd,1);
            for i=1:qd; prog=siq(prog,-oj(i)); end
        else
            jt = Mj*onen - lam0 + sl*onen;   for i=1:n; prog=siq(prog,-jt(i)); end
        end
    end

    % ---- minimum dwell-time frozen tail (eq:pos:szm:tail) ---------------------- %
    if strcmp(dwl,'min')
        tail = AX(lamT,evalM(A,T))*onen + Bc*(UcT*onen);
        if gainmode; tail = tail + Ec*wc;
        else;        tail = tail + sl*onen; end
        for i=1:n; prog = siq(prog, -tail(i)); end
    end

    % ---- objective -------------------------------------------------------- %
    if gainmode; prog = sossetobj(prog, gv); else; prog = sossetobj(prog, -sl); end
    so = mvst_sosopts(oo);
    [prog, sinfo] = mvst_sossolve(prog, so);
    res = struct('feas',false,'gamma',[],'slack',[],'Kc',[],'Kd',[], ...
                 'lambda',[],'Uc',[],'Ud',[],'class','impulsive','dwell',dwl,'info',[]);
    res.info = struct('deg',deg,'T',T,'solver',oo.solver,'certified',false,'status',sinfo);
    if sinfo.pinf ~= 0 || sinfo.dinf ~= 0; return; end
    if ~(sinfo.numerr < 2)
        % Keep the documented SOSNOSDP candidate only for an uncertified optimum.
        if ~strcmpi(char(oo.solver),'nosdp') || ~strcmp(sinfo.nosdp_status,'uncertified_optimal')
            return;
        end
        warning('mvst:uncertified','The SOSNOSDP optimum is uncertified. Check info.certified before using the design.');
    end
    if gainmode
        gval = double(sosgetsol(prog, gv));
        if ~isfinite(gval); return; end
        res.gamma = gval;
    else
        res.slack = double(sosgetsol(prog, sl));
        if ~isfinite(res.slack) || res.slack <= 1e-7; return; end
    end
    lamv = sosgetsol(prog,lam);
    Ucv = sosgetsol(prog,Uc);
    Udv = sosgetsol(prog,Ud);
    res.Uc = Ucv; res.Ud = Udv;
    if strcmp(dwl,'min')
        timer = @(tau) min(tau,T)/T;
    else
        timer = @(tau) tau/T;
    end
    res.lambda = @(tau) double(subs(lamv,th,timer(tau)));
    res.Kc = @(tau) gainrow(Ucv,lamv,th,timer(tau),mc);
    if strcmp(dwl,'range'); res.Kd = @(theta) gainrow(Udv,lamv,th,theta/T,md);
    else;                   res.Kd = gainrow(Udv,lamv,th,1,md); end
    res.feas = true;
    res.info.certified = sinfo.numerr < 2;
end

% ======================================================================= %
function [Fc,Ed,Cd,Fd,Dc,Dd,qc,qd] = gain_data(sys, Ec, Cc, n, mc, md)
    qc = size(Cc,1); pc = size(Ec,2);
    Fc = mvst_getf(sys,'Fc', mvst_getf(sys,'F',mvst_getf(sys,'Dw',zeros(qc,pc))));
    Fd = mvst_getf(sys,'Fd',[]);
    Ed = mvst_getf(sys,'Ed', zeros(n,size(Fd,2)));
    Cd = mvst_getf(sys,'Cd', Cc); qd = size(Cd,1);
    pd = size(Ed,2);
    if isempty(Fd); Fd = zeros(qd,pd); end
    Dc = mvst_getf(sys,'Dc', zeros(qc,mc));
    Dd = mvst_getf(sys,'Dd', zeros(qd,md));
    if size(Ec,1)~=n || size(Ed,1)~=n || size(Cc,2)~=n || size(Cd,2)~=n ...
       || ~isequal(size(Fc),[qc pc]) || ~isequal(size(Fd),[qd pd]) ...
       || ~isequal(size(Dc),[qc mc]) || ~isequal(size(Dd),[qd md])
        error('mvst:pos:gaindata','Inconsistent dimensions for control, disturbance or output matrices.');
    end
    disturbance = [Ec(:);Ed(:);Fc(:);Fd(:)];
    if ~isreal(disturbance) || any(~isfinite(disturbance)) || any(disturbance < 0)
        error('mvst:pos:gaindata','Disturbance matrices Ec, Ed, Fc and Fd must be nonnegative.');
    end
end

function K = gainrow(U, lam, th, thv, m)
% Kc(tau) = U(tau) * diag(lambda(tau))^{-1}  (rational, stored as the U,X pair;
% this evaluator returns the numeric gain at a timer value).
    Uv = double(subs(U, th, thv));  Uv = reshape(Uv, m, []);
    lv = double(subs(lam, th, thv)); lv = lv(:).';
    K = Uv ./ (ones(m,1)*lv);
end

function prog = intv_mat(prog, M, g, th, deg, varargin)
    [p,q] = size(M);
    for i=1:p; for j=1:q
        [prog,S] = mvst_sosposmatrvar(prog, 1, max(0,deg), th);
        prog = sosineq(prog, M(i,j) - g*S);
    end; end
end
function prog = intv_vec(prog, v, g, th, deg, m)
    for i=1:m
        [prog,S] = mvst_sosposmatrvar(prog, 1, max(0,deg), th);
        prog = sosineq(prog, v(i) - g*S);
    end
end
function prog = jmp_mat(prog, M, th, Tmin, T, deg)
    gm = (th - Tmin/T)*(1 - th); [p,q] = size(M);
    for i=1:p; for j=1:q
        [prog,S] = mvst_sosposmatrvar(prog, 1, max(0,deg), th);
        prog = sosineq(prog, M(i,j) - gm*S);
    end; end
end
function prog = jmp_vec(prog, v, th, Tmin, T, deg, m)
    gm = (th - Tmin/T)*(1 - th);
    for i=1:m
        [prog,S] = mvst_sosposmatrvar(prog, 1, max(0,deg), th);
        prog = sosineq(prog, v(i) - gm*S);
    end
end
function prog = siq(prog, e)
% Guarded scalar SOS inequality: SOSTOOLS 4.00 builds a DEGENERATE SDP block
% for a symbolically-zero argument (e.g. a structurally-zero output column),
% so skip a row that is PROVABLY the constant 0 (a vacuous 0 >= 0); impose any
% row carrying a polynomial or decision variable.
    if isZeroConst(e); return; end
    prog = sosineq(prog, e);
end
function tf = isZeroConst(e)
    try d = double(e); tf = all(d(:)==0); catch; tf = false; end
end
function d = matdim(A); if isa(A,'function_handle'); d=size(A(0),1); else; d=size(A,1); end; end
function M = evalM(A, tau); if isa(A,'function_handle'); M=A(tau); else; M=A; end; end

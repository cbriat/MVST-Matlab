function res = mvst_pos_oc(sys, opts)
%MVST_POS_OC  Linear costs for a single positive system.
%   RES = MVST_POS_OC(SYS, OPTS) uses SYS.A (Metzler), nonnegative
%   OPTS.q, qT, qd and initial state x0 (alias X10). Scalar times are
%   measured from zero. RES.p0 is the initial costate. RES.p(t) evaluates
%   the costate and RES.Jopt gives the cost when x0 is supplied.
%
%   OPTS.mode selects one of the following problems.
%     'finite'  Uncontrolled system on [0,T] with terminal weight qT.
%       Supply distinct interior jump times in opts.tk and a common
%       nonnegative reset sys.J (default identity). At an interior jump
%       p(tk) is the post-jump value and p(tk-) = J'*p(tk) + qd.
%       Between jumps -dp/dt = A'*p + q. A and q can be functions of time.
%     'inf'     Constant Hurwitz drift and constant running cost only.
%     'dwell'   Stable periodic system with period opts.Tp and constant
%       data. The initial state is post-jump, so p(Tp) = J'*p(0) + qd
%       gives the pre-jump value at the end of one period.
%     'bangbang'  As for 'finite', with additive flow input Bc*u,
%       cost rc'*u and 0 <= u <= ubc (default upper bound one).
%       Bc (alias B) and rc can be functions of time. RES.sigmac(t)
%       gives rc(t)+Bc(t)'*p(t) and RES.Kc(t) gives the minimizing
%       input. The cost uses trapezoidal quadrature with opts.ngrid
%       points (default 400), split at all jumps. No jump controls.
%     'stateconstr'  Continuous flow with constant A, Bc and Ec,
%       |u| <= Ec*x, Ec of size [number of inputs, number of states].
%       The minimizing law is u = -RES.Kc(t)*x. The costate satisfies
%       -dp/dt = A'*p + q - Ec'*abs(rc + Bc'*p), p(T) = qT.
%       The running weights q and rc can depend on time.
%
%   The caller must ensure that admissible controls preserve positivity.
%   For example A - abs(Bc)*Ec Metzler suffices in 'stateconstr'.
%   For 'bangbang' this holds when Bc is nonnegative.
%
%   See also MVST_POS_GAIN, MVST_POS_STABILIZE, MVST_POS_STABILITY.

    arguments
        sys  (1,1) struct
        opts (1,1) struct = struct()
    end
    mode = lower(mvst_getf(opts,'mode',''));
    if isempty(mode); error('mvst:pos:ocmode','OPTS.mode is required.'); end
    A = getf(sys,'A');
    n = size(evalat(A,0),1);
    drift(A,0,n);
    x0 = mvst_getf(opts,'x0',mvst_getf(opts,'X10',[]));
    if ~isempty(x0); x0 = vec(x0,n,true); end
    res = struct('Jopt',[],'p',[],'p0',[],'ptil',[],'sigmac',[],'sigmad',[], ...
                 'Kc',[],'feas',false,'mode',mode);
    unsupported(sys,{'Jf','BJ','BJf'});
    if any(strcmp(mode,{'bangbang','stateconstr'}))
        unsupported(sys,{'Bd'});
        unsupported(opts,{'ubd','rd'});
    end
    if any(strcmp(mode,{'inf','stateconstr'}))
        unsupported(sys,{'J'});
        unsupported(opts,{'tk','qd'});
    end
    if any(strcmp(mode,{'inf','dwell'}))
        unsupported(opts,{'tk','qT'});
    end
    if isa(A,'function_handle') && ~any(strcmp(mode,{'finite','bangbang'}))
        error('mvst:pos:ocdata','This mode requires a constant drift.');
    end

    switch mode
        case 'inf'
            q = vec(mvst_getf(opts,'q',[]),n,true);
            if max(real(eig(A))) >= 0
                error('mvst:pos:ocinf','''inf'' needs a Metzler-Hurwitz A.');
            end
            p = -(A.')\q;
            res.p0 = p; res.p = @(t) p;
        case {'finite','bangbang'}
            [res.p0,res.p,edges,flows] = costate_backward(sys,opts,n);
            if strcmp(mode,'bangbang')
                res = oc_bangbang(sys,opts,res,x0,edges,flows,n);
                return
            end
        case 'dwell'
            [res.p0,res.p] = costate_periodic(sys,opts,n);
        case 'stateconstr'
            res = oc_stateconstr(sys,opts,res,x0,n);
            return
        otherwise
            error('mvst:pos:ocmode', ...
                  'OPTS.mode must be finite|inf|dwell|bangbang|stateconstr.');
    end
    res.feas = all(isfinite(res.p0) & res.p0 >= -1e-9);
    if ~isempty(x0); res.Jopt = res.p0.'*x0; end
end

function [p,pfun,edges,flows] = costate_backward(sys,opts,n)
    A = sys.A;
    q = mvst_getf(opts,'q',zeros(n,1));
    qd = vec(mvst_getf(opts,'qd',[]),n,true);
    p = vec(mvst_getf(opts,'qT',[]),n,true);
    J = reset_matrix(sys,n);
    T = horizon(opts);
    tk = mvst_getf(opts,'tk',[]);
    if ~isempty(tk)
        validateattributes(tk,{'numeric'},{'vector','real','finite','>',0,'<',T});
        tk = sort(tk(:).');
        if any(diff(tk)==0)
            error('mvst:pos:ocdata','Jump times must be distinct.');
        end
    end
    edges = [0 tk T];
    flows = cell(1,numel(edges)-1);
    for e = numel(flows):-1:1
        left = edges(e); right = edges(e+1);
        if isa(A,'function_handle') || isa(q,'function_handle')
            rhs = @(t,y) -drift(A,t,n).'*y - vec(evalat(q,t),n,true);
            sol = solve_interval(rhs,[right left],p);
            flows{e} = @(t) deval(sol,t);
        else
            H = [A.' vec(q,n,true); zeros(1,n+1)];
            flows{e} = @(t) backward(H,p,right-t);
        end
        p = flows{e}(left);
        if e > 1; p = J.'*p + qd; end
    end
    pfun = @(t) piecewise_costate(t,edges,flows,n);
end

function out = piecewise_costate(t,edges,flows,n)
    t = min(max(t(:).',0),edges(end));
    out = zeros(n,numel(t));
    for j = 1:numel(t)
        k = find(edges(1:end-1)<=t(j),1,'last');
        out(:,j) = flows{k}(t(j));
    end
end

function p = backward(H,pr,dt)
    % Integrate the affine adjoint without inverting the drift.
    z = expm(H*dt)*[pr;1];
    p = z(1:end-1);
end

function [p0,pfun] = costate_periodic(sys,opts,n)
    Tp = mvst_getf(opts,'Tp',mvst_getf(opts,'Tbar',mvst_getf(opts,'T',[])));
    if isempty(Tp); error('mvst:pos:ocTp','Supply a positive period.'); end
    validateattributes(Tp,{'numeric'},{'real','scalar','positive','finite'});
    q = vec(mvst_getf(opts,'q',[]),n,true);
    qd = vec(mvst_getf(opts,'qd',[]),n,true);
    J = reset_matrix(sys,n);
    H = [sys.A.' q; zeros(1,n+1)];
    W = expm(H*Tp);
    E = W(1:n,1:n); M = E*J.';
    if max(abs(eig(M))) >= 1
        error('mvst:pos:ocperiodic','The periodic transition must be Schur stable.');
    end
    p0 = (eye(n)-M)\(E*qd+W(1:n,end));
    pT = J.'*p0 + qd;
    pfun = @(t) piecewise_costate(t,[0 Tp],{@(v) backward(H,pT,Tp-v)},n);
end

function res = oc_bangbang(sys,opts,res,x0,edges,flows,n)
    Bc = getf(sys,'Bc','B');
    m = size(evalat(Bc,0),2);
    rc = mvst_getf(opts,'rc',zeros(m,1));
    ub = vec(mvst_getf(opts,'ubc',ones(m,1)),m,true);
    sigma = @(t,p) vec(evalat(rc,t),m,false) + input_matrix(Bc,t,n,m).'*p;
    sigc = @(t) sigma(t,res.p(t));
    res.sigmac = sigc;
    res.Kc = @(t) ub.*(sigc(t)<0);
    % Integrate each closed interval with its own one-sided values.
    grid = linspace(0,edges(end),grid_size(opts));
    offset = 0;
    for k = 1:numel(flows)
        a = edges(k); b = edges(k+1);
        tg = [a grid(grid>a & grid<b) b];
        values = zeros(size(tg));
        for j = 1:numel(tg)
            t = tg(j);
            values(j) = ub.'*min(0,sigma(t,flows{k}(t)));
        end
        offset = offset + trapz(tg,values);
    end
    if ~isempty(x0); res.Jopt = res.p0.'*x0 + offset; end
    res.feas = isfinite(offset) && all(isfinite(res.p0));
end

function res = oc_stateconstr(sys,opts,res,x0,n)
    A = sys.A;
    Bc = getf(sys,'Bc','B'); m = size(Bc,2);
    validateattributes(Bc,{'numeric'},{'real','finite','size',[n m]});
    Ec = getf(sys,'Ec');
    validateattributes(Ec,{'numeric'},{'real','finite','nonnegative','size',[m n]});
    T = horizon(opts);
    q = mvst_getf(opts,'q',zeros(n,1));
    qT = vec(mvst_getf(opts,'qT',[]),n,true);
    rc = mvst_getf(opts,'rc',zeros(m,1));
    sigma = @(t,p) vec(evalat(rc,t),m,false) + Bc.'*p;
    rhs = @(t,p) -A.'*p - vec(evalat(q,t),n,true) + Ec.'*abs(sigma(t,p));
    % Integrate in physical time directly from T to zero.
    sol = solve_interval(rhs,[T 0],qT);
    tg = linspace(0,T,grid_size(opts));
    P = deval(sol,tg);
    res.ptil = P(:,1); res.p0 = P(:,1);
    pfun = @(t) interp1(tg,P.',min(max(t(:),0),T),'linear').';
    res.p = pfun;
    res.Kc = @(t) diag(sign(sigma(t,pfun(t))))*Ec;
    res.feas = all(isfinite(P(:)));
    if ~isempty(x0); res.Jopt = res.p0.'*x0; end
end

function sol = solve_interval(rhs,span,initial)
    sol = ode45(rhs,span,initial,odeset('RelTol',1e-9,'AbsTol',1e-11));
    if sol.x(end)~=span(end) || any(~isfinite(sol.y(:)))
        error('mvst:pos:ocsolve','The costate integration failed.');
    end
end

function T = horizon(opts)
    T = mvst_getf(opts,'T',[]);
    if isempty(T); error('mvst:pos:ocT','Supply a positive horizon.'); end
    validateattributes(T,{'numeric'},{'real','finite','positive','scalar'});
end

function ng = grid_size(opts)
    ng = mvst_getf(opts,'ngrid',400);
    validateattributes(ng,{'numeric'},{'real','finite','integer','scalar','>=',2});
end

function J = reset_matrix(sys,n)
    J = mvst_getf(sys,'J',eye(n));
    validateattributes(J,{'numeric'},{'real','finite','nonnegative','size',[n n]});
end

function M = drift(A,t,n)
    M = evalat(A,t);
    validateattributes(M,{'numeric'},{'real','finite','nonempty','size',[n n]});
    if any(M(~eye(n))<0)
        error('mvst:pos:ocdata','A must be Metzler.');
    end
end

function B = input_matrix(Bc,t,n,m)
    B = evalat(Bc,t);
    validateattributes(B,{'numeric'},{'real','finite','size',[n m]});
end

function v = getf(s,f,alt)
    v = mvst_getf(s,f,[]);
    if isempty(v) && nargin>2; v = mvst_getf(s,alt,[]); end
    if isempty(v); error('mvst:pos:ocdata','Missing field ''%s''.',f); end
end

function unsupported(s,fields)
    for k = 1:numel(fields)
        if ~isempty(mvst_getf(s,fields{k},[]))
            error('mvst:pos:ocunsupported','Unsupported field ''%s'' in this mode.',fields{k});
        end
    end
end

function y = evalat(x,t)
    if isa(x,'function_handle'); y = x(t); else; y = x; end
end

function y = vec(x,n,nonnegative)
    if isempty(x); x = zeros(n,1); end
    validateattributes(x,{'numeric'},{'real','finite','vector','numel',n});
    y = x(:);
    if nonnegative && any(y<0)
        error('mvst:pos:ocdata','Expected a nonnegative vector.');
    end
end

function res = mvst_oc_dwell(md, jump, opts)
%MVST_OC_DWELL  Causal control and cost bounds under minimum or range dwell-time.
%   RES = MVST_OC_DWELL(MD,JUMP,OPTS) seeks a timer-dependent solution of
%   the flow Riccati equation with the jump equality at Tmin. The result
%   is a numerical test of sufficient conditions for a cost bound.
%
%   MD is a mode from MVST_MODE or a function @(tau) returning a mode at
%   elapsed time tau. For minimum dwell-time, the flow data must remain
%   constant after Tmin. JUMP specifies the constant reset J, input matrix
%   Bd (default no input), state cost Qd (default zero) and input cost Rd
%   (default identity). Use positive definite control pivots.
%
%   OPTS.dwell = 'min' requires Tmin > 0. The profile and flow gain are
%   held at their values at Tmin thereafter. The test includes the
%   free-phase inequality of Theorem 6.3.15.
%   OPTS.dwell = 'range' also requires Tmax >= Tmin. The profile extends
%   to Tmax. The relaxed jump inequality of Corollary 6.3.18 is checked
%   on a grid. Passing this test does not prove it between grid points.
%   OPTS.tol and maxit control the fixed point (defaults 1e-9 and 200).
%   OPTS.ngrid sets the quadrature and range test resolution (default
%   200, at least 25 points for the range test).
%
%   OPTS.mode = 'cost' (default) or 'average'. In average mode specify
%   W (matrix or function of tau), Winf (constant tail, default W(Tmin))
%   and Wjp (jump forcing), with zero forcing by default. For 'min', nu
%   is the limiting jump rate (default 1/Tmin). For 'range', mu is a
%   probability density of interval lengths (default uniform). The rate
%   is the reciprocal of the mean length. An explicit nu must agree.
%   At Tmax = Tmin the interval is deterministic and mu is unused.
%
%   RES.P0 is the initial matrix, Pfun(tau) the interpolated profile,
%   Kc(tau) the flow gain, and Kd the jump gain (matrix for 'min',
%   function of elapsed time for 'range'). RES.iters and residual give
%   the iteration count and final absolute change. The stopping test
%   uses the relative change, with tolerance min(OPTS.tol,1e-9).
%
%   RES.status = 'passed' means the numerical tests passed (RES.feas).
%   'violated' indicates a detected violation of the tested inequality.
%   'inconclusive' includes insufficient convergence, a sensitive fixed
%   point or an unresolved sign. Neither failure proves infeasibility.
%   RES.lmiMDT or lmiRDT gives the largest tested eigenvalue.
%   The solver also checks stability and evaluates the returned policy
%   independently for repeated intervals of length Tmin. This additional
%   check can reject valid solutions with semidefinite costs.
%   Very long intervals and unresolved decay at free-phase equality
%   can also lead to an inconclusive result. See the manual for details.
%   Only on success is Jbound set to the pairing of P0 and OPTS.X10
%   (if supplied), and rho to the average bound in average mode.
%   Both estimates are numerical. The range test is only on a grid.
%
%   See also MVST_IGRE_PERIODIC_SD, MVST_DRE_CT, MVST_CARE_CT, MVST_RIC_CT.

    if nargin < 3; opts = struct(); end
    dwl  = lower(mvst_getf(opts,'dwell',''));
    mode = lower(mvst_getf(opts,'mode','cost'));
    if ~any(strcmp(dwl,{'min','range'}))
        error('mvst:ocdwell:dwell','OPTS.dwell must be ''min'' or ''range''.');
    end
    tol   = mvst_getf(opts,'tol',1e-9);
    maxit = mvst_getf(opts,'maxit',200);
    ng    = mvst_getf(opts,'ngrid',200);
    Tmin  = mvst_getf(opts,'Tmin',[]);
    Tmax  = mvst_getf(opts,'Tmax',[]);
    validateattributes(tol,{'numeric'},{'scalar','real','finite','positive'},mfilename,'tol');
    validateattributes(maxit,{'numeric'},{'scalar','integer','finite','positive'},mfilename,'maxit');
    validateattributes(Tmin,{'numeric'},{'scalar','real','finite','positive'},mfilename,'Tmin');
    validateattributes(ng,{'numeric'},{'scalar','real','finite','integer','>=',2},mfilename,'ngrid');
    Dfp = Tmin;
    Dwin = Tmin;
    if strcmp(dwl,'range')
        validateattributes(Tmax,{'numeric'},{'scalar','real','finite','>=',Tmin},mfilename,'Tmax');
        Dwin = Tmax;
    end

    md0 = evalmd(md, Dfp);                         % data at the minimum dwell-time
    n   = md0.n;
    J   = mvst_getf(jump,'J', eye(n));
    Bd  = mvst_getf(jump,'Bd', zeros(n,0)); mdj = size(Bd,2);
    Qd  = mvst_getf(jump,'Qd', zeros(n));
    Rd  = mvst_getf(jump,'Rd', eye(max(mdj,1)));

    % ---- fixed point  P0 = FlowBack( JumpRiccati(P0), Delta ) ------------- %
    P0 = eye(n); delta = inf; it = 0;
    converged = false;
    while it < maxit && ~converged
        it = it + 1;
        Pm = jump_riccati(P0, J, Bd, Qd, Rd);
        [~,~,P0new] = backward_flow(md, Dfp, Pm, 1e-10);
        delta = norm(P0new - P0,'fro');
        converged = delta <= min(tol,1e-9)*norm(P0new,'fro');
        P0 = P0new;
    end
    [Pm,Kd] = jump_riccati(P0, J, Bd, Qd, Rd);
    [tt, Pt] = backward_flow(md, Dfp, Pm, 1e-10);
    thg = linspace(Tmin,Dwin,max(ng,25));
    if Dwin > Dfp
        [ts, Ps] = timer_flow(md, thg, Pm, 1e-9);
        tt = [tt(:); ts(2:end)];
        Pt = cat(3,Pt,Ps(:,:,2:end));
    end
    % Use the same timer for the profile and mode, including the frozen tail.
    timer = @(tau) min(max(tau,0),Dwin);
    profile = pchip(tt,reshape(Pt,n*n,[]));
    Pfun = @(tau) reshape(ppval(profile,timer(tau)),n,n);
    Kcfun = @(tau) exact_gain(Pfun(tau),evalmd(md,timer(tau)));

    res = struct('Jbound',[],'P0',P0,'Pfun',Pfun,'Kc',Kcfun,'Kd',[], ...
                 'feas',false,'lmiMDT',[],'lmiRDT',[],'rho',[],'iters',it, ...
                 'residual',delta,'dwell',dwl,'mode',mode);

    res.status = 'inconclusive';
    if strcmp(dwl,'min')
        res.Kd = Kd;
        [Gtail,K,~,S] = mvst_ric_ct(Pm,md0);
        res.lmiMDT = max(eig(Gtail));
        % Scale by the terms before cancellation in the free-phase test.
        scale = 2*norm(Pm*md0.A)+norm(md0.Q)+norm(S.'*K);
        for k = 1:md0.Nc
            C = md0.Ac(:,:,k);
            scale = scale+norm(C.'*Pm*C);
        end
        if isfield(md0,'Jf') && ~isempty(md0.Jf)
            for k = 1:numel(md0.lamf)
                C = md0.Jf(:,:,k);
                scale = scale+md0.lamf(k)*(norm(C.'*Pm*C)+norm(Pm));
            end
        end
        % Combine the closed-loop dynamics before adding the running
        % cost. This can expose a small positive cost lost in cancellation.
        Gclosed = closed_flow(Pm,md0,K);
        res.lmiMDT = max(res.lmiMDT,max(eig(Gclosed)));
        test = min(sign_test(Gtail,scale),sign_test(Gclosed,scale));
    else
        res.Kd = @(D) Kd;
        % Equality at Tmin follows from the jump update. All subsequent
        % test times are ODE output points, including Tmax.
        res.lmiRDT = 0;
        test = 1;
        if Tmax > Tmin
            for k = 2:numel(thg)
                P = Ps(:,:,k);
                Sc = Pm-P;
                res.lmiRDT = max(res.lmiRDT,max(eig(Sc)));
                test = min(test,sign_test(Sc,norm(Pm)+norm(P)));
            end
        end
    end

    if ~converged || ~relative_match(P0,Pt(:,:,1))
        return
    end
    if test < 0
        res.status = 'violated';
        return
    end
    if test == 0
        return
    end
    for k = 1:size(Pt,3)
        if min(eig(Pt(:,:,k))) < 0
            return
        end
        data = evalmd(md,tt(k));
        gain = exact_gain(Pt(:,:,k),data);
        % A cross weight can cancel both diagonal cost terms. Check each
        % direction before trusting the products in the policy evaluation.
        if any(data.S(:))
            base = data.Q+gain.'*data.R*gain;
            gap = running_cost(data,gain)-1e-8*base;
            if min(eig((gap+gap.')/2)) < 0
                return
            end
        end
        % A rounded product can hide slow growth over a long interval.
        if eps*Dwin*generator_scale(data,gain) > 1e-8
            return
        end
    end
    if strcmp(dwl,'min') && res.lmiMDT == 0 && any(Pm(:))
        % On an unbounded interval even very slow growth matters.
        % Allow a zero generator with no terms to cancel. Otherwise
        % require a resolved decay rate when accepting equality.
        rate = generator_scale(md0,K);
        if rate > 0 && max(real(eig(mvst_oc_generator(md0,K)))) >= -1e-8*rate
            return
        end
    end
    Jcl = J+Bd*Kd;
    Z = Qd;
    if mdj > 0; Z = Z+Kd.'*Rd*Kd; end
    if ~policy_check(md,Pfun,Tmin,Jcl,Z,P0)
        return
    end
    res.status = 'passed';
    res.feas = true;

    X10 = mvst_getf(opts,'X10', mvst_getf(opts,'x0',[]));
    if ~isempty(X10)
        res.Jbound = trace(P0.'*X10);               % <P_s(0), X10>
    end

    % ---- average-cost bound (secondary mode) ----------------------------- %
    if strcmp(mode,'average')
        res.rho = avg_rate(res, opts, Tmin, Tmax, dwl, ng, P0, Pm);
    end
end

% ======================================================================= %
%  Discrete jump I-GRE (post-jump P^+ -> pre-jump P^-), Schur elimination  %
% ======================================================================= %
function [Pm, Kd] = jump_riccati(Pp, J, Bd, Qd, Rd)
    Pp = (Pp+Pp.')/2;
    if size(Bd,2) == 0
        Pm = J.'*Pp*J + Qd; Pm = (Pm+Pm.')/2; Kd = zeros(0,size(J,1)); return;
    end
    Th = Rd + Bd.'*Pp*Bd; Th = (Th+Th.')/2;
    Sd = Bd.'*Pp*J;
    [~,flag] = chol(Th);
    if flag
        error('mvst:ocdwell:pivot','The jump input block must be positive definite.');
    end
    Kd = -(Th\Sd);
    % Evaluate the returned policy. Subtracting two large quadratic
    % forms can eliminate the entire jump cost.
    Jcl = J+Bd*Kd;
    Pm = Qd+Kd.'*Rd*Kd+Jcl.'*Pp*Jcl;
    Pm = (Pm+Pm.')/2;
end

% ======================================================================= %
%  Average-cost rate bounds (eq:IMP:AC:dwell:MDT:rho / RDT:rho)            %
% ======================================================================= %
function rho = avg_rate(res, opts, Tmin, Tmax, dwl, ng, P0, Pm)
    W    = mvst_getf(opts,'W', []);
    Winf = mvst_getf(opts,'Winf', []);
    Wjp  = mvst_getf(opts,'Wjp', zeros(size(P0)));
    nu   = mvst_getf(opts,'nu', []);
    Pfun = res.Pfun; ip = @(P,W) trace(P.'*W);
    if ~isempty(nu)
        validateattributes(nu,{'numeric'},{'scalar','real','finite','nonnegative'},mfilename,'nu');
    end
    % Integrate on adaptive steps. Sampling W only at grid points
    % can give zero for a nonzero periodic forcing.
    flow = @(t,c) ip(Pfun(t),evalW(W,t));
    opt = odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',Tmin/(ng-1));
    first = ode45(flow,[0 Tmin],0,opt);
    check_cost(first,Tmin);
    cost = first.y(end);
    if strcmp(dwl,'min')
        if isempty(nu); nu = 1/Tmin; end
        if nu > 1/Tmin
            error('mvst:ocdwell:rate','The jump rate cannot exceed 1/Tmin.');
        end
        if isempty(Winf); Winf = evalW(W,Tmin); end
        rho = nu*(cost+ip(P0,Wjp)) + (1-nu*Tmin)*ip(Pm,Winf);
        return
    end

    if Tmax == Tmin
        meanTime = Tmin;
        meanCost = cost;
    else
        mu = mvst_getf(opts,'mu',@(d) 1/(Tmax-Tmin));
        opt = odeset(opt,'MaxStep',(Tmax-Tmin)/(ng-1));
        F = ode45(flow,[Tmin Tmax],cost,opt);
        check_cost(F,Tmax);
        % Average the accumulated cost and length under the same law.
        q = integral(@(d) moments(d,mu,F),Tmin,Tmax,'ArrayValued',true, ...
                     'RelTol',1e-9,'AbsTol',1e-12);
        if any(~isfinite(q)) || abs(q(1)-1)>1e-7
            error('mvst:ocdwell:density','The density must integrate to one.');
        end
        meanTime = q(2)/q(1);
        meanCost = q(3)/q(1);
    end
    if ~isempty(nu) && abs(nu*meanTime-1)>1e-7
        error('mvst:ocdwell:rate','The jump rate must equal the reciprocal mean interval length.');
    end
    rho = (meanCost+ip(P0,Wjp))/meanTime;
end

function check_cost(sol,T)
    if sol.x(end)~=T || any(~isfinite(sol.y(:)))
        error('mvst:ocdwell:incomplete','The flow cost integration did not reach the requested time.');
    end
end

function q = moments(d,mu,F)
    w = mu(d);
    if ~isnumeric(w) || ~isscalar(w) || ~isreal(w) || ~isfinite(w) || w<0
        error('mvst:ocdwell:density','The density must be finite and nonnegative at quadrature points.');
    end
    q = w*[1;d;deval(F,d)];
end

% ======================================================================= %
%  Small utilities                                                        %
% ======================================================================= %
function md = evalmd(md, tau)
    if isa(md,'function_handle'); md = md(tau); end
end
function [t,Pt,P0] = backward_flow(md,T,Pm,tol)
    [t,Pt] = timer_flow(md,[T 0],Pm,tol);
    t = flipud(t);
    Pt = flip(Pt,3);
    P0 = Pt(:,:,1);
end

function [t,Pt] = timer_flow(md,span,P,tol)
    n = size(P,1);
    rhs = @(tau,v) timer_rhs(reshape(v,n,n),evalmd(md,tau));
    scale = norm(P,'fro');
    duration = abs(span(end)-span(1));
    for t = linspace(span(1),span(end),5)
        data = evalmd(md,t);
        scale = max(scale,duration*norm(data.Q,'fro'));
    end
    if scale == 0; scale = 1; end
    opts = odeset('RelTol',tol,'AbsTol',max(realmin,tol*1e-2*scale), ...
                  'Events',@(tau,v) mvst_odecap(v,1e100));
    [t,V,te] = ode45(rhs,span,P(:),opts);
    if ~isempty(te) || t(end)~=span(end) || any(~isfinite(V(:)))
        error('mvst:ocdwell:incomplete','The Riccati integration did not cover the requested timer interval.');
    end
    Pt = reshape(V.',n,n,[]);
    Pt = (Pt+permute(Pt,[2 1 3])).*0.5;
end
function dv = timer_rhs(P,md)
    % Add the running cost after evaluating the closed-loop dynamics
    % in every direction, even if only one entry suffers cancellation.
    [~,K] = mvst_ric_ct(P,md);
    G = closed_flow(P,md,K);
    dv = -G(:);
end

function rate = generator_scale(md,K)
    % Bound the norm of the second-moment generator before cancellation.
    rate = 2*(norm(md.A)+norm(md.B)*norm(K));
    for j = 1:md.Nc
        rate = rate+(norm(md.Ac(:,:,j))+norm(md.Bc(:,:,j))*norm(K))^2;
    end
    if isfield(md,'Jf') && ~isempty(md.Jf)
        for j = 1:numel(md.lamf)
            rate = rate+md.lamf(j)*(norm(md.Jf(:,:,j))^2+1);
        end
    end
end

function G = closed_flow(P,md,K)
    % Compensate the sums so that, for example, a small diffusion term
    % is retained when another diffusion term cancels the drift.
    D = P*md.A;
    E = zeros(size(D));
    [D,E] = accumulate(D,E,D.');
    F = P*md.B*K;
    [D,E] = accumulate(D,E,F);
    [D,E] = accumulate(D,E,F.');
    for j = 1:md.Nc
        C = md.Ac(:,:,j)+md.Bc(:,:,j)*K;
        [D,E] = accumulate(D,E,C.'*P*C);
    end
    if isfield(md,'Jf') && ~isempty(md.Jf)
        for j = 1:numel(md.lamf)
            C = md.Jf(:,:,j);
            [D,E] = accumulate(D,E,md.lamf(j)*(C.'*P*C));
            [D,E] = accumulate(D,E,-md.lamf(j)*P);
        end
    end
    G = running_cost(md,K,D,E);
    G = (G+G.')/2;
end

function Q = running_cost(data,K,D,E)
    if nargin == 2
        D = zeros(data.n);
        E = D;
    end
    H = data.S*K;
    [D,E] = accumulate(D,E,data.Q);
    [D,E] = accumulate(D,E,H);
    [D,E] = accumulate(D,E,H.');
    [D,E] = accumulate(D,E,K.'*data.R*K);
    Q = D+E;
end

function [S,E] = accumulate(A,E,B)
    % Elementwise TwoSum. E accumulates the rounding errors.
    S = A+B;
    Bhi = S-A;
    E = E+((A-(S-Bhi))+(B-Bhi));
end

function result = sign_test(G,scale)
    % A positive eigenvalue never passes. Keep exact zeros, including
    % equalities on the entire range. Treat uncertain signs separately.
    d = eig(G);
    if max(d) > 1e-8*scale
        result = -1;
    elseif any(d~=0 & abs(d)<=1e-8*scale)
        result = 0;
    else
        result = 1;
    end
end

function ok = relative_match(P,H)
    % Check every direction, including directions with small weight.
    R = 1e-6*(P+H)/2;
    D = P-H;
    ok = min(eig(R-D))>=0 && min(eig(R+D))>=0;
end

function ok = policy_check(md,Pfun,T,Jcl,Z,P0)
    % With the returned gains fixed, the backward map over one period
    % is p -> M*p+b in an orthonormal basis of symmetric matrices.
    % Its linear part at the minimizing gains is also the derivative
    % of the Riccati map. Evaluate the cost independently of iteration.
    ok = false;
    n = size(P0,1);
    U = mvst_svecbasis(n);
    d = size(U,2);
    Y = [mvst_liftsym(zeros(n),{Jcl}).', U.'*Z(:)];
    costTol = max(realmin,1e-13*norm(P0,'fro'));
    opts = odeset('RelTol',1e-10,'AbsTol',[1e-13*ones(d*d,1); costTol*ones(d,1)], ...
                  'Events',@(t,v) mvst_odecap(v,1e100));
    [t,V,te] = ode45(@rhs,[T 0],Y(:),opts);
    if ~isempty(te) || t(end)~=0 || any(~isfinite(V(:))); return; end
    result = reshape(V(end,:),d,d+1);
    M = result(:,1:d);
    A = eye(d)-M;
    % The inverse norm matters even for a scalar map of condition number one.
    if max(abs(eig(M)))>=1 || min(svd(A))<=1e-7*max(1,norm(M))
        return
    end
    P = reshape(U*(A\result(:,end)),n,n);
    ok = relative_match(P0,(P+P.')/2);

    function dv = rhs(tau,v)
        data = evalmd(md,tau);
        K = exact_gain(Pfun(tau),data);
        L = mvst_oc_generator(data,K);
        Q = running_cost(data,K);
        D = -L.'*reshape(v,d,d+1);
        D(:,end) = D(:,end)-U.'*Q(:);
        dv = D(:);
    end
end

function K = exact_gain(P, md)
    [~, K] = mvst_ric_ct((P+P.')/2, md);
end
function W = evalW(W, tau)
    if isa(W,'function_handle'); W = W(tau); end
    if isempty(W); W = 0; end
end

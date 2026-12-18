function res = mvst_steer(sys, Xf, T, opts)
%MVST_STEER  Class-dispatched finite-time optimal covariance steering.
%   RES = MVST_STEER(SYS,XF,T) steers the state (second-moment) covariance of
%   the controlled system SYS from its initial covariance to the target XF over
%   the horizon [0,T], by the forward-backward (FB) algorithm: for a symmetric
%   terminal multiplier M it runs the BACKWARD I-GRE from P(T)=M to obtain the
%   time-varying gains, propagates the closed-loop covariance FORWARD, and finds
%   the M for which Sigma(T;M)=XF by the damped Newton core MVST_STEER_NEWTON.
%   RES = MVST_STEER(SYS,XF,T,OPTS) passes options (see below).
%
%   CLASS SELECTION.  OPTS.class chooses the system class; when omitted it is
%   inferred from SYS.  Supported classes and the SYS layout each expects:
%
%     'ct'       single-mode continuous-time diffusion.  SYS is an MVST_MODE
%                or a single-mode MVST_SYSTEM.
%     'mjls'     Markov-jump diffusion.  SYS is a multi-mode MVST_SYSTEM
%                (.modes,.Pi,.pi0).
%                Forward: the coupled per-mode moment equation, aggregate
%                Sigma = sum_i X_i started from pi0(i)*X0.
%     'switched' dwell-time switched diffusion.  SYS = struct('modes',{modes},
%                'Tdwell',Td).  Backward: the mode-dependent I-GRE integrated
%                through the schedule with a restart at each switch.
%     'sd'       sampled-data (zero-order-hold) control.  SYS = struct('A','B',
%                'Ac','Bc','Q','R','Tbar').  Backward: the impulsive I-GRE on
%                the augmented state z=[x;u]; forward: augmented covariance with
%                sample-and-hold resets.  A time-varying flow is supplied by
%                making SYS.A a function handle @(t). The input starts at
%                zero. At each interior sample, x+ = J*x- (default J = I)
%                and u+ = K*x-. The input block must be positive definite.
%                The calculation excludes additive forcing.
%     'poisson'  GBM + Poissonian-jump diffusion.  SYS = struct('A','B','Cc',
%                'Dc','Jc','lam','Q','R') with Cc,Dc,Jc cell arrays of the
%                diffusion / jump channels and lam the rate vector.
%
%   A function handle for the drift selects the time-varying equations.
%   Use a numeric zero for W or omit it. Additive forcing is unsupported.
%   Switched systems cycle through the given modes in order. The common
%   reset J applies at interior switches only.
%
%   OPTS fields (all optional):
%     .class  one of the strings above (default: inferred from SYS).
%     .tv     accepted for compatibility. Coefficients may be functions of time.
%     .X0     initial state covariance.  Defaults to the mode's .X0 for 'ct'
%             and 'mjls'; REQUIRED for 'switched', 'sd', 'poisson'.
%     .M0     initial Newton multiplier (default zeros(n)). An
%             inadmissible initial guess is retried once from zero.
%     .tol    Newton gap tolerance (default 1e-7, via MVST_STEER_NEWTON).
%     .maxit  Newton iteration cap (default 60, via MVST_STEER_NEWTON).
%
%   RES fields (mirroring the retired MVST_STEER_CT):
%     .M      optimal terminal multiplier,
%     .t      time grid of the returned covariance trajectory,
%     .Sigma  n x n x nt covariance trajectory,
%     .K      optimal gain object (shape depends on class: an m x n x nt array
%             for 'ct'/'switched'/'poisson', a 1 x M cell of such arrays for
%             'mjls', a 1 x N cell of the sample gains for 'sd'),
%     .res    final terminal gap norm,
%     .iters  Newton iterations taken,
%     .hist   gap-norm history,
%     .class  the resolved class string.
%     .pivots for 'sd', smallest eigenvalue of each input block, in time order.
%   For all classes, failure to reach the target within OPTS.tol raises an error.
%
%   See also MVST_STEER_NEWTON, MVST_STEER_ELLIPSE, MVST_STEER_COMPONENTS.
if nargin < 4; opts = struct(); end
if ~isstruct(sys) || ~(isfield(sys,'A') || isfield(sys,'modes'))
    error('mvst:steer:input', ...
        'SYS must be a mode/system struct carrying .A or .modes.');
end
if ~(isscalar(T) && isreal(T) && T > 0)
    error('mvst:steer:horizon', 'T must be a positive scalar.');
end
if size(Xf,1) ~= size(Xf,2)
    error('mvst:steer:target', 'XF (target covariance) must be square.');
end
validateattributes(T,{'numeric'},{'real','finite'});
% The object interface stores sampling, switching and jump data on modes.
if isfield(sys,'modes')
    modes = sys.modes;
else
    modes = {sys};
end
for j = 1:numel(modes)
    W = mvst_getf(modes{j},'W',0);
    if isa(W,'function_handle') || any(W(:))
        error('mvst:steer:forcing','Steering requires zero additive forcing.');
    end
    if ~isempty(mvst_getf(modes{j},'BJf',[])) || ~isempty(mvst_getf(modes{j},'BJ',[]))
        error('mvst:steer:jumpInput','Controlled jump maps are unsupported.');
    end
end
if isfield(sys,'modes')
    first = sys.modes{1};
    if isfield(first,'Td')
        sys.Td = first.Td;
    elseif isscalar(sys.modes) && (isfield(first,'Tbar') || isfield(first,'lamf'))
        sys = first;
    end
end
cls = lower(mvst_getf(opts,'class',infer_class(sys)));
switch cls
    case 'sd'
        n = size(mvst_evalc(sys.A,0),1); m = size(sys.B,2);
        X0 = req_X0(opts, cls);
        validateattributes(sys.Tbar,{'numeric'},{'real','scalar','positive','finite'});
        term = @(M) term_sd(M, sys, T, X0, n, m);
    case {'ct','mjls','switched','poisson'}
        cfg = flow_data(sys,cls,T);
        n = cfg.n;
        if ismember(char(cls),{'ct','mjls'})
            X0 = mvst_getf(opts,'X0',mvst_evalc(mvst_getf(cfg.modes{1},'X0',eye(n)),0));
        else
            X0 = req_X0(opts,cls);
        end
        term = @(M) term_flow(M,cfg,X0);
    otherwise
        error('mvst:steer:class','Unknown steering class ''%s''.', cls);
end

gapfn = @(mv) mvst_vech( term(mvst_unvech(mv,n)) - Xf );
M0 = mvst_getf(opts,'M0', zeros(n));
nopts = struct();
if isfield(opts,'tol');   nopts.tol   = opts.tol;   end
if isfield(opts,'maxit'); nopts.maxit = opts.maxit; end
for value = {M0,X0,Xf}
    validateattributes(value{1},{'numeric'},{'real','finite','size',[n n]});
    if ~issymmetric(value{1})
        error('mvst:steer:symmetry','M0, X0 and Xf must be symmetric.');
    end
end
tol = mvst_getf(nopts,'tol',1e-7);
validateattributes(tol,{'numeric'},{'scalar','finite','real','positive'});
validateattributes(mvst_getf(nopts,'maxit',60),{'numeric'}, ...
    {'scalar','integer','finite','positive'});
% A rejected trial may stop ode45 before the prescribed endpoint.
% Check both endpoints explicitly and restore the caller's warning state.
state = warning('off','MATLAB:ode45:IntegrationTolNotMet');
restore = onCleanup(@() warning(state));
if any(M0(:)) && any(~isfinite(gapfn(mvst_vech(M0))))
    warning('mvst:steer:restart','Inadmissible M0. Retrying from zero.');
    M0 = zeros(n);
end
[M,hist,it] = mvst_steer_newton(gapfn,M0,n,nopts);
if strcmp(cls,'sd')
    [terminal,tg,Sig,K,pivots] = term(M);
    res.pivots = pivots;
else
    [terminal,tg,Sig,K] = term(M);
    pivots = [];
end
% Recompute the gap for the returned multiplier, including on the last step.
finalGap = norm(mvst_vech(terminal-Xf));
if ~isfinite(finalGap) || finalGap >= tol || any(~isfinite(pivots) | pivots<=0)
    error('mvst:steer:noConvergence', ...
        'No admissible solution after %d iterations (gap %.3g, tolerance %.3g).', ...
        it,finalGap,tol);
end
hist(end) = finalGap;
res.M = M; res.t = tg; res.Sigma = Sig; res.K = K;
res.res = hist(end); res.iters = it; res.hist = hist; res.class = cls;
end

% ======================================================================= %
%  Class inference / small utilities                                       %
% ======================================================================= %
function cls = infer_class(sys)
if isfield(sys,'Jc') || isfield(sys,'lam') || isfield(sys,'lamf')
    cls = 'poisson';
elseif isfield(sys,'Tbar')
    cls = 'sd';
elseif isfield(sys,'Tdwell') || isfield(sys,'Td')
    cls = 'switched';
elseif isfield(sys,'modes') && numel(sys.modes) > 1
    cls = 'mjls';
else
    cls = 'ct';
end
end

function X0 = req_X0(opts, cls)
if ~isfield(opts,'X0') || isempty(opts.X0)
    error('mvst:steer:X0','OPTS.X0 (initial covariance) is required for class ''%s''.', cls);
end
X0 = opts.X0;
end

function S = symm(v, n)
S = reshape(v, n, n);  S = (S + S.')/2;
end

% ======================================================================= %
% Continuous-time, Markov jump, switched and Poisson steering
% ======================================================================= %
function c = flow_data(s,cls,T)
c.markov = strcmp(cls,'mjls');
c.modes = mvst_getf(s,'modes',{s});
c.n = size(mvst_evalc(c.modes{1}.A,0),1);
c.J = eye(c.n);
c.edges = [0 T];
c.Pi = 0;
c.pi0 = 1;
c.rates = [];
c.grid = linspace(0,T,200);
switch cls
    case 'mjls'
        c.Pi = s.Pi;
        c.pi0 = s.pi0;
        c.grid = linspace(0,T,160);
    case 'switched'
        Td = mvst_getf(s,'Tdwell',mvst_getf(s,'Td',[]));
        if isempty(Td)
            error('mvst:steer:schedule','Specify a positive switching interval Td.');
        end
        validateattributes(Td,{'numeric'},{'real','finite','positive','scalar'});
        sw = Td:Td:T;
        c.edges = [0 sw(sw<T-4*eps(T)) T];
        c.J = mvst_getf(s,'J',c.J);
    case 'poisson'
        c.grid = linspace(0,T,160);
        if isfield(s,'lamf')
            c.rates = s.lamf;
            c.jumps = s.Jf;
        else
            c.rates = s.lam;
            c.jumps = cat(3,s.Jc{:});
            s.Ac = cat(3,s.Cc{:});
            s.Bc = cat(3,s.Dc{:});
            c.modes = {s};
        end
        validateattributes(c.rates,{'numeric'},{'real','finite','nonnegative','vector'});
        if size(c.jumps,3)~=numel(c.rates)
            error('mvst:steer:rates','Specify one rate for each jump map.');
        end
end
end

function [SigT,tg,Sig,K] = term_flow(M,c,X0)
% Integrate P separately on each flow interval. Evaluate P by the ODE
% interpolant when computing the feedback, also in the forward equation.
n = c.n; count = numel(c.pi0); N = numel(c.edges)-1;
tg = c.grid; Sig = []; K = []; SigT = inf(n);
sol = cell(1,N); active = cell(1,N);
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
try
    p = repmat(M(:),count,1);
    for k = N:-1:1
        if c.markov
            modes = c.modes;
        else
            modes = c.modes(1+mod(k-1,numel(c.modes)));
        end
        active{k} = modes;
        ab = c.edges(k:k+1);
        B = ode45(@(t,y) flow_rhs(t,y,c,modes,[]),fliplr(ab),p,opts);
        if B.x(end)~=ab(1); return; end
        sol{k} = B;
        if k>1
            left = c.J.'*symm(B.y(:,end),n)*c.J;
            p = left(:);
        end
    end
    x = kron(c.pi0(:),X0(:));
    if nargout>1
        Sig = zeros(n,n,numel(tg));
        gains = cell(1,count);
    end
    for k = 1:N
        ab = c.edges(k:k+1);
        modes = active{k};
        F = ode45(@(t,y) flow_rhs(t,y,c,modes,sol{k}),ab,x,opts);
        if F.x(end)~=ab(2); return; end
        x = F.y(:,end);
        if nargout>1
            idx = find(tg>=ab(1) & (tg<ab(2) | k==N));
            if ~isempty(idx)
                Y = deval(F,tg(idx));
                P = deval(sol{k},tg(idx));
                for j = 1:numel(idx)
                    for i = 1:count
                        rows = (i-1)*n*n+(1:n*n);
                        Sig(:,:,idx(j)) = Sig(:,:,idx(j))+symm(Y(rows,j),n);
                        [~,Ki] = coefficients(modes{i},tg(idx(j)),symm(P(rows,j),n));
                        gains{i}(:,:,idx(j)) = Ki;
                    end
                end
            end
        end
        if k<N
            right = c.J*symm(x,n)*c.J.';
            x = right(:);
        end
    end
    if nargout>1
        if c.markov; K = gains; else; K = gains{1}; end
    end
    SigT = symm(sum(reshape(x,n*n,count),2),n);
catch err
    % Only numerical failures of a trial are admissible reasons to backtrack.
    if ~strcmp(err.identifier,'mvst:steer:trial'); rethrow(err); end
end
end

function dy = flow_rhs(t,y,c,modes,backwardSolution)
if any(~isfinite(y)) || norm(y,inf)>1e8
    error('mvst:steer:trial','Integration limit reached.');
end
n = c.n;
Y = reshape(y,n*n,[]);
backward = isempty(backwardSolution);
if backward
    P = Y;
    D = Y*c.Pi.';
else
    P = reshape(deval(backwardSolution,t),n*n,[]);
    D = Y*c.Pi;
end
for i = 1:numel(modes)
    X = symm(Y(:,i),n);
    [md,K] = coefficients(modes{i},t,symm(P(:,i),n));
    A = md.A+md.B*K;
    if backward
        H = A.'*X+X*A+md.Q+md.S*K+K.'*md.S.'+K.'*md.R*K;
    else
        H = A*X+X*A.';
    end
    for l = 1:size(md.Ac,3)
        C = md.Ac(:,:,l)+md.Bc(:,:,l)*K;
        if backward; C = C.'; end
        H = H+C*X*C.';
    end
    for l = 1:numel(c.rates)
        J = c.jumps(:,:,l);
        if backward; J = J.'; end
        H = H+c.rates(l)*(J*X*J.'-X);
    end
    D(:,i) = D(:,i)+reshape((H+H.')/2,[],1);
end
if backward; D = -D; end
dy = D(:);
end

function [a,K] = coefficients(md,t,P)
a.A = mvst_evalc(md.A,t);
a.B = mvst_evalc(md.B,t);
a.Q = mvst_evalc(md.Q,t);
a.R = mvst_evalc(md.R,t);
a.S = mvst_evalc(mvst_getf(md,'S',zeros(size(a.B))),t);
a.Ac = mvst_evalc(mvst_getf(md,'Ac',zeros(size(a.A,1),size(a.A,1),0)),t);
a.Bc = mvst_evalc(mvst_getf(md,'Bc',zeros(size(a.B,1),size(a.B,2),0)),t);
[n,m] = size(a.B);
if isempty(a.Ac); a.Ac = zeros(n,n,size(a.Bc,3)); end
if isempty(a.Bc); a.Bc = zeros(n,m,size(a.Ac,3)); end
if size(a.Ac,3)~=size(a.Bc,3)
    error('mvst:steer:noise','Ac and Bc must have the same number of channels.');
end
Theta = a.R; G = a.B.'*P+a.S.';
for l = 1:size(a.Ac,3)
    B = a.Bc(:,:,l);
    Theta = Theta+B.'*P*B;
    G = G+B.'*P*a.Ac(:,:,l);
end
[U,flag] = chol((Theta+Theta.')/2);
if flag~=0
    error('mvst:steer:trial','The input block is not positive definite.');
end
K = -(U \ (U.' \ G));
end

% ======================================================================= %
%  Sampled-data, constant or time-varying drift                            %
% ======================================================================= %
function [SigT,tg,Sig,K,pivots] = term_sd(M,s,T,X0,n,m)
d = n+m; ix = 1:n; iu = n+1:d;
J = mvst_getf(s,'J',eye(n));
S = mvst_getf(s,'S',zeros(n,m));
Q = [s.Q S; S.' s.R]; Q = (Q+Q.')/2;
Ac = mvst_getf(s,'Ac',zeros(n,n,0));
Bc = mvst_getf(s,'Bc',zeros(n,m,0));
if isempty(Ac); Ac = zeros(n,n,size(Bc,3)); end
if isempty(Bc); Bc = zeros(n,m,size(Ac,3)); end
if size(Ac,3)~=size(Bc,3)
    error('mvst:steer:noise','Ac and Bc must have the same number of channels.');
end
C = [Ac Bc; zeros(m,d,size(Ac,3))];

% The terminal time is excluded even when T/Tbar rounds just above an integer.
tk = s.Tbar:s.Tbar:T;
tk = tk(tk < T-4*eps(T));
N = numel(tk);
edges = [0 tk T];
oo = odeset('RelTol',1e-8,'AbsTol',1e-10, ...
    'Events',@(t,y) mvst_odecap(y,1e8));

% An incomplete integration or a nonpositive input block invalidates this
% trial. A nonfinite gap makes the Newton line search shorten the step.
SigT = inf(n); tg = []; Sig = zeros(n,n,0); K = cell(1,N); pivots = zeros(1,N);
P = blkdiag(M,zeros(m));
for k = N:-1:1
    [t,Y] = ode45(@(t,y) sd_flow(t,y,s,C,Q,true), ...
        [edges(k+2) edges(k+1)],P(:),oo);
    if t(end)~=edges(k+1) || any(~isfinite(Y(end,:))); return; end
    P = symm(Y(end,:),d);
    Puu = P(iu,iu);
    [U,flag] = chol(Puu);
    if flag~=0; return; end
    G = P(iu,ix)*J;
    K{k} = -(U \ (U.' \ G));
    if any(~isfinite(K{k}(:))); return; end
    if nargout>4
        pivots(k) = min(eig(Puu));
    end
    H = J.'*P(ix,ix)*J + G.'*K{k};
    P = blkdiag((H+H.')/2,zeros(m));
end

% Before the first sample the held input is fixed at zero.
Z = blkdiag((X0+X0.')/2,zeros(m));
for i = 1:N+1
    ti = linspace(edges(i),edges(i+1),30);
    [ts,Y] = ode45(@(t,y) sd_flow(t,y,s,C,Q,false),ti,Z(:),oo);
    if ts(end)~=edges(i+1) || any(~isfinite(Y(:))); return; end
    Z = symm(Y(end,:),d);
    if nargout>1
        tg = [tg;ts]; %#ok<AGROW>
        for j = 1:numel(ts)
            X = symm(Y(j,:),d);
            Sig(:,:,end+1) = X(ix,ix); %#ok<AGROW>
        end
    end
    if i<=N
        F = [J;K{i}];
        Z = F*Z(ix,ix)*F.';
    end
end
SigT = Z(ix,ix);
end

function dy = sd_flow(t,y,s,C,Q,backward)
d = size(Q,1);
A = [mvst_evalc(s.A,t) s.B; zeros(size(s.B,2),d)];
Y = symm(y,d);
if backward
    D = A.'*Y+Y*A+Q;
    for l = 1:size(C,3); D = D+C(:,:,l).'*Y*C(:,:,l); end
    D = -D;
else
    D = A*Y+Y*A.';
    for l = 1:size(C,3); D = D+C(:,:,l)*Y*C(:,:,l).'; end
end
dy = reshape((D+D.')/2,[],1);
end

function res = mvst_perf(sys, arg2, opts)
%MVST_PERF  Generic performance-analysis dispatcher (Chapter "Further
%  Performance Measures", Ch. 11).  One entry point for the performance
%  measures the book states conditions for, routed per system class to the
%  matching exact engine (Riccati / lifted-eigenvalue for the induced gains,
%  matrix-exponential / Lyapunov Gramian for the covariance measures).
%
%  ------------------------------------------------------------------------
%  TWO CALL FORMS
%  ------------------------------------------------------------------------
%
%  (1) DISPATCHER (measure by name):
%
%      RES = MVST_PERF(SYS, MEASURE)
%      RES = MVST_PERF(SYS, MEASURE, OPTS)
%
%  SYS is a thin/rich system struct (or an mvst.System) carrying the drift
%  .A (or .A0), the disturbance input .Bw and the performance output .C, plus
%  the per-class data below.  MEASURE is one of the strings:
%
%    'l2'        hybrid mean-square L2 x l2-gain (H-infinity type), the
%                worst-case energy amplification of Chapter "Dissipativity"
%                (def:diss:msgain).  Delegates to MVST_L2GAIN, so it
%                inherits every class of that router.
%    'tracegain' hybrid trace gain of def:perf:gains / th:perf:tracegain:
%                the SQUARE of the hybrid L2 x l2-gain.  Computed as
%                MVST_L2GAIN(...)^2 (same class coverage as 'l2').
%    'e2p'       hybrid energy-to-peak (generalized H2) gain, the induced
%                L2 x l2 -> Linf x linf gain of the deterministic system.
%                Its square is the hybrid peak gain below.
%    'peak'      largest output eigenvalue at unit disturbance intensity.
%    'h2'        hybrid H2 cost, the square root of the average output power.
%
%  For a fixed period Tbar, let S(tau) = C Pi(tau) C' on the flow and
%  Sd = Cd Pi(Tbar-) Cd' at the jump, with Pi the periodic controllability
%  Gramian. The jump output is evaluated BEFORE the reset x+ = J x-.
%       peak = max(sup_tau lambda_max(S(tau)), lambda_max(Sd))
%       H2^2 = (int_0^Tbar trace(S(tau)) dtau + trace(Sd)) / Tbar
%  Supply the optional jump output matrix as SYS.Cd or OPTS.Cd (.CJ is
%  also accepted). Omit it for flow output only. These measures use
%  real matrices with no jump disturbance or direct feedthrough.
%
%    'p2p'       deterministic peak-to-peak (star-norm, induced
%                Linf x linf -> Linf x linf) of Section sec:perf:ptpstar /
%                th:perf:ptp:seq / th:perf:ptp:dwell.  The decay-rate-certified
%                invariant-set LMIs are solved on a grid of (lambda,nu)
%                with local refinement in lambda (MVST_PERF_DWELL).
%                The DC lower bound for a stable jump-free
%                system is ||C A^{-1} Bw||_2 (prop:perf:ptplower).
%    'peakfull'  amplitude-bounded peak, full-block dual certificate of
%                prop:perf:peakgainfull: the same (lambda,nu) LMIs with a linear
%                output term (backend MVST_PERF_DWELL).
%
%   DWELL-TIME FAMILIES.  For 'e2p','peak','h2', OPTS.dwell in {'min','range'}
%   selects the timer-dependent supersolution tube / budget
%   certificates (prop:perf:peakgaindwell, th:perf:e2p:MDT/RDT,
%   th:perf:h2:MDT/RDT, prop:perf:ptpint:dwell), solved by the SOS-timer backend
%   MVST_PERF_DWELL; OPTS.dwell absent (or 'constant') uses the steady /
%   periodic Gramian calculation.
%   The Gramian and dwell-time calculations require a single deterministic
%   mode. Nonzero .Ac, .Dwc, .Dw, .F, .Bd and .DJ are unsupported.
%
%  CLASS COVERAGE. For l2 and tracegain the impulsive/sd entry is the
%  sampled-output problem of MVST_L2GAIN with no state reset. For the
%  other measures the jump output, if present, is evaluated before J.
%
%      measure   | ct  mjls  switched  impulsive/sd  MDT/RDT
%      ----------+---------------------------------------------------------
%      l2        |  S   S      S          S           (MVST_L2GAIN)
%      tracegain |  S   S      S          S           (= l2^2)
%      e2p       |  S   -      -          S            S  (Gramian; SOS tube)
%      peak      |  S   -      -          S            S  (Gramian; SOS tube)
%      h2        |  S   -      -          S            S  (Gramian; SOS budget)
%      p2p       |  S   -      -          S            S  ((lambda,nu) LMI)
%      peakfull  |  S   -      -          S            S  (full-block (lambda,nu))
%
%  The last column concerns minimum and range dwell-time. For p2p the
%  timer-dependent refinement is optional. Peakfull uses constant storage.
%  The static lower bound for p2p and its square for peakfull are returned
%  in gammaLB only for the stable jump-free continuous-time case.
%
%  RES (uniform):
%    .gamma    the measure value (l2: gain; tracegain: gain^2; e2p: gain;
%              peak: peak gain = lmax; h2: cost).
%    .measure  the resolved measure name.
%    .class    the resolved class tag ('ct'|'impulsive' for the Gramian
%              measures, or the MVST_L2GAIN tag for 'l2'/'tracegain').
%    plus measure-specific extras: 'l2'/'tracegain' carry nothing further
%    ('tracegain' also .gammaL2); the Gramian measures carry .Pi (steady /
%    periodic-reset Gramian) and .H2sq / .e2psq / .p2psq.
%
%  OPTS (dispatcher): .class forces the class; .Tbar / .J supply the period
%  and reset for the impulsive Gramian measures; .npts / .nprofper / .profpts
%  set the plotting grids (see below). Any field is also forwarded to
%  MVST_L2GAIN for the induced gains.
%
%  For a stable period map, an augmented matrix exponential integrates the
%  output power. The periodic .e2psq and .p2psq are numerical upper bounds
%  on the peak eigenvalue and peak trace, respectively, including the
%  interpolation error between samples. As with the Lyapunov equation,
%  these bounds do not account for floating-point errors. The fields
%  .e2psqLower and .p2psqLower include both the sampled flow values and
%  the pre-jump output. If .peakConverged is false, the relative gap
%  exceeds 1e-8 for at least one of the bounds. The plotting samples
%  .tau, .power and .lambda describe the flow alone.
%
%  ------------------------------------------------------------------------
%  (2) LEGACY GRAMIAN BATCH (backward compatible):
%
%      RES = MVST_PERF(SYS, OUT, OPTS)
%
%  When the second argument is a STRUCT (not a measure name) the historical
%  batch interface is used unchanged: it returns ALL Gramian-based measures
%  of the constant-dwell-time impulsive system at once, with an optional
%  white-noise Monte-Carlo cross-check.  The system is
%       dx = (A x + Bw w) dt   on (0,Tbar),      x+ = J x   at each period,
%       z  = C x,
%  driven by unit-intensity white disturbance w, with periodic controllability
%  Gramian Pi(tau) and output Gramian S(tau) = C Pi(tau) C'.  The measures are
%       H2^2           = (1/Tbar) int_0^Tbar tr S(tau) dtau      (avg power),
%       energy2peak^2  = max_tau lambda_max( S(tau) )            (gen. H2),
%       peak2peak^2    = max_tau tr S(tau)                       (peak power).
%  The peak2peak returned is the INTENSITY peak-to-peak (peak output second
%  moment, the reachability envelope), which is Gramian-computable; the
%  DETERMINISTIC peak-to-peak (star-norm) is not (see the 'p2p' note above).
%
%  SYS fields (legacy):  .A (or .A0), .J (default I), .Tbar (required).
%  OUT fields (legacy):  .Bw (required), .C (required). For a nonzero
%                        jump output use the named measures above.
%  OPTS fields (legacy): .npts (200), .nprofper (1), .profpts (120), .mc
%                        (false; logical or struct with .seed/.dt/.ncyc/.nreal).
%  RES fields (legacy):  .H2 .energy2peak .peak2peak .H2sq .e2psq .p2psq
%                        .Pi .Pifun .Wc .M .tau .power .lambda .profile .mc.
%
%  See also MVST_L2GAIN, MVST_POS_STABILITY, MVST_POS_GAIN, MVST_DISS_SOS.

if nargin < 3 || isempty(opts); opts = struct(); end
if nargin < 2
    error('mvst:perf:nargin', ...
        'MVST_PERF needs at least a system and a measure name (or OUT struct).');
end

% ---- dispatch on the shape of the second argument ----
if ischar(arg2) || (isstring(arg2) && isscalar(arg2))
    res = perf_dispatch(sys, lower(char(arg2)), opts);
else
    res = perf_gramian_batch(sys, arg2, opts);   % legacy interface (OUT struct)
end
end

% =========================================================================
%  NEW DISPATCHER
% =========================================================================
function res = perf_dispatch(sys, measure, opts)
% Check the mode count before rich() combines the per-mode outputs.
if isa(sys,'mvst.System') && sys.M > 1 && ...
        any(strcmp(measure,{'e2p','peak','h2','p2p','peakfull'}))
    mvst_perf_inputs(sys,opts);
end
sys = normalize_sys(sys);

switch measure
    case {'l2', 'tracegain'}
        res = perf_induced(sys, measure, opts);

    case {'e2p', 'peak', 'h2'}
        % Use the SOS conditions for minimum and range dwell-times.
        dwl = lower(mvst_getf(opts,'dwell',''));
        if any(strcmp(dwl, {'min','range'}))
            res = mvst_perf_dwell(sys, measure, opts);
        else
            res = perf_gramian_measure(sys, measure, opts);
        end

    case 'p2p'
        % Deterministic peak-to-peak (star-norm) via the (lambda,nu)-bisected
        % invariant-set LMIs (th:perf:ptp:seq / th:perf:ptp:dwell), with the
        % DC-gain lower bound companion (prop:perf:ptplower).
        res = mvst_perf_dwell(sys, 'p2p', opts);

    case 'peakfull'
        % Amplitude-bounded peak, full-block dual certificate
        % (prop:perf:peakgainfull), same (lambda,nu) LMIs, linear output.
        res = mvst_perf_dwell(sys, 'peakfull', opts);

    otherwise
        error('mvst:perf:measure', ...
            ['Unknown measure ''%s''.  Valid measures: ' ...
             '''l2'', ''tracegain'', ''e2p'', ''peak'', ''h2'', ''p2p'', ' ...
             '''peakfull''.'], ...
            measure);
end
end

% -------------------------------------------------------------------------
%  Induced gains: 'l2' (delegate) and 'tracegain' (= l2^2)
% -------------------------------------------------------------------------
function res = perf_induced(sys, measure, opts)
% Strip the Gramian-only tuning fields before forwarding to MVST_L2GAIN.
lopts = rmfields(opts, {'npts', 'nprofper', 'profpts', 'mc'});
r = mvst_l2gain(sys, lopts);          % RES.gamma, RES.method

res = struct();
res.measure = measure;
res.class   = r.method;
if strcmp(measure, 'l2')
    res.gamma = r.gamma;              % the hybrid L2 x l2-gain
else                                  % 'tracegain'
    res.gammaL2 = r.gamma;
    res.gamma   = r.gamma^2;          % th:perf:tracegain: trace gain = L2-gain^2
end
end

% -------------------------------------------------------------------------
%  Covariance (Gramian) measures: 'e2p', 'peak', 'h2'
% -------------------------------------------------------------------------
function res = perf_gramian_measure(sys, measure, opts)
cls = resolve_gramian_class(sys, opts, measure);
mvst_perf_inputs(sys,opts);

A  = mvst_getf(sys, 'A', mvst_getf(sys, 'A0', []));
if isempty(A)
    error('mvst:perf:A', 'SYS must carry a drift .A (or .A0).');
end
n  = size(A, 1);
Bw = mvst_getf(sys, 'Bw', []);
C  = mvst_getf(sys, 'C',  []);
if isempty(Bw) || isempty(C)
    error('mvst:perf:io', ...
        'The Gramian measure ''%s'' needs the disturbance .Bw and output .C.', ...
        measure);
end
Cd = jump_output(n,sys,opts);

switch cls
    case 'ct'
        if any(Cd(:) ~= 0)
            error('mvst:perf:unsupported', ...
                'A nonzero jump output requires a periodic system with .Tbar.');
        end
        % Jump-free steady Gramian: He(A Pi) + Bw Bw' = 0 (prop:perf:h2classic).
        if max(real(eig(A))) >= 0
            error('mvst:perf:unstable', ...
                'The ct Gramian measure needs a Hurwitz drift .A.');
        end
        Pi = sylvester(A, A.', -Bw*Bw.');   % A Pi + Pi A' + Bw Bw' = 0 (base MATLAB, no Control System Toolbox)
        Pi = (Pi + Pi.')/2;
        S  = C*Pi*C.';  S = (S + S.')/2;
        H2sq  = trace(S);              % constant in time -> its own average
        e2psq = max(real(eig(S)));
        p2psq = trace(S);
        extra = struct('Pi', Pi);

    case 'impulsive'
        Tbar = mvst_getf(sys, 'Tbar', mvst_getf(opts, 'Tbar', []));
        if isempty(Tbar)
            error('mvst:perf:Tbar', ...
                'The impulsive Gramian measure needs the period .Tbar.');
        end
        J = mvst_getf(sys, 'J', mvst_getf(opts, 'J', eye(n)));
        g = gramian_core(A, J, Tbar, Bw, C, opts, Cd);
        H2sq = g.H2sq;  e2psq = g.e2psq;  p2psq = g.p2psq;
        extra = struct('Pi', g.Pi, 'Pifun', g.Pifun, 'tau', g.tau, ...
                       'power', g.power, 'lambda', g.lambda, ...
                       'e2psqLower',g.e2psqLower,'p2psqLower',g.p2psqLower, ...
                       'peakConverged',g.peakConverged);
end

res = struct();
res.measure = measure;
res.class   = cls;
res.H2sq = H2sq;  res.e2psq = e2psq;  res.p2psq = p2psq;
switch measure
    case 'h2'
        res.gamma = sqrt(H2sq);        % avg-power H2 cost
    case 'e2p'
        res.gamma = sqrt(e2psq);       % energy-to-peak gain (th:perf:e2p:seq)
    case 'peak'
        res.gamma = e2psq;             % hybrid peak gain (th:perf:peakgain)
end
fn = fieldnames(extra);
for k = 1:numel(fn); res.(fn{k}) = extra.(fn{k}); end
end

function Cd = jump_output(n,varargin)
% Accept the standard .CJ field as well as the timer solver's .Cd.
Cd = [];
for k = 1:numel(varargin)
    for field = {'Cd','CJ','perfCd'}
        C = mvst_getf(varargin{k},field{1},[]);
        if isempty(C); continue; end
        if ~isnumeric(C) || ~ismatrix(C) || ~isreal(C) || ...
                size(C,2) ~= n || any(~isfinite(C(:)))
            error('mvst:perf:unsupported', ...
                'The jump output .Cd or .CJ must be a finite real matrix with %d columns.',n);
        end
        if ~isempty(Cd) && ~isequal(Cd,C)
            error('mvst:perf:unsupported','Conflicting jump outputs in .Cd or .CJ.');
        end
        Cd = double(C);
    end
end
end

% -------------------------------------------------------------------------
%  Class resolution for the Gramian measures.  Only 'ct' and 'impulsive' are
%  book-characterized (th:perf:e2p:*, th:perf:h2:*).  Everything else routes
%  to the unsupported-class diagnostic.
% -------------------------------------------------------------------------
function cls = resolve_gramian_class(sys, opts, measure)
if isfield(opts, 'class') && ~isempty(opts.class)
    cls = lower(char(opts.class));
    if any(strcmp(cls, {'sd', 'sampled', 'sampleddata'})); cls = 'impulsive'; end
    if ~any(strcmp(cls, {'ct', 'impulsive'}))
        unsupported(cls, measure);
    end
    return;
end

A = mvst_getf(sys, 'A', mvst_getf(sys, 'A0', []));
multi = (iscell(A) && numel(A) > 1) || (~isempty(A) && size(A,3) > 1) ...
        || isfield(sys, 'modes');

if isfield(sys, 'Jf') || isfield(sys, 'lamf')
    unsupported('poisson', measure);
elseif multi && (isfield(sys, 'Pig') || isfield(sys, 'Pi'))
    unsupported('mjls', measure);
elseif multi || isfield(sys, 'Td')
    unsupported('switched', measure);
elseif isfield(sys, 'J') || isfield(sys, 'Tbar') ...
        || (isfield(opts, 'Tbar') && ~isempty(opts.Tbar))
    cls = 'impulsive';
else
    cls = 'ct';
end
end

% -------------------------------------------------------------------------
function unsupported(cls, measure)
error('mvst:perf:unsupported', ...
    ['Measure ''%s'' is not covered for the ''%s'' class: the book states ' ...
     'no Gramian (covariance) condition for it (the induced-gain theorems ' ...
     'cover this class instead).  Nearest supported pair: ''tracegain'' or ' ...
     '''l2'' on the ''%s'' class (both delegate to MVST_L2GAIN).'], ...
    measure, cls, cls);
end

% =========================================================================
%  LEGACY BATCH INTERFACE (returns all measures + optional Monte-Carlo)
% =========================================================================
function res = perf_gramian_batch(sys, out, opts)
mvst_perf_inputs(sys,opts);
mvst_perf_inputs(out,[]);
A  = mvst_getf(sys,'A', mvst_getf(sys,'A0',[]));
if isempty(A); error('mvst:perf:A','SYS must carry .A (or .A0).'); end
n  = size(A,1);
Cd = jump_output(n,sys,out,opts);
if any(Cd(:) ~= 0)
    error('mvst:perf:unsupported', ...
        'For a nonzero jump output use the named peak, e2p or h2 measure.');
end
J  = mvst_getf(sys,'J', eye(n));
Tbar = mvst_getf(sys,'Tbar',[]);
if isempty(Tbar); error('mvst:perf:Tbar','SYS.Tbar (period) is required.'); end
Bw = mvst_getf(out,'Bw',[]);
C  = mvst_getf(out,'C',[]);
if isempty(Bw) || isempty(C)
    error('mvst:perf:io','OUT must carry .Bw and .C.');
end

g = gramian_core(A, J, Tbar, Bw, C, opts, []);

res = struct();
res.H2          = sqrt(g.H2sq);
res.energy2peak = sqrt(g.e2psq);
res.peak2peak   = sqrt(g.p2psq);
res.H2sq  = g.H2sq;   res.e2psq = g.e2psq;   res.p2psq = g.p2psq;
res.Pi    = g.Pi;     res.Pifun = g.Pifun;
res.Wc    = g.Wc;     res.M = g.M;
res.tau   = g.tau;    res.power = g.power;    res.lambda = g.lambda;
res.profile = g.profile;
res.e2psqLower = g.e2psqLower;
res.p2psqLower = g.p2psqLower;
res.peakConverged = g.peakConverged;

% ---- optional Monte-Carlo cross-check of the H2 cost ----
mc = mvst_getf(opts,'mc',false);
res.mc = [];
if ~isequal(mc,false)
    if ~isstruct(mc); mc = struct(); end
    seed  = mvst_getf(mc,'seed',1);
    dt    = mvst_getf(mc,'dt',5e-3);
    ncyc  = mvst_getf(mc,'ncyc',400);
    nreal = mvst_getf(mc,'nreal',60);
    h2 = montecarlo_power(A, Bw, C, J, Tbar, seed, dt, ncyc, nreal);
    res.mc = struct('h2',h2,'seed',seed,'dt',dt,'ncyc',ncyc,'nreal',nreal);
end
end

% =========================================================================
%  PERIODIC GRAMIAN
% =========================================================================
function g = gramian_core(A, J, Tbar, Bw, C, opts, Cd)
npts     = mvst_getf(opts,'npts',200);
nprofper = mvst_getf(opts,'nprofper',1);
profpts  = mvst_getf(opts,'profpts',120);

validateattributes(Tbar,{'numeric'},{'real','scalar','positive','finite'});
validateattributes(npts,{'numeric'},{'real','scalar','integer','>=',2,'finite'});
validateattributes(profpts,{'numeric'},{'real','scalar','integer','>=',2,'finite'});
validateattributes(nprofper,{'numeric'},{'real','scalar','integer','nonnegative','finite'});
M = J*expm(A*Tbar);
% A computed radius a few rounding units below one does not distinguish
% a stable system from a rotation with a unit-modulus eigenvalue.
if any(~isfinite(M(:))) || max(abs(eig(M))) >= 1-32*eps(class(M))
    error('mvst:perf:unstable','The period map J*expm(A*Tbar) must be numerically Schur stable.');
end

% For p = vec(Pi), integrate p' = L*p + vec(Q) together with the output
% power integral. Neither A nor L needs to be invertible.
n = size(A,1);
Q = Bw*Bw.';
R = C.'*C;
L = kron(eye(n),A) + kron(A,eye(n));
D = [L Q(:); zeros(1,n*n+1)];
F = expm([D zeros(n*n+1,1); R(:).' 0 0]*Tbar);
Wc = reshape(F(1:n*n,end-1),n,n);
Wc = (Wc+Wc.')/2;
Pi0 = dlyap_kron(M,J*Wc*J.');
y0 = [Pi0(:);1];
g.H2sq = F(end,1:end-1)*y0/Tbar;
jump = [];
if any(Cd(:) ~= 0)
    % The first n^2 rows propagate Pi(0+) to Pi(Tbar-) before applying J.
    jump = output_values(Cd,F(1:n*n,1:end-1)*y0);
    if any(jump < 0)
        error('mvst:perf:power','The jump output power must be nonnegative.');
    end
    g.H2sq = g.H2sq + jump(2)/Tbar;
end
if ~isfinite(g.H2sq) || g.H2sq < 0
    error('mvst:perf:power','The calculated mean power must be finite and nonnegative.');
end
g.Pi = Pi0; g.Wc = Wc; g.M = M;
g.Pifun = @(tau) covariance(expm(D*tau)*y0,n);

% Keep the requested plotting grid separate from the peak calculation.
g.tau = linspace(0,Tbar,npts);
h = Tbar/(npts-1);
Y = period_samples(D,y0,h,npts);
values = output_values(C,Y);
g.lambda = values(1,:);
g.power = values(2,:);
[lo,hi,g.peakConverged] = peak_bounds(A,C,D,h,Y,values,jump);
g.e2psq = hi(1); g.e2psqLower = lo(1);
g.p2psq = hi(2); g.p2psqLower = lo(2);

% Pi0 is the periodic solution, so each period has the same profile.
ts = linspace(0,Tbar,profpts);
V = output_values(C,period_samples(D,y0,Tbar/(profpts-1),profpts));
tt = reshape(ts(:)+(0:nprofper-1)*Tbar,1,[]);
g.profile = struct('t',tt,'power',repmat(V(2,:),1,nprofper));
end

function Y = period_samples(D,y0,h,N)
F = expm(D*h);
Y = zeros(numel(y0),N);
Y(:,1) = y0;
for i = 2:N
    Y(:,i) = F*Y(:,i-1);
end
end

function P = covariance(y,n)
P = reshape(y(1:n*n),n,n);
P = (P+P.')/2;
end

function V = output_values(C,Y)
V = zeros(2,size(Y,2));
for i = 1:size(Y,2)
    S = C*covariance(Y(:,i),size(C,2))*C.';
    V(:,i) = [max(eig((S+S.')/2)); trace(S)];
end
if any(~isfinite(V(:)))
    error('mvst:perf:power','The output covariance must be finite.');
end
end

function [lo,hi,done] = peak_bounds(A,C,D,h,Y,V,jump)
% On [t,t+h], Pi''(t+s) = exp(A*s)*Pi''(t)*exp(A.'*s). Hence
%   ||Pi''(t+s)||_2 <= exp(2*mu*h)*||Pi''(t)||_F,
% where mu is the nonnegative part of the logarithmic norm of A.
% Linear interpolation has error at most h^2/8 times this bound.
% Apply it to v.'*C*Pi*C.'*v for unit v and sum over the rows of C
% for the trace. Convexity bounds the interpolant by its endpoint maxima.
mu = max(0,max(eig((A+A.')/2)));
scale = [norm(C,2)^2; norm(C,'fro')^2];
lo = max([V jump],[],2);
frozen = lo;
left = V(:,1:end-1); right = V(:,2:end);
Y = Y(:,1:end-1);
% Keep an upper bound for every interval removed from consideration.
% At the evaluation limit the bounds still apply, with a larger gap.
budget = 32768;
while true
    curvature = vecnorm(D*(D*Y));
    err = (h^2/8)*(scale*curvature);
    if 2*mu*h > log(realmax)
        err(err>0) = Inf;
    else
        err = exp(2*mu*h)*err;
    end
    ub = max(left,right)+err;
    if any(isnan(ub(:)))
        error('mvst:perf:power','The interpolation bound could not be evaluated.');
    end
    hi = max(frozen,max(ub,[],2));
    active = any(ub > (1+1e-8)*lo,1);
    done = ~any(active);
    if done || nnz(active)>budget
        return
    end
    frozen = max([frozen ub(:,~active)],[],2);
    budget = budget-nnz(active);
    h = h/2;
    Y = Y(:,active);
    mid = expm(D*h)*Y;
    vm = output_values(C,mid);
    lo = max(lo,max(vm,[],2));
    left = [left(:,active) vm];
    right = [vm right(:,active)];
    Y = [Y mid];
end
end

% =========================================================================
function s = normalize_sys(sys)
%NORMALIZE_SYS  Accept an mvst.System or a thin/rich struct, returning a
%  struct carrying the drift and the I/O blocks at the top level.
if isa(sys, 'mvst.System')
    r = sys.rich();                       % .A0 naming, may drop the I/O blocks
    t = sys.thin();
    if isstruct(t) && isfield(t, 'modes'); m1 = t.modes{1};
    elseif iscell(t);                      m1 = t{1};
    else;                                  m1 = t;
    end
    for f = {'A','A0','Bw','C','Dw','J','Tbar','Td','Cd','CJ','F','perfF','Bd','DJ'}
        if isstruct(m1) && isfield(m1, f{1}) && ~isfield(r, f{1})
            r.(f{1}) = m1.(f{1});
        end
    end
    s = r;
elseif isstruct(sys)
    s = sys;
else
    error('mvst:perf:input', ...
        'SYS must be a system struct or an mvst.System object.');
end
end

% =========================================================================
function s = rmfields(s, names)
%RMFIELDS  Remove any of NAMES present in the struct S (no error if absent).
for k = 1:numel(names)
    if isfield(s, names{k}); s = rmfield(s, names{k}); end
end
end

% =========================================================================
function W = vanloan_gram(A, Q, T)
%VANLOAN_GRAM  Finite-horizon Gramian W = int_0^T e^{As} Q e^{A's} ds by van
%  Loan's method: exponentiate the 2n x 2n block matrix [-A Q; 0 A'] and read
%  the Gramian off the upper-right and lower-right blocks of the result.
n = size(A,1);
F = [ -A, Q; zeros(n), A.' ];
G = expm(F*T);
W = G(n+1:end, n+1:end).' * G(1:n, n+1:end);
W = (W + W.')/2;
end

% =========================================================================
function X = dlyap_kron(M, Q)
%DLYAP_KRON  Solve the discrete Lyapunov equation X - M X M' = Q by the
%  Kronecker (vectorized) form vec(X) = (I - conj(M) kron M)^{-1} vec(Q).
n = size(M,1);
X = reshape((eye(n*n) - kron(conj(M),M)) \ Q(:), n, n);
X = (X + X.')/2;
end

% =========================================================================
function h2 = montecarlo_power(A, Bw, C, J, Tbar, seed, dt, ncyc, nreal)
%MONTECARLO_POWER  Average output second moment E|z|^2 under discrete-time
%  white noise, by Euler-Maruyama with the EXACT per-step disturbance
%  covariance (van Loan Gramian over one step), averaged over the second half
%  of each realization to discard the transient.  The RNG is seeded here so
%  the cross-check is deterministic and reproducible.
rng(seed);
n = size(A,1);
Ad = expm(A*dt);
Bd = vanloan_gram(A, Bw*Bw.', dt);
Lc = chol(Bd + 1e-12*eye(n),'lower');
acc = 0; cnt = 0; steps = round(Tbar/dt);
for r = 1:nreal
    x = zeros(n,1);
    for c = 1:ncyc
        for s = 1:steps
            x = Ad*x + Lc*randn(n,1);       % exact per-step covariance
            if c > ncyc/2
                z = C*x; acc = acc + z.'*z; cnt = cnt + 1;
            end
        end
        x = J*x;                            % jump
    end
end
h2 = acc/cnt;
end

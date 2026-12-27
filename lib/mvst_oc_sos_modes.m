function res = mvst_oc_sos_modes(sys, cost, dwell, opts)
%MVST_OC_SOS_MODES  Storage inequalities for Markov jump systems.
%  In continuous time use the flow matrix of MVST_OC_SOS in mode i
%  with sum_j Pi(i,j) P_j added to the state block. The objective
%  maximizes sum_i trace(P_i X0_i). In discrete time define
%
%    H_i = sum_j SYS.P(i,j) P_j,
%    F_i0 = [A_i B_i], F_il = [Ac_il Bc_il].
%
%  Maximize sum_i trace(P_i) subject to
%
%    [Q_i-P_i S_i; S_i' R_i] + sum_{l=0}^{q_i} F_il' H_i F_il >= 0.
%
%  The mode at the start of the step determines all coefficients.
%  Conditional on this mode, the channel noises have zero mean and
%  identity covariance and are independent of the past and next mode.
%  When a stabilizing Riccati solution with positive definite input
%  blocks exists, it gives the greatest feasible tuple. The discrete
%  objective selects it even for modes of zero initial probability.
%  Both costs below use the specified initial mode distribution.
%  Verify stability and the residuals before using the feedback.
%  Neither calculation includes additive forcing or separate resets.
%
%  SYS  a multi-mode system (MVST_SYSTEM):
%    .modes  1 x N cell of thin modes (MVST_MODE): drift .A, input .B, noise
%            .Ac/.Bc, and cost blocks .Q/.R/.S/.X0
%    .Pi     N x N continuous-time Markov generator (zero in discrete time)
%    .P      N x N discrete-time transition matrix (rows sum to 1,
%            default identity). Supply it via MVST_SYSTEM(...,'P',P).
%    .pi0    initial probabilities (MVST_SYSTEM defaults to the first mode,
%            missing field defaults to uniform). The reported cost is
%            weighted  sum_i pi0_i <P_i,X0_i>
%
%  COST  (optional) 1 x N cell of cost structs (.Q/.R/.S/.X0) overriding the
%    per-mode cost blocks; omit or [] to use the modes' own cost data.
%
%  DWELL  (struct; .type default 'arbitrary'):  'arbitrary' = continuous-time,
%    'discrete' = discrete-time Markov jump (per-mode transition A0, noise Ac).
%
%  OPTS  (struct or MVST.OPTIONS, optional; normalized by MVST_OPTS):
%    .solver   SDP backend 'sedumi' (default) | 'sdpt3' | 'mosek',  .fid
%              verbosity (default 0)
%    .riccati  continuous time only. Also return the Gauss-Seidel coupled-I-GRE benchmark solution
%              (default false): .Pric, .Kric filled when true.
%
%  Optimality concerns stabilizing controls under the assumptions of
%  the problem. A successful numerical solve alone does not establish it.
%  If the solver returns an unacceptable status or no usable solution,
%  P and K are empty and the costs are NaN.
%  RES:
%    .P     1 x N cell of computed certificates {P_i}
%    .K     1 x N cell of recovered gains {K_i}
%    .cost  struct  .primal  = sum_i pi0_i <P_i,X0_i>   (weighted value)
%                   .dual    = sum_i trace([Q_i S_i;S_i' R_i] Z_i^*), the
%                              mode-coupled moment (complementary-slackness) cost
%                   .riccati = cost at .Pric when requested, otherwise NaN
%    .feas  solver status and available decision values.  .hist  solver information
%    .Pric,.Kric  1 x N cells: Gauss-Seidel coupled-I-GRE benchmark (OPTS.riccati)
%
%  See also MVST_OC_SOS, MVST_CARE_CT, MVST_STAB_SOS_MODES, MVST_DISS_SOS_MODES.

if nargin < 2; cost  = []; end
if nargin < 3 || isempty(dwell); dwell = struct('type','arbitrary'); end
if nargin < 4; opts  = struct(); end
if ~isfield(dwell,'type') || isempty(dwell.type); dwell.type = 'arbitrary'; end
if ~isfield(sys,'modes')
    error('mvst:oc_sos_modes:input','SYS must be a multi-mode MVST_SYSTEM struct.');
end

modes = sys.modes;  N = numel(modes);
Pi = getf(sys,'Pi', zeros(N));
pi0 = getf(sys,'pi0', ones(1,N)/N);
if strcmp(dwell.type,'discrete')
    if ~isnumeric(Pi) || ~isequal(size(Pi),[N N]) || any(Pi(:) ~= 0)
        error('mvst:oc_sos_modes:generator','Use P for discrete time and omit Pi or set it to zero.');
    end
    Pi = getf(sys,'P',eye(N));
    if ~isnumeric(Pi) || ~isreal(Pi) || ~isequal(size(Pi),[N N]) || ...
            any(~isfinite(Pi(:))) || any(Pi(:)<0) || any(abs(sum(Pi,2)-1)>1e-12)
        error('mvst:oc_sos_modes:transition','P must be a nonnegative row-stochastic matrix.');
    end
    if ~isnumeric(pi0) || ~isreal(pi0) || ~isvector(pi0) || numel(pi0)~=N || ...
            any(~isfinite(pi0)) || any(pi0<0) || abs(sum(pi0)-1)>1e-12
        error('mvst:oc_sos_modes:pi0','pi0 must be a probability vector.');
    end
    if getf(opts,'riccati',false)
        error('mvst:oc_sos_modes:riccati','The Riccati benchmark requires continuous time.');
    end
elseif ~strcmp(dwell.type,'arbitrary')
    error('mvst:oc_sos_modes:type','Expected arbitrary or discrete.');
end
for data = [{sys},reshape(modes,1,[])]
    for field = {'J','BJ','Jf','BJf','lamf'}
        if ~isempty(getf(data{1},field{1},[]))
            error('mvst:oc_sos_modes:jumps','Separate reset data are unsupported.');
        end
    end
end
opts = mvst_opts(opts);
n = modes{1}.n;  m = modes{1}.m;

% Per-mode rich dynamics + cost blocks.
dyn = cell(1,N);  cst = cell(1,N);
for i = 1:N
    dyn{i} = to_dyn(modes{i}, n, m);
    cst{i} = mode_cost(cost, modes{i}, i, n, m);
end

% -------- one SOS program over {P_i} ---------------------------------------
V = mpvar('z', [n+m, 1]);
prog = sosprogram(V);
P = cell(1,N);
for i = 1:N
    [prog, P{i}] = sospolymatrixvar(prog, monomials(V,0), [n n], 'symmetric');
end
obj = 0;
for i = 1:N
    coup = zeros(n);  for j = 1:N; coup = coup + Pi(i,j)*P{j}; end
    M = oc_kyp(P{i}, dyn{i}, cst{i}, coup, dwell.type);
    prog = sosineq(prog, V.'*M*V);
    if strcmp(dwell.type,'discrete')
        obj = obj - trace(P{i});
    else
        obj = obj - trace(cst{i}.X0*P{i});
    end
end
prog = sossetobj(prog, obj);
o = mvst_sosopts(opts);
o.params.fid = getf(opts,'fid',0);
[prog, info] = mvst_sossolve(prog, o);
if ~mvst_sos_solution_available(prog,info)
    res.feas=false; res.hist=info; res.P=[]; res.K=[];
    res.Pric=[]; res.Kric=[];
    res.cost=struct('primal',NaN,'dual',NaN,'riccati',NaN);
    return
end


Pc = cell(1,N);  Kc = cell(1,N);
for i = 1:N; Pc{i} = double(sosgetsol(prog,P{i})); Pc{i} = (Pc{i}+Pc{i}.')/2; end
primal = 0;
for i = 1:N
    coup = zeros(n);  for j = 1:N; coup = coup + Pi(i,j)*Pc{j}; end
    [~, Kc{i}] = oc_kyp(Pc{i}, dyn{i}, cst{i}, coup, dwell.type);
    primal = primal + pi0(i)*trace(cst{i}.X0*Pc{i});
end
% Coupled dual: mode-coupled occupation second moments on u = K_i x.
Xocc = coupled_occupation(dyn, cst, Kc, Pi, pi0, dwell.type);
dual = 0;
for i = 1:N
    QSR  = [cst{i}.Q, cst{i}.S; cst{i}.S.', cst{i}.R];
    dual = dual + trace(QSR*[eye(n);Kc{i}]*Xocc{i}*[eye(n);Kc{i}].');
end

res.P    = Pc;
res.K    = Kc;
res.cost = struct('primal',primal,'dual',dual,'riccati',NaN);
res.feas = true;
res.hist = info;

if getf(opts,'riccati',false)
    [res.Pric, res.Kric] = coupled_riccati(modes, dyn, cst, Pi, dwell.type, n);
    res.cost.riccati = 0;
    for i=1:N
        res.cost.riccati = res.cost.riccati + pi0(i)*trace(cst{i}.X0*res.Pric{i});
    end
end
end

% =========================================================================
function [M, K, Theta] = oc_kyp(P, dyn, cst, coup, type)
%OC_KYP  Per-mode augmented KYP / Schur matrix C_Z(P) with Markov coupling COUP
%  equal to the generator term (CT) or expected next matrix (DT).
q = size(dyn.Ac,3);  pf = size(dyn.Jf,3);
if strcmp(type,'discrete')
    H = coup;
    Theta = cst.R + dyn.B0.'*H*dyn.B0;
    S = dyn.B0.'*H*dyn.A0 + cst.S.';
    acc = dyn.A0.'*H*dyn.A0 - P + cst.Q;
    for l = 1:q
        Ac = dyn.Ac(:,:,l); Bc = dyn.Bc(:,:,l);
        Theta = Theta + Bc.'*H*Bc;  S = S + Bc.'*H*Ac;  acc = acc + Ac.'*H*Ac;
    end
else
    Theta = cst.R;                 S = dyn.B0.'*P + cst.S.';
    acc   = dyn.A0.'*P + P*dyn.A0 + cst.Q + coup;
    for l = 1:q
        Ac = dyn.Ac(:,:,l); Bc = dyn.Bc(:,:,l);
        Theta = Theta + Bc.'*P*Bc;  S = S + Bc.'*P*Ac;      acc = acc + Ac.'*P*Ac;
    end
    for r = 1:pf
        Jf = dyn.Jf(:,:,r); BJf = dyn.BJf(:,:,r); lr = dyn.lamf(r);
        acc   = acc   + lr*(Jf.'*P*Jf - P);
        S     = S     + lr*(BJf.'*P*Jf);
        Theta = Theta + lr*(BJf.'*P*BJf);
    end
end
Theta = (Theta + Theta.')/2;
M = [acc, S.'; S, Theta];  M = (M + M.')/2;
K = [];
if nargout >= 2; K = -(Theta \ S); end
end

% =========================================================================
function Xocc = coupled_occupation(dyn, cst, K, Pi, pi0, type)
%COUPLED_OCCUPATION  Mode-coupled occupation second moments {X_i} solving
%  (CT)   Acl_i X_i + X_i Acl_i' + sum_l Acl_il X_i Acl_il'
%             + sum_j Pi(j,i) X_j + pi0_i X0_i = 0,
%  (DT)   X_j = pi0_j X0_j + sum_i Pi(i,j) Fcl_i(X_i),
%  where Pi in the discrete branch is SYS.P and Fcl_i is the full
%  closed-loop second-moment map in the source mode i.
N = numel(dyn); n = size(dyn{1}.A0,1); nn = n*n;
L = zeros(N*nn); rhs = zeros(N*nn,1);
for i = 1:N
    Acl = dyn{i}.A0 + dyn{i}.B0*K{i};
    rhs((i-1)*nn+(1:nn)) = -pi0(i)*cst{i}.X0(:);
    if strcmp(type,'discrete')
        Di = kron(Acl, Acl);
        for l = 1:size(dyn{i}.Ac,3)
            Accl = dyn{i}.Ac(:,:,l) + dyn{i}.Bc(:,:,l)*K{i}; Di = Di + kron(Accl,Accl);
        end
        cols = (i-1)*nn+(1:nn);
        for j = 1:N
            L((j-1)*nn+(1:nn),cols) = Pi(i,j)*Di;
        end
        L(cols,cols) = L(cols,cols) - eye(nn);
        continue
    else
        Di = kron(eye(n),Acl) + kron(Acl,eye(n));
        for l = 1:size(dyn{i}.Ac,3)
            Accl = dyn{i}.Ac(:,:,l) + dyn{i}.Bc(:,:,l)*K{i}; Di = Di + kron(Accl,Accl);
        end
    end
    Di = Di + Pi(i,i)*eye(nn);                          % j = i coupling
    L((i-1)*nn+(1:nn),(i-1)*nn+(1:nn)) = Di;
    for j = 1:N
        if j ~= i
            L((i-1)*nn+(1:nn),(j-1)*nn+(1:nn)) = Pi(j,i)*eye(nn);
        end
    end
end
x = L\rhs;  Xocc = cell(1,N);
for i = 1:N; Xi = reshape(x((i-1)*nn+(1:nn)),n,n); Xocc{i} = (Xi+Xi.')/2; end
end

% =========================================================================
function [Pc, Kc] = coupled_riccati(modes, dyn, cst, Pi, type, n)
%COUPLED_RICCATI  Gauss-Seidel benchmark for the coupled Markov-jump I-GRE.
%  Fold pi_ii P_i into A_i -> A_i + (pi_ii/2)I and the off-diagonal coupling
%  sum_{j~=i} pi_ij P_j into Q_i; each mode is then a standard single-mode ARE
%  (MVST_CARE_CT).  Continuous-time only (the benchmark for OPTS.riccati).
if strcmp(type,'discrete')
    error('mvst:oc_sos_modes:riccati','coupled Riccati benchmark is continuous-time.');
end
N = numel(modes);  Pc = cell(1,N);  Kc = cell(1,N);
for i = 1:N; Pc{i} = zeros(n); end
for it = 1:400
    Pold = Pc;
    for i = 1:N
        coupoff = zeros(n);
        for j = 1:N; if j ~= i; coupoff = coupoff + Pi(i,j)*Pc{j}; end; end
        mdi = modes{i};
        mdi.A = mdi.A + 0.5*Pi(i,i)*eye(n);
        mdi.Q = cst{i}.Q + coupoff;
        mdi.Q = (mdi.Q + mdi.Q.')/2;
        mdi.R = cst{i}.R;
        mdi.S = cst{i}.S;
        [Pc{i}, Kc{i}] = mvst_care_ct(mdi);
    end
    d = 0;  for i = 1:N; d = max(d, norm(Pc{i}-Pold{i},'fro')); end
    if d < 1e-11; break; end
end
if d >= 1e-11
    error('mvst:oc_sos_modes:convergence','The Riccati iteration did not converge.');
end
% Report the gains with the true (undamped) mode data and full coupling.
for i = 1:N
    coup = zeros(n);  for j = 1:N; coup = coup + Pi(i,j)*Pc{j}; end
    [~, Kc{i}] = oc_kyp(Pc{i}, dyn{i}, cst{i}, coup, type);
end
end

% =========================================================================
function dyn = to_dyn(md, n, m)
%TO_DYN  Thin mode -> rich per-mode dynamics struct for OC_KYP.
dyn.A0 = md.A;  dyn.B0 = md.B;
if isfield(md,'Ac') && ~isempty(md.Ac); dyn.Ac = md.Ac; else; dyn.Ac = zeros(n,n,0); end
if isfield(md,'Bc') && ~isempty(md.Bc)
    if isempty(dyn.Ac)
        dyn.Ac = zeros(n,n,size(md.Bc,3));
    elseif size(md.Bc,3) ~= size(dyn.Ac,3)
        error('mvst:oc_sos_modes:noise','Ac and Bc must have equal channel counts.');
    end
    dyn.Bc = md.Bc; else; dyn.Bc = zeros(n,m,size(dyn.Ac,3)); end
dyn.Jf = zeros(n,n,0);  dyn.BJf = zeros(n,m,0);  dyn.lamf = zeros(1,0);
end

function cst = mode_cost(cost, md, i, n, m)
%MODE_COST  Per-mode cost blocks from the COST cell override, else the mode.
if iscell(cost) && numel(cost) >= i && ~isempty(cost{i}); c = cost{i}; else; c = []; end
cst.Q  = pick(c,'Q',  md,'Q',  zeros(n));
cst.R  = pick(c,'R',  md,'R',  eye(m));
cst.S  = pick(c,'S',  md,'S',  zeros(n,m));
cst.X0 = pick(c,'X0', md,'X0', eye(n));
cst.Q  = (cst.Q  + cst.Q.') /2;
cst.R  = (cst.R  + cst.R.') /2;
cst.X0 = (cst.X0 + cst.X0.')/2;
end

function v = pick(a, fa, b, fb, d)
if isstruct(a) && isfield(a,fa) && ~isempty(a.(fa)); v = a.(fa);
elseif isstruct(b) && isfield(b,fb) && ~isempty(b.(fb)); v = b.(fb);
else; v = d; end
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s,f) && ~isempty(s.(f)); v = s.(f); else; v = d; end
end

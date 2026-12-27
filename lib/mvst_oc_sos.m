function res = mvst_oc_sos(sys, cost, dwell, opts)
%MVST_OC_SOS  Storage inequalities for single-mode optimal control.
%  In continuous time maximize trace(P X0) subject to C_Z(P) >= 0,
%
%     C_Z(P) = [ (C_Z)_1  (C_Z)_2 ;  (C_Z)_2^*  (C_Z)_3 ] ,
%     (C_Z)_1 = He[A0^*P] + Q + sum_l Ac_l^*P Ac_l
%                 + sum_r lamf_r (Jf_r^*P Jf_r - P) ,
%     (C_Z)_2 = P B0 + S + sum_l Ac_l^*P Bc_l + sum_r lamf_r Jf_r^*P BJf_r ,
%     (C_Z)_3 = R + sum_l Bc_l^*P Bc_l + sum_r lamf_r BJf_r^*P BJf_r ,
%
%  In discrete time let F_0 = [A0 B0], F_l = [Ac_l Bc_l] and use
%
%     [Q-P S; S' R] + sum_{l=0}^q F_l' P F_l >= 0.
%
%  The noise variables are centered, uncorrelated, and of unit variance,
%  independent of the past. Both problems exclude additive forcing.
%  The mode field W is reserved for average cost. Scheduled resets
%  are unsupported. A missing Ac or Bc denotes zero channels paired
%  with the supplied coefficients.
%  A feasible stabilizing Riccati solution with positive definite input
%  block is the greatest feasible P. Positive definite X0 then selects it
%  uniquely. Check stability and the residual before using the feedback,
%  especially if X0 is singular. The solver status alone is insufficient.
%
%  RES = MVST_OC_SOS(SYS) uses zero cross-cost, R = I, X0 = I, Q = 0 unless the
%  input carries its own cost data.  RES = MVST_OC_SOS(SYS,COST,DWELL,OPTS).
%
%  SYS  (rich, or a THIN MVST_MODE struct routed through MVST_TORICH):
%    .A0  n x n         flow drift            (thin .A)
%    .B0  n x m         flow control input    (thin .B)
%    .Ac  n x n x q     flow state-multiplicative (Brownian/GBM) channels
%    .Bc  n x m x q     input-multiplicative channels (paired with Ac)
%    .Jf  n x n x pf    SPONTANEOUS (Poisson) jump maps
%    .lamf 1 x pf       Poisson rates (paired with Jf)
%    .BJf n x m x pf    spontaneous-jump input selectors (paired with Jf)
%  A thin mode built by MVST_MODE carries the cost blocks (.Q/.R/.S/.X0); they
%  are used when COST is omitted or empty.
%
%  COST  (struct; each field falls back to the SYS field, then to a default):
%    .Q   n x n   state cost               (default 0)
%    .R   m x m   control cost             (default I)
%    .S   n x m   cross cost               (default 0)
%    .X0  n x n   initial second moment    (default I); objective weight <P,X0>
%
%  DWELL  (struct; .type default 'arbitrary'):
%    'arbitrary' = continuous-time infinite-horizon dual LMI, C_Z(P) >= 0 with
%                  a constant certificate P (the GBM / Poisson class; the
%                  Poisson jumps live in the flow through Jf/lamf/BJf);
%    'discrete'  = discrete-time storage inequality with the
%                  transition A0, input B0, noise Ac/Bc. No extra jump data.
%
%  OPTS  (struct or MVST.OPTIONS, optional; normalized by MVST_OPTS):
%    .solver  SDP backend 'sedumi' (default) | 'sdpt3' | 'mosek' (errors
%             'mvst:opts:solverMissing' if absent),  .fid  verbosity (default 0)
%    .psd     also impose P >= 0 (default false)
%
%  Optimality concerns stabilizing controls under the assumptions of
%  the problem. A successful numerical solve alone does not establish it.
%  If the solver returns an unacceptable status or no usable solution,
%  P and K are empty and the costs are NaN.
%  RES:
%    .P     n x n   computed certificate
%    .K     m x n   recovered feedback gain
%    .cost  struct  .primal  = <P,X0>                        (weighted value)
%                   .dual    = trace([Q S;S' R] Z^star), Z^star=[I;K]Xocc[I;K]'
%                              the moment (complementary-slackness) dual cost
%                   .slackres= ||C_Z(P^star)[I;K^star]||_F   (compl. slackness)
%    .feas  solver status and availability of decision values
%    .M     the KYP / Schur matrix C_Z(P^star)
%    .Theta the (C_Z)_3 block ;  .hist  solver information
%
%  See also MVST_OC_SOS_MODES (coupled Markov-jump), MVST_CARE_CT,
%  MVST_CARE_CT_POISSON, MVST_STABZ_SOS, MVST_DISS_SOS.

if nargin < 2; cost  = []; end
if nargin < 3 || isempty(dwell); dwell = struct('type','arbitrary'); end
if nargin < 4; opts  = struct(); end
if ~isfield(dwell,'type') || isempty(dwell.type); dwell.type = 'arbitrary'; end
if isfield(sys,'modes') || ndims(getf(sys,'A0',[])) > 2
    error('mvst:oc_sos:input','Use mvst_oc_sos_modes for a system of modes.');
end
switch dwell.type
    case 'discrete'
        unsupported = {'J','BJ','Jf','BJf','lamf'};
    case 'arbitrary'
        unsupported = {'J','BJ'};
    otherwise
        error('mvst:oc_sos:type','Expected arbitrary or discrete.');
end
for field = unsupported
    if ~isempty(getf(sys,field{1},[]))
        error('mvst:oc_sos:jumps','Unsupported reset field %s.',field{1});
    end
end
opts = mvst_opts(opts);

raw = sys;
if ~isfield(sys,'A0'); sys = mvst_torich(sys); end
n = size(sys.A0,1);
if ~isfield(sys,'B0') || isempty(sys.B0); sys.B0 = zeros(n,0); end
m = size(sys.B0,2);
sys = fill_defaults(sys, n, m);
cst = extract_cost(cost, raw, n, m);

% -------- indeterminates z = [x;u] and the constant certificate P ----------
V = mpvar('z', [n+m, 1]);
prog = sosprogram(V);
[prog, P] = sospolymatrixvar(prog, monomials(V,0), [n n], 'symmetric');

% -------- dual LMI: max <P,X0> s.t. C_Z(P) >= 0 (Schur / KYP form) ----------
M = oc_kyp(P, sys, cst, zeros(n), dwell.type);
prog = sosineq(prog, V.'*M*V);                 % [x;u]^* C_Z(P) [x;u] in Sigma
if getf(opts,'psd',false)
    prog = sosineq(prog, V(1:n).'*P*V(1:n));
end
prog = sossetobj(prog, -trace(cst.X0*P));       % maximize <P,X0>

o = mvst_sosopts(opts);
o.params.fid = getf(opts,'fid',0);
[prog, info] = mvst_sossolve(prog, o);
if ~mvst_sos_solution_available(prog,info)
    res.feas=false; res.hist=info; res.P=[]; res.K=[];
    res.M=[]; res.Theta=[];
    res.cost=struct('primal',NaN,'dual',NaN,'slackres',NaN);
    return
end


P = double(sosgetsol(prog, P)); P = (P + P.')/2;
[M, K, Theta] = oc_kyp(P, sys, cst, zeros(n), dwell.type);

res.P     = P;
res.K     = K;
res.cost  = dual_cost(P, K, M, sys, cst, dwell.type);
res.feas  = true;
res.M     = M;
res.Theta = Theta;
res.hist  = info;
end

% =========================================================================
function [M, K, Theta] = oc_kyp(P, sys, cst, coup, type)
%OC_KYP  The augmented KYP / Schur matrix C_Z(P) = [acc S'; S Theta] of the
%  I-GRE, with the Markov-coupling term COUP added to the (1,1)
%  block (COUP = sum_j pi_ij P_j for the coupled solver; 0 in the single case).
%  TYPE 'arbitrary' -> continuous-time C_Z; 'discrete' -> discrete-time D_Z.
q = size(sys.Ac,3);  pf = size(sys.Jf,3);
if strcmp(type,'discrete')
    Theta = cst.R + sys.B0.'*P*sys.B0;
    S = sys.B0.'*P*sys.A0 + cst.S.';
    acc   = sys.A0.'*P*sys.A0 - P + cst.Q + coup;
    for l = 1:q
        Ac = sys.Ac(:,:,l); Bc = sys.Bc(:,:,l);
        Theta = Theta + Bc.'*P*Bc;  S = S + Bc.'*P*Ac;  acc = acc + Ac.'*P*Ac;
    end
else                                % 'arbitrary' (continuous-time)
    Theta = cst.R;                 S = sys.B0.'*P + cst.S.';
    acc   = sys.A0.'*P + P*sys.A0 + cst.Q + coup;
    for l = 1:q
        Ac = sys.Ac(:,:,l); Bc = sys.Bc(:,:,l);
        Theta = Theta + Bc.'*P*Bc;  S = S + Bc.'*P*Ac;      acc = acc + Ac.'*P*Ac;
    end
    for r = 1:pf                     % spontaneous (Poisson) jumps
        Jf = sys.Jf(:,:,r); BJf = sys.BJf(:,:,r); lr = sys.lamf(r);
        acc   = acc   + lr*(Jf.'*P*Jf - P);
        S     = S     + lr*(BJf.'*P*Jf);
        Theta = Theta + lr*(BJf.'*P*BJf);
    end
end
Theta = (Theta + Theta.')/2;
M = [acc, S.'; S, Theta];  M = (M + M.')/2;
K = [];
if nargout >= 2; K = -(Theta \ S); end   % numeric P only (recovery), not pvar
end

% =========================================================================
function cost = dual_cost(P, K, M, sys, cst, type)
%DUAL_COST  Primal value <P,X0> and the dual moment cost trace([Q S;S' R] Z^*)
%  with Z^* = [I;K] Xocc [I;K]^* supported on u = K x (complementary slackness).
%  Xocc is the mean-square occupation second moment: the closed-loop generator
%  of the (jump-)diffusion applied to the second moment, solved as a (discrete
%  or continuous) generalized Lyapunov equation.
n = size(P,1);
q = size(sys.Ac,3);  pf = size(sys.Jf,3);
Acl = sys.A0 + sys.B0*K;
if strcmp(type,'discrete')
    Lyap = kron(Acl, Acl) - eye(n*n);
    for l = 1:q
        Accl = sys.Ac(:,:,l) + sys.Bc(:,:,l)*K;  Lyap = Lyap + kron(Accl, Accl);
    end
else
    Lyap = kron(eye(n), Acl) + kron(Acl, eye(n));      % vec(Acl X + X Acl')
    for l = 1:q
        Accl = sys.Ac(:,:,l) + sys.Bc(:,:,l)*K;  Lyap = Lyap + kron(Accl, Accl);
    end
    for r = 1:pf
        Jcl = sys.Jf(:,:,r) + sys.BJf(:,:,r)*K;
        Lyap = Lyap + sys.lamf(r)*(kron(Jcl, Jcl) - eye(n*n));
    end
end
xocc = -Lyap \ cst.X0(:);  Xocc = reshape(xocc, n, n);  Xocc = (Xocc + Xocc.')/2;
QSR = [cst.Q, cst.S; cst.S.', cst.R];
Z   = [eye(n); K]*Xocc*[eye(n); K].';
cost.primal   = trace(cst.X0*P);
cost.dual     = trace(QSR*Z);
cost.slackres = norm(M*[eye(n); K], 'fro');    % C_Z(P^*)[I;K] = 0
end

% =========================================================================
function cst = extract_cost(cost, raw, n, m)
%EXTRACT_COST  Cost blocks from COST, falling back to the SYS fields, then to
%  Q = 0, R = I, S = 0, X0 = I.
cst.Q  = pick(cost,'Q',  raw,'Q',  zeros(n));
cst.R  = pick(cost,'R',  raw,'R',  eye(m));
cst.S  = pick(cost,'S',  raw,'S',  zeros(n,m));
cst.X0 = pick(cost,'X0', raw,'X0', eye(n));
cst.Q  = (cst.Q  + cst.Q.') /2;
cst.R  = (cst.R  + cst.R.') /2;
cst.X0 = (cst.X0 + cst.X0.')/2;
end

function v = pick(a, fa, b, fb, d)
if isstruct(a) && isfield(a,fa) && ~isempty(a.(fa)); v = a.(fa);
elseif isstruct(b) && isfield(b,fb) && ~isempty(b.(fb)); v = b.(fb);
else; v = d; end
end

function sys = fill_defaults(sys, n, m)
sys.Ac = getf(sys,'Ac',zeros(n,n,0));
sys.Bc = getf(sys,'Bc',zeros(n,m,0));
if isempty(sys.Ac)
    sys.Ac = zeros(n,n,size(sys.Bc,3));
elseif isempty(sys.Bc)
    sys.Bc = zeros(n,m,size(sys.Ac,3));
elseif size(sys.Bc,3) ~= size(sys.Ac,3)
    error('mvst:oc_sos:noise','Ac and Bc must have equal channel counts.');
end
sys.Jf = getf(sys,'Jf',zeros(n,n,0));
pf = size(sys.Jf,3);
sys.BJf = getf(sys,'BJf',zeros(n,m,pf));
sys.lamf = getf(sys,'lamf',ones(1,pf));
if size(sys.BJf,3)~=pf || ~isnumeric(sys.lamf) || ~isreal(sys.lamf) || ...
        numel(sys.lamf)~=pf || any(~isfinite(sys.lamf(:))) || any(sys.lamf(:)<0)
    error('mvst:oc_sos:poisson','Give one nonnegative rate and one input block per reset.');
end
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s,f) && ~isempty(s.(f)); v = s.(f); else; v = d; end
end

function ex_stabz_poissample()
%EX_STABZ_POISSAMPLE  Sampled-data system with Poissonian sampling: mean-square
%  stabilization of the plant in ex:stab:poissample.
%  The plant with multiplicative noise
%     dx = (A x + B u) dt + Ac x dW1,   u = K x(t_k) held on [t_k,t_{k+1}),
%  is sampled at the arrivals of a Poisson process of rate lam.
%  The state is extended to z = col(x,u). The flow holds the input
%  (Atil = [A B; 0 0], Actil = [Ac 0; 0 0]) and the sample refreshes it through
%  the non-invertible map Jtil = [I 0; K 0].  Averaging over the Poisson
%  sampling sends the refresh into the flow, giving the rate-weighted lifted
%  operator F(Z) = He(Atil Z) + Actil Z Actil' + lam (Jtil Z Jtil' - Z).
%  The restriction U = [K 0]Y is bilinear in K and Y. We first design
%  K for the continuous-time plant using mvst_stabz_sos. We then verify
%  that the spectral abscissa of the augmented operator is negative.
%  The paths use an Euler approximation with at most one refresh per
%  step, of probability lam*dt. The second moment is computed from F.

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..');
% requires mvst_setup (library and solvers on the path)
mvst_latexdefaults(); gc = mvst_gemcolors();
figdir = mvst_figdir();

n = 2; m = 1;
A = [0 1; 0 0]; B = [0; 1]; Ac = 0.2*eye(n); lam = 8.0;   % master double integrator (eq poissample data)

rc = mvst_stabz_sos(struct('A0',A,'B0',B,'Ac',Ac), struct('type','arbitrary'));
assert(rc.feas,'No verified gain returned (%s).',rc.status);
Kc = rc.Kfun(0);                               % continuous design (flow SOS)
[absOpen,   Mo] = poisop(A, B, Ac, zeros(m,n), lam, n, m);   % open loop: Jtil=[I 0;0 0]
[absClosed, Mc] = poisop(A, B, Ac, Kc,          lam, n, m);
assert(isfinite(absClosed) && absClosed < 0,'Check closed-loop stability.');

% ------------------- sample paths (random Poisson sampling) -----------------
T = 4; dt = 2e-3; nreal = 16; x0 = [1; -1];
[t, Xo, ~ ] = sim_poisson(A, B, Ac, zeros(m,n), lam, x0, T, dt, nreal, 31);
[~, Xc, Uc] = sim_poisson(A, B, Ac, Kc,          lam, x0, T, dt, nreal, 31);

% ------------------- covariance trace (exact rate-weighted operator) --------
n2 = n + m;
[tc, trO] = poistr(Mo, T, n2, n);
[~,  trC] = poistr(Mc, T, n2, n);

mvst_stabfig(figdir, 'poissample', t, Xo, Xc, Uc, tc, trO, trC, false, gc);
mvst_stabtable(figdir, 'poissample');   %% generated summary-table row

w = mvst_texdata(fullfile(figdir,'data','ex_stabz_poissample.tex'));
w.num('StabzPoisOpen', absOpen); w.num('StabzPoisClosed', absClosed);
w.mat('StabzPoisK', Kc); w.num('StabzPoisLam', lam); w.close();
fprintf('Poisson-sampling stabilization: open abscissa %.4f, closed %.4f\n', absOpen, absClosed);
end

% ===========================================================================
function [ab, M] = poisop(A, B, Ac, K, lam, n, m)
% Augmented rate-weighted lifted flow operator on z = col(x,u):
%   F(Z) = He(Atil Z) + Actil Z Actil' + lam (Jtil Z Jtil' - Z).
Atil  = [A B; zeros(m,n) zeros(m)];
Actil = [Ac zeros(n,m); zeros(m,n) zeros(m)];
Jtil  = [eye(n) zeros(n,m); K zeros(m)];
M  = mvst_liftsym(Atil, {Actil, sqrt(lam)*Jtil}) - lam*eye(size(mvst_svecbasis(n+m),2));
ab = max(real(eig(M)));
end

function [t, tr] = poistr(M, T, n2, n)
% Trace of the x-block of the augmented second moment propagated exactly by
% the linear rate-weighted operator M: Z(t) = expm(t M) Z0, Z0 = diag(I_n,0).
Ud = mvst_svecbasis(n2); Z0 = zeros(n2); Z0(1:n,1:n) = eye(n);
s0 = Ud'*reshape(Z0,[],1); t = linspace(0,T,300); tr = zeros(size(t));
for k = 1:numel(t)
    Z = reshape(Ud*(expm(t(k)*M)*s0), n2, n2);
    tr(k) = trace(Z(1:n,1:n));
end
end

function [t, X, U] = sim_poisson(A, B, Ac, K, lam, x0, T, dt, nreal, seed)
% Hold u during each Euler step and refresh it with probability lam*dt.
rng(seed); n = numel(x0); m = size(K,1); nt = round(T/dt)+1; t = (0:nt-1)*dt;
X = zeros(n,nt,nreal); U = zeros(m,nt,nreal);
for r = 1:nreal
    x = x0; u = zeros(m,1);
    for k = 1:nt
        X(:,k,r) = x; U(:,k,r) = u;
        if k < nt
            x = x + (A*x + B*u)*dt + (Ac*x)*(sqrt(dt)*randn);
            if rand < lam*dt; u = K*x; end     % Bernoulli approximation of the refresh
        end
    end
end
end

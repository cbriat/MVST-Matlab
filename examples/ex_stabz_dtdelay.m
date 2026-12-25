function ex_stabz_dtdelay()
%EX_STABZ_DTDELAY  Discrete-time stochastic system with delay: mean-square
%  state-feedback stabilization.  Synthesis mirror of ex:stab:dtdelay.
%     x(k+1) = A0 x(k) + B0 u(k) + nu(k) A1 x(k-tau),   u = K x.
%  The gain computed at zero delay stabilizes every fixed delay in this
%  example. The second-moment convergence rate depends on the delay.
%  Report both the zero-delay and delayed spectra at full gain precision.

% requires mvst_setup (library and solvers on the path)
mvst_latexdefaults(); gc = mvst_gemcolors();
figdir = mvst_figdir();

n = 2; m = 1;
A0 = [1.1 0.3; 0 1.05]; B0 = [0; 1]; A1 = 0.25*eye(n); tau = 3;

radOpen  = max(abs(eig(mvst_liftsym(zeros(n), {A0, A1}))));
sys = struct('A0', A0, 'B0', B0, 'Ac', A1);
res = mvst_stabz_sos(sys, struct('type','discrete'));
assert(res.feas && isfinite(res.slack),'Synthesis failed at zero delay.');
K = res.Kfun(0);
assert(all(isfinite(K(:))),'Invalid gain at zero delay.');
radClosed = max(abs(eig(mvst_liftsym(zeros(n), {A0+B0*K, A1}))));

% The augmented recursion acts on X(k), ..., X(k-tau).
radOpenTau = delayed_radius(A0,A1,tau,radOpen);
radClosedTau = delayed_radius(A0+B0*K,A1,tau,radClosed);
assert(radClosed<1 && radClosedTau<1,'Check the two closed-loop radii.');

Nstep = 18; nreal = 16; x0 = [1; -1]; kk = 0:Nstep;
[Xo, ~ ] = sim_dtdelay(A0, B0, A1, zeros(m,n), tau, x0, Nstep, nreal, 41);
[Xc, Uc] = sim_dtdelay(A0, B0, A1, K,          tau, x0, Nstep, nreal, 41);

trO = covtr_dtdelay(A0,        A1, tau, Nstep, eye(n));
trC = covtr_dtdelay(A0+B0*K,   A1, tau, Nstep, eye(n));

mvst_stabfig(figdir, 'dtdelay', kk, Xo, Xc, Uc, kk, trO, trC, true, gc);
mvst_stabtable(figdir, 'dtdelay');   %% generated summary-table row

w = mvst_texdata(fullfile(figdir,'data','ex_stabz_dtdelay.tex'));
w.num('StabzDtdOpen', radOpen); w.num('StabzDtdClosed', radClosed);
w.mat('StabzDtdK', K);
w.num('StabzDtdOpenTau',radOpenTau); w.num('StabzDtdClosedTau',radClosedTau);
w.close();
fprintf('DT second moment, K = [%.16g %.16g]\n',K);
fprintf('tau = 0, open and closed spectral radii %.12f %.12f\n',radOpen,radClosed);
fprintf('tau = %d, open and closed spectral radii %.12f %.12f\n',tau,radOpenTau,radClosedTau);
end

function r = delayed_radius(D,A1,tau,r0)
c = A1(1,1);
assert(isequal(A1,c*eye(size(D))) && tau>=0 && tau==fix(tau), ...
    'Expected scalar diffusion and a nonnegative integer delay.');
M = mvst_liftsym(zeros(size(D)),{D});
N = size(M,1);
L = zeros(N*(tau+1));
L(1:N,1:N) = M;
L(1:N,end-N+1:end) = L(1:N,end-N+1:end)+c^2*eye(N);
if tau>0
    L(N+1:end,1:N*tau) = eye(N*tau);
end
r = max(abs(eig(L)));
% Check the dominant root independently using the plant eigenvalues.
g = max(abs(eig(D)))^2;
assert(abs(r0-(g+c^2))<1e-10,'Check the lift at zero delay.');
assert(isfinite(r) && abs(r^tau*(r-g)-c^2)<1e-10,'Check the delayed radius.');
end

% ===========================================================================
function [X, U] = sim_dtdelay(A0, B0, A1, K, tau, x0, Nstep, nreal, seed)
rng(seed); n = numel(x0); m = size(K,1); Acl = A0 + B0*K;
X = zeros(n,Nstep+1,nreal); U = zeros(m,Nstep+1,nreal);
for r = 1:nreal
    buf = repmat(x0,1,tau+1); x = x0;
    for j = 1:Nstep+1
        X(:,j,r) = x; U(:,j,r) = K*x;
        if j <= Nstep
            xd = buf(:,1); nu = randn;
            x = Acl*x + nu*(A1*xd);
            buf = [buf(:,2:end), x];      %#ok<AGROW>
        end
    end
end
end

function tr = covtr_dtdelay(Acl, A1, tau, Nstep, X0)
n = size(X0,1); Xb = repmat(X0(:),1,tau+1); X = X0; tr = zeros(1,Nstep+1);
for j = 1:Nstep+1
    tr(j) = trace(X);
    if j <= Nstep
        Xd = reshape(Xb(:,1), n, n);
        X = Acl*X*Acl.' + A1*Xd*A1.'; X = (X+X.')/2;
        Xb = [Xb(:,2:end), X(:)];         %#ok<AGROW>
    end
end
end

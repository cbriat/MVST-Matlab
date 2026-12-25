function ex_stabz_delay()
%EX_STABZ_DELAY  Delayed diffusion: mean-square state-feedback stabilization.
%  Synthesis mirror of the analysis example ex:stab:delay.
%     dx = (A0 x + B0 u) dt + A1 x(t-h) dW1,   u = K x.
%  The gain computed at zero delay stabilizes every fixed delay in this
%  example. The second-moment convergence rate depends on the delay.
%  Report both the zero-delay and delayed spectra at full gain precision.

% requires mvst_setup (library and solvers on the path)
mvst_latexdefaults(); gc = mvst_gemcolors();
figdir = mvst_figdir();

n = 2; m = 1;
A0 = [0 1; 2 0.1]; B0 = [0; 1]; A1 = 0.3*eye(n); h = 0.4;

Mopen   = mvst_liftsym(A0, {A1});          % zero-delay lifted operator
absOpen = max(real(eig(Mopen)));
sys = struct('A0', A0, 'B0', B0, 'Ac', A1);
res = mvst_stabz_sos(sys, struct('type','arbitrary'));
assert(res.feas && isfinite(res.slack),'Synthesis failed at zero delay.');
K = res.Kfun(0);
assert(all(isfinite(K(:))),'Invalid gain at zero delay.');
Mcl       = mvst_liftsym(A0 + B0*K, {A1});
absClosed = max(real(eig(Mcl)));

% A1 = c*I. The dominant root satisfies r = 2*alpha(D)+c^2*exp(-h*r).
% For any other characteristic root, taking real parts gives an upper
% bound by this root because r-c^2*exp(-h*r) is strictly increasing.
absOpenH = delayed_abscissa(A0,A1,h,absOpen);
absClosedH = delayed_abscissa(A0+B0*K,A1,h,absClosed);
assert(absClosed<0 && absClosedH<0,'Check the two closed-loop abscissae.');

% ------------------- sample paths (delayed Euler + history buffer) ----------
T = 4; dt = 2e-3; nreal = 16; x0 = [1; -1];
[t, Xo, ~ ] = sim_delay(A0, B0, A1, zeros(m,n), h, x0, T, dt, nreal, 7);
[~, Xc, Uc] = sim_delay(A0, B0, A1, K,          h, x0, T, dt, nreal, 7);

% ------------------- covariance trace (delayed 2nd-moment ODE) --------------
tc = linspace(0,T,300);
trO = covtr_delay(A0,          A1, h, tc, eye(n));
trC = covtr_delay(A0 + B0*K,   A1, h, tc, eye(n));

mvst_stabfig(figdir, 'delay', t, Xo, Xc, Uc, tc, trO, trC, false, gc);
mvst_stabtable(figdir, 'delay');   %% generated summary-table row

w = mvst_texdata(fullfile(figdir,'data','ex_stabz_delay.tex'));
w.num('StabzDelayOpen', absOpen); w.num('StabzDelayClosed', absClosed);
w.mat('StabzDelayK', K);
w.num('StabzDelayOpenH',absOpenH); w.num('StabzDelayClosedH',absClosedH);
w.close();
fprintf('CT second moment, K = [%.16g %.16g]\n',K);
fprintf('h = 0, open and closed spectral abscissae %.12f %.12f\n',absOpen,absClosed);
fprintf('h = %g, open and closed spectral abscissae %.12f %.12f\n',h,absOpenH,absClosedH);
end

function r = delayed_abscissa(D,A1,h,r0)
c = A1(1,1);
assert(isequal(A1,c*eye(size(D))) && h>=0,'Expected scalar diffusion and a nonnegative delay.');
g = 2*max(real(eig(D)));
assert(abs(r0-(g+c^2))<1e-10,'Check the lift at zero delay.');
f = @(x) x-g-c^2*exp(-h*x);
if h==0 || c==0
    r = g+c^2;
else
    r = fzero(f,[g,max(0,g+c^2)]);
end
assert(isfinite(r) && abs(f(r))<1e-10,'Check the characteristic root.');
end

% ===========================================================================
function [t, X, U] = sim_delay(A0, B0, A1, K, h, x0, T, dt, nreal, seed)
rng(seed); n = numel(x0); m = size(K,1);
nt = round(T/dt)+1; t = (0:nt-1)*dt; hd = round(h/dt); Acl = A0 + B0*K;
X = zeros(n,nt,nreal); U = zeros(m,nt,nreal);
for r = 1:nreal
    x = x0; hist = repmat(x0,1,hd+1);       % history for x(t-h)
    for k = 1:nt
        X(:,k,r) = x; U(:,k,r) = K*x;
        if k < nt
            xd = hist(:,1);                 % delayed state
            x = x + Acl*x*dt + (A1*xd)*(sqrt(dt)*randn);
            hist = [hist(:,2:end), x];       %#ok<AGROW>
        end
    end
end
end

function tr = covtr_delay(Acl, A1, h, tc, X0)
% Euler on dX/dt = He(Acl X) + A1 X(t-h) A1', X(s)=X0 for s<=0.
n = size(X0,1); dt = 5e-4; T = tc(end); nt = round(T/dt)+1; hd = round(h/dt);
Xh = repmat(X0(:),1,hd+1); X = X0; tt = (0:nt-1)*dt; trr = zeros(1,nt);
for k = 1:nt
    trr(k) = trace(X);
    if k < nt
        Xd = reshape(Xh(:,1), n, n);
        dX = Acl*X + X*Acl.' + A1*Xd*A1.';
        X = X + dX*dt; X = (X+X.')/2;
        Xh = [Xh(:,2:end), X(:)];            %#ok<AGROW>
    end
end
tr = interp1(tt, trr, tc, 'linear', 'extrap');
end

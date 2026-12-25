function out = mvst_game_sd_held(A, Bu, Bw, Q, Ru, gam, Tp, Dwc, Nmax, tol)
%MVST_GAME_SD_HELD  Periodic HJI-GRE of the held-input sampled-data game.
%   OUT = MVST_GAME_SD_HELD(A,BU,BW,Q,RU,GAM,TP,DWC,NMAX,TOL) solves, by
%   backward iteration over sampling periods from a zero terminal value, the
%   periodic HJI Riccati equation with complete sampling periods and a
%   decision at the initial sample. The terminal sample is excluded.
%     dx = (A x + Bu u + Bw w)dt + Dwc w dW,  du = 0   on (t_k, t_k + TP),
%     x(t_k^+) = x(t_k),  u(t_k^+) = u_d(k)              at t_k = t_0 + k TP,
%
%   with running cost x'Qx + u'Ru u - GAM^2 |w|^2 and no cost at the samples.
%   On the flow the state is chi = (x,u); the Isaacs block is the maximizer
%   block alone (u is a state on the flow), so the flow Riccati eliminates w
%   only (backward in tau, with P(TP^-) given):
%
%     dP/dtau + Abar'P + P Abar + Qbar + P Bwbar Theta^{-1} Bwbar' P = 0,
%     Theta = GAM^2 I - Dwbar' P Dwbar,
%     Abar = [A Bu; 0 0], Bwbar = [Bw; 0], Dwbar = [Dwc; 0], Qbar = blkdiag(Q,Ru).
%
%   At each sample the Isaacs jump block is the minimizer block alone, and the
%   jump condition (Schur step over u_d) reads
%
%     P(TP^-) = blkdiag( Pxx - Pxu Puu^{-1} Pux , 0 ),   P = P(0^+).
%
%   Riccati gains: u_d = Ku x(t_k) and w = Kw(tau) chi.
%   Convergence and joint stability do not establish a saddle.
%
%   DWC may be empty (no diffusion). TOL (default 1e-10) bounds the
%   relative change in the plant block and the estimated relative
%   correction to the periodic solution in scaled coordinates.
%   NMAX (default 5000) limits the number of periods. The numerical
%   margin for Theta/gam^2 is the square root of the ODE relative tolerance.
%   OUT fields:
%     ok      numerical convergence, positive pivots and both stability tests
%     reason  'converged' | 'escape' | 'isaacs_flow' | 'isaacs_jump' |
%             'blowup' | 'maxiter' | 'verification'
%     N       number of periods iterated, excluding the final check
%     Shist   pre-sample iterates in the original coordinates
%   On success:
%     S       pre-sample value after the extra period
%     Pplus   P(0^+), Pminus = P(TP^-)
%     Ku      sample gain, Kw0 = Kw(0^+)
%     thetaMin minimum eigenvalue of Theta at the final integration nodes
%     jumpRes norm of the change in S over the extra period
%     controlRadius state transition radius with w = 0
%     jointRadius second-moment radius with both Riccati gains
%     correction relative linearized correction in scaled coordinates
%
%   See also MVST_GAME_GAMMA_SD_HELD, MVST_GAME_DRE_CT.
if nargin < 8; Dwc = []; end
if nargin < 9 || isempty(Nmax); Nmax = 5000; end
if nargin < 10 || isempty(tol); tol = 1e-10; end
n = size(A,1); mu = size(Bu,2); mw = size(Bw,2); N3 = n + mu;
if isempty(Dwc); Dwc = zeros(n,mw); end
validateattributes(Tp,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(gam,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(Nmax,{'numeric'},{'real','scalar','finite','positive','integer'});
validateattributes(tol,{'numeric'},{'real','scalar','finite','positive','<',1});
for data = {A,Bu,Bw,Q,Ru,Dwc}
    validateattributes(data{1},{'numeric'},{'real','finite','nonempty','2d'});
end
if ~isequal(size(A),[n n],size(Q)) || size(Bu,1)~=n || size(Bw,1)~=n || ...
        ~isequal(size(Dwc),[n mw]) || ~isequal(size(Ru),[mu mu]) || ...
        ~issymmetric(Q) || ~issymmetric(Ru) || min(eig(Q)) < -100*eps(norm(Q)) || min(eig(Ru))<=0
    error('mvst:game_sd_held:data','Check dimensions and require Q >= 0 and Ru > 0.');
end
% Work in an orthonormal eigenbasis of Q. A rotation can hide an
% arbitrarily small positive weight if only the diagonal is scaled.
% Normalize the nonzero weights and use gam*w as disturbance.
if isdiag(Q)
    V = eye(n); q = diag(Q);
else
    [V,q] = eig(Q,'vector');
end
q = max(q,0);
sx = sqrt(q);
sx(sx==0) = max(sx);
if ~any(sx), sx(:) = 1; end
su = sqrt(diag(Ru));
C = sx.*V.';
T = blkdiag(C,diag(su));
Ab = [(V.'*A*V).*(sx./sx.') (V.'*Bu).*(sx./su.'); zeros(mu,N3)];
Bwb = [(V.'*Bw).*(sx/gam); zeros(mu,mw)];
Dwb = [(V.'*Dwc).*(sx/gam); zeros(mu,mw)];
Qb = blkdiag(diag(double(q>0)),Ru./(su*su.'));
if any(~isfinite([Ab(:);Bwb(:);Dwb(:);Qb(:)]))
    error('mvst:game_sd_held:scale','Data outside the numerical range after scaling.');
end
cap = 1e8*max(1,Tp*norm(Qb,'fro'));
rtol = max(100*eps,min(1e-10,tol/10));
% Stop near a singular flow pivot before the right-hand side diverges.
margin = sqrt(rtol);
opts = odeset('RelTol',rtol,'AbsTol',rtol*min(Tp,1)/100, ...
    'Refine',1,'OutputFcn',@(t,p,flag) stopflow(p,flag,cap,Dwb,margin));
Pm = zeros(N3);
Shist = zeros(n,n,0);
out.ok = false; out.reason = 'maxiter';
verify = false; nextCheck = 2;
for k = 1:Nmax+1
    if k>Nmax && ~verify, break; end
    if min(eig(eye(mw)-Dwb.'*Pm*Dwb))<=margin
        out.reason = 'isaacs_flow'; break
    end
    sol = ode45(@(s,p) rhs(p,Ab,Bwb,Dwb,Qb,N3,mw),[0 Tp],Pm(:),opts);
    if any(~isfinite(sol.y(:)))
        out.reason = 'escape'; break
    end
    Pp = reshape(sol.y(:,end),N3,N3); Pp = (Pp+Pp.')/2;
    if min(eig(eye(mw)-Dwb.'*Pp*Dwb))<=margin
        out.reason = 'isaacs_flow'; break
    end
    if sol.x(end)~=Tp || norm(Pp,'fro')>=cap
        out.reason = 'escape'; break
    end
    Puu = Pp(n+1:end,n+1:end);
    [~,pc] = chol(Puu);
    if pc~=0, out.reason = 'isaacs_jump'; break; end
    U = -(Puu\Pp(n+1:end,1:n));
    S = Pp(1:n,1:n) + Pp(1:n,n+1:end)*U;
    S = (S+S.')/2;
    if norm(S)>cap, out.reason = 'blowup'; break; end
    change = S-Pm(1:n,1:n);
    small = relativeChange(change,S)<=tol;
    if verify && small
        % Check the final arc and the period map before accepting a level.
        th = inf;
        for i = 1:numel(sol.x)
            Pi = reshape(sol.y(:,i),N3,N3);
            th = min(th,min(eig(eye(mw)-Dwb.'*Pi*Dwb)));
        end
        if th<=margin, out.reason = 'isaacs_flow'; break; end
        H = [eye(n); U];
        F = expm(Ab*Tp)*H;
        control = max(abs(eig(F(1:n,:))));
        if control>=1-100*eps || min(eig(S)) < -tol*norm(S)
            out.reason = 'verification'; break
        end
        M = momentAdjoint(sol,Ab,Bwb,Dwb,H,rtol);
        if isempty(M), out.reason = 'verification'; break; end
        rho = max(abs(eig(M)));
        L = eye(n*n)-M;
        if rho>=1-100*eps || rcond(L)<=100*eps
            out.reason = 'verification'; break
        end
        % A small change can be misleading close to a unit multiplier.
        delta = reshape(L\change(:),n,n);
        corr = relativeChange(delta,S);
        if corr<=tol
            out.ok = true; out.reason = 'converged';
            out.S = C.'*S*C;
            out.Pplus = T.'*Pp*T; out.Pminus = T.'*Pm*T;
            out.jumpRes = norm(C.'*change*C);
            out.Ku = (U*C)./su;
            out.Kw0 = ((eye(mw)-Dwb.'*Pp*Dwb)\(Bwb.'*Pp))*T/gam;
            out.thetaMin = gam^2*th;
            out.controlRadius = control; out.jointRadius = rho;
            out.correction = corr;
            out.tau = Tp-sol.x.';
            out.Ptau = sol.y.';
            for j = 1:numel(sol.x)
                P = T.'*reshape(sol.y(:,j),N3,N3)*T;
                out.Ptau(j,:) = P(:).';
            end
            break
        end
        % Continue from the extra iterate. Delay only the costly check.
        nextCheck = min(Nmax,k+ceil(1/max(1-rho,eps)));
    end
    if k>Nmax, break; end
    Shist(:,:,k) = C.'*S*C; %#ok<AGROW>
    verify = k>=nextCheck && small;
    Pm = blkdiag(S,zeros(mu));
end
out.N = size(Shist,3); out.Shist = Shist;
end

function r = relativeChange(E,S)
% Compare entries on the scale of their two diagonal weights.
% A zero diagonal of a positive semidefinite matrix gives a zero row.
a = sqrt(abs(diag(S)));
W = a*a.';
if any(E(W==0)~=0)
    r = inf;
else
    W(W==0) = 1;
    r = norm(E./W);
end
end

function M = momentAdjoint(sol,A,B,D,H,rtol)
% Propagate the adjoint of the joint second-moment equation in backward
% time. The terminal perturbation has only a plant block. At the sample
% take the congruence by H, including the minimizing gain.
m = size(A,1); n = size(H,2);
J = eye(m,n);
Y = kron(J,J);
opts = odeset('RelTol',rtol,'AbsTol',rtol/100);
[s,Z] = ode45(@(s,z) adjoint(s,z,sol,A,B,D,m,n),[0 sol.x(end)],Y(:),opts);
M = [];
if s(end)==sol.x(end) && all(isfinite(Z(end,:)))
    M = kron(H,H).'*reshape(Z(end,:),m*m,n*n);
end
end

function dz = adjoint(s,z,sol,A,B,D,m,n)
P = reshape(deval(sol,s),m,m);
T = eye(size(D,2))-D.'*P*D;
[~,pc] = chol(T);
if pc~=0, dz = nan(size(z)); return; end
K = T\(B.'*P);
G = A+B*K; N = D*K;
Z = reshape(z,m,m,n*n);
for j = 1:n*n
    X = Z(:,:,j);
    Z(:,:,j) = G.'*X+X*G+N.'*X*N;
end
dz = Z(:);
end

function dp = rhs(p, Ab, Bwb, Dwb, Qb, N3, mw)
%RHS  dP/ds with s = TP - tau (backward timer): Abar'P + P Abar + Qbar + P Bw Theta^{-1} Bw' P.
P = reshape(p, N3, N3); P = (P+P.')/2;
Th = eye(mw) - Dwb.'*P*Dwb; Th = (Th+Th.')/2;
[~, pc] = chol(Th);
if pc ~= 0; dp = nan(N3*N3,1); return; end         % Isaacs fails on the flow
v = P*Bwb;
G = Ab.'*P + P*Ab + Qb + v*(Th\v.'); G = (G+G.')/2;
dp = G(:);
end

function stop = stopflow(p,flag,cap,D,margin)
% Check accepted integration steps. No event location is needed near a
% singular pivot, where interpolation of the crossing can be unreliable.
stop = false;
if ~isempty(flag), return; end
[m,n] = size(D);
P = reshape(p(:,end),m,m);
T = eye(n)-D.'*P*D;
stop = norm(P,'fro')>=cap || min(eig((T+T.')/2))<=margin;
end

function sol = ex_stabz_sd_sos(writeFiles)
%EX_STABZ_SD_SOS  SAMPLED-DATA STABILIZATION: design of the sampled state
%  feedback gain for a target sampling period, certified by the SOSTOOLS
%  matrix-SOS sampled-data analysis of ex_stab_sd_sos (Stabilization chapter).
%
%  Continuous plant  dx = A x dt + B u,  zero-order-hold feedback u(t)=K x(t_k),
%  augmented impulsive model  xi = [x; u_hold]:
%     flow      xidot = Atil xi,  Atil = [A B; 0 0],
%     sampling  xi+  = Jtil xi,   Jtil = [I 0; K 0].
%
%  Among nine choices of omega, take the largest for which the
%  degree-four matrix-SOS test succeeds at the target period. For each
%  gain, bisection also gives a candidate period. Round it down to three
%  decimals and repeat the test at this period with the printed gain.
%  Each test concerns one fixed period. No optimality is claimed.
%  The normalized timer is theta = tau/T, with multiplier theta(1-theta).
%  The flow and jump inequalities use a common slack. The solvers are
%  SOSTOOLS and SeDuMi.
%  sol = ex_stabz_sd_sos(false) returns the design without writing files.
if nargin == 0, writeFiles = true; end
% ---------------- system data ----------------
A = [0 1; 0 0.1];  B = [0;1];
Ttarget = 0.80;                          % target sampling period (design budget)
tol = 1e-6;
omegas = linspace(0.4, 2.4, 9);          % feedback-bandwidth family
fprintf('\n==== sampled-data STABILIZATION design (SOSTOOLS matrix-SOS certification) ====\n');
fprintf('A=[%g %g; %g %g]  B=[%g;%g]  target sampling period = %.2f\n', ...
    A(1,1),A(1,2),A(2,1),A(2,2),B(1),B(2),Ttarget);

% ---------------- fixed-period tests for each gain ----------------
periods = zeros(size(omegas));  Ks = zeros(numel(omegas),2);
targetSlack = zeros(size(omegas));  periodSlack = zeros(size(omegas));
Atil = [A B; zeros(1,3)];
for i = 1:numel(omegas)
    K = round(-place(A,B,[-omegas(i) -2*omegas(i)]),3);
    Ks(i,:) = K;
    Jtil = [eye(2) [0;0]; K 0];
    targetSlack(i) = slackval(Atil,Jtil,Ttarget);
    candidate = findperiod_sos(Atil,Jtil,tol);
    T = floor(1000*candidate)/1000;
    periodSlack(i) = slackval(Atil,Jtil,T);
    assert(isfinite(periodSlack(i)) && periodSlack(i) > tol && radius(Atil,K,T) < 1, ...
        'Check the sampling period and gain at the reported precision.');
    periods(i) = T;
    fprintf('  omega=%.2f  K=[%7.3f %7.3f]  feasible T=%.3f  target slack=%.6g\n', ...
        omegas(i), K(1), K(2), T, targetSlack(i));
end

iDes = find(isfinite(targetSlack) & targetSlack > tol,1,'last');
assert(~isempty(iDes),'No tested gain passed the target-period test.');
Kdes = Ks(iDes,:);  Tdes = periods(iDes);  omDes = omegas(iDes);
assert(radius(Atil,Kdes,Ttarget) < 1,'Check stability at the target period.');
fprintf('  design: omega=%.2f  K=[%.3f %.3f]  feasible T=%.3f  target T=%.2f\n', ...
    omDes, Kdes(1), Kdes(2), Tdes, Ttarget);
sol = struct('K',Kdes,'T',Tdes,'target',Ttarget,'omega',omDes, ...
    'gains',Ks,'periods',periods,'targetSlack',targetSlack,'periodSlack',periodSlack);
if ~writeFiles, return; end
gc = mvst_gemcolors(); mvst_latexdefaults();
figdir = mvst_figdir();

% ---------------- closed-loop decay under sampled feedback at the target -----
[tt, trX] = sd_trajectory(A,B,Kdes,Ttarget,6);

% ---------------- figure ----------------
fig = figure('Color','w','Units','centimeters','Position',[2 2 11 8]);
ax1 = axes(fig); hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');
plot(ax1, omegas, periods, '-o','LineWidth',2.0,'Color',gc.order(1,:), ...
     'MarkerFaceColor',gc.order(1,:),'MarkerSize',4);
yline(ax1, Ttarget, '--','Color',gc.order(2,:),'LineWidth',1.5,'HandleVisibility','off');
plot(ax1, omDes, Tdes, 'o','MarkerSize',9,'MarkerFaceColor',gc.order(3,:), ...
     'MarkerEdgeColor','k','HandleVisibility','off');
xlabel(ax1,'feedback bandwidth $\omega$','Interpreter','latex');
ylabel(ax1,'feasible sampling period','Interpreter','latex');
title(ax1,'Periodic sampled-data feedback','Interpreter','latex','FontWeight','normal');
mvst_savepdf(fig, fullfile(figdir,'sd_stabz_sos_tradeoff.pdf'));
fig2 = figure('Color','w','Units','centimeters','Position',[2 2 11 8]);
ax2 = axes(fig2); hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on');
plot(ax2, tt, trX, '-','LineWidth',1.8,'Color',gc.order(1,:));
set(ax2,'YScale','log');
for c = 1:6, xline(ax2, c*Ttarget, ':','Color',[0.6 0.6 0.6],'HandleVisibility','off'); end
xlabel(ax2,'time $t$','Interpreter','latex');
ylabel(ax2,'$\mathrm{tr}\,X(t)$','Interpreter','latex');
title(ax2,sprintf('Sampled feedback, $\\bar T=%.2f$',Ttarget),'Interpreter','latex','FontWeight','normal');
mvst_savepdf(fig2, fullfile(figdir,'sd_stabz_sos_decay.pdf'));

% ---------------- data macros ----------------
w = mvst_texdata(fullfile(figdir,'data','sd_stabz_sos.tex'));
w.num('SdStabzTbar', Tdes);
w.num('SdStabzTarget', Ttarget);
w.num('SdStabzOmega', omDes);
w.num('SdStabzGain', Kdes(1));
w.num('SdStabzGainTwo', Kdes(2));
w.close();
fprintf('  wrote sd_stabz_sos_tradeoff.pdf, sd_stabz_sos_decay.pdf and data/sd_stabz_sos.tex\n');
end

% =========================================================================
function r = radius(Atil,K,T)
%RADIUS  State transition between two samples, including the held input.
E = expm(Atil*T);
r = max(abs(eig(E(1:2,:)*[eye(2); K])));
end

function T = findperiod_sos(Atil,Jtil,tol)
%FINDPERIOD_SOS  Candidate period from bisection on the slack.
lo = 0.05; hi = 6.0;
assert(slackval(Atil,Jtil,lo) > tol,'The starting period failed the SOS test.');
if slackval(Atil,Jtil,hi) >  tol, T = hi; return; end
for it = 1:22
    mid = 0.5*(lo+hi);
    if slackval(Atil,Jtil,mid) > tol, lo = mid; else, hi = mid; end
end
T = lo;
end

% =========================================================================
function s = slackval(Atil,Jtil,Tbar)
%SLACKVAL  Compute the slack of the sampled-data test using a matrix
%  sum-of-squares in the normalized timer theta = tau/Tbar in [0,1] (degree-4
%  certificate, interval multiplier theta(1-theta)).  We require s > tol.
n = size(Atil,1);
pvar th; sl = dpvar('sl');
prog = sosprogram(th);  prog = sosdecvar(prog, sl);
[prog,P]  = sospolymatrixvar(prog, monomials(th,0:4), [n n], 'symmetric');
[prog,S1] = sospolymatrixvar(prog, monomials(th,0:2), [n n], 'symmetric');
[prog,L1] = sospolymatrixvar(prog, monomials(th,0:2), [n n], 'symmetric');
[prog,V1] = sospolymatrixvar(prog, monomials(th,0:2), [n n], 'symmetric');
gt = th*(1-th);
Phi = (1/Tbar)*diff(P,th) + Atil.'*P + P*Atil;
prog = sosmatrixineq(prog, -Phi - sl*eye(n) - gt*S1);   prog = sosmatrixineq(prog, S1);
prog = sosmatrixineq(prog, P - 1e-3*eye(n) - gt*L1);    prog = sosmatrixineq(prog, L1);
prog = sosmatrixineq(prog, eye(n) - P - gt*V1);         prog = sosmatrixineq(prog, V1);
P0 = subs(P,th,0);  P1 = subs(P,th,1);
prog = sosmatrixineq(prog, P1 - Jtil.'*P0*Jtil - sl*eye(n));
prog = sossetobj(prog, -sl);
o.solver = 'sedumi';  o.params.fid = 0;
% The slack is free to be negative. Only a successful solve can decide
% which bisection bound to update or whether to retain a gain.
[prog,info] = sossolve(prog,o);
assert(isstruct(info) && isscalar(info) && all(isfield(info,{'pinf','dinf','numerr'})), ...
    'mvst:sdSolverStatus','Missing SeDuMi status at T = %.17g.',Tbar);
assert(info.pinf == 0 && info.dinf == 0 && info.numerr == 0, ...
    'mvst:sdSolverStatus', ...
    'SeDuMi failed at T = %.17g (pinf=%g, dinf=%g, numerr=%g).', ...
    Tbar,info.pinf,info.dinf,info.numerr);
s = double(sosgetsol(prog, sl));
assert(isscalar(s) && isreal(s) && isfinite(s), ...
    'mvst:sdInvalidSlack','Invalid slack at T = %.17g.',Tbar);
end

% =========================================================================
function [tt, trX] = sd_trajectory(A,B,K,Tbar,Ncyc)
%SD_TRAJECTORY  Trace of the plant second moment E[x x'] under sampled feedback
%  u = K x(t_k), propagated exactly on the augmented lifted symmetric space
%  (flow Atil over [0,Tbar] then sampling Jtil), started from x0 = [1;0].
Atil = [A B; zeros(1,3)];  Jtil = [eye(2) [0;0]; K 0];
na = size(Atil,1);
U = mvst_svecbasis(na);
MJ = mvst_liftsym(zeros(na), {Jtil});
LF = mvst_liftsym(Atil, {});
x0 = [1;0];  xi0 = [x0; K*x0];
sx = U'*reshape(xi0*xi0.',[],1);
tt = []; trX = []; t0 = 0; npt = 30;
for c = 1:Ncyc
    ts = linspace(0,Tbar,npt); sxc = sx;
    for j = 1:npt
        if j > 1, sxc = expm(LF*(ts(j)-ts(j-1)))*sxc; end
        Xi = reshape(U*sxc, na, na);
        tt(end+1) = t0+ts(j); trX(end+1) = trace(Xi(1:2,1:2)); %#ok<AGROW>
    end
    sx = MJ*sxc; t0 = t0 + Tbar;
end
end

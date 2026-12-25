function [Tstar,sol] = ex_stabz_sos()
%EX_STABZ_SOS  Minimum dwell-time synthesis with multiplicative input noise.
% Run mvst_setup('examples',true) first. The optional second output contains
% the coefficients of Y and U in ascending powers of theta = tau/Tstar.
% The gain is frozen at theta = 1. The bisection uses a resolution of
% 0.001 and a slack tolerance of 1e-7. Compare with the analytical limit
% for J = jfac*I, which is an infimum for exponential stability.
gc = mvst_gemcolors(); mvst_latexdefaults();
figdir = mvst_figdir();

% ---------------- system data ----------------
A0 = [0 1; 2 0.1];  B0 = [0;1];  sigma = 0.3;  A1 = sigma*eye(2);
beta = 0.62;  B1 = beta*[0;1];
jfac = 1.1;   J = jfac*eye(2);
tol = 1e-7;   % slack sign tolerance

fprintf('\n==== minimum-dwell-time stabilization synthesis (SOSTOOLS matrix-SOS in tau) ====\n');
fprintf('A0=[%g %g; %g %g]  B0=[%g;%g]  sigma=%g  beta(B1)=%g  J=%g*I\n', ...
    A0(1,1),A0(1,2),A0(2,1),A0(2,2),B0(1),B0(2),sigma,beta,jfac);

sC = feas_constant(A0,B0,A1,B1,J);
assert(isfinite(sC) && sC <= tol,'Unexpected positive slack for the expansive reset.');
fprintf('Constant certificate, slack %.3e\n',sC);
[c,Kflow] = stabz_limit(A0,B0,sigma,beta);
absFlow = -c;
limit = log(jfac^2)/c;
fprintf('Flow gain [%.8f %.8f], rate %.9f, limiting dwell-time %.9f\n',Kflow,c,limit);

% Search on the precision used in the text, then solve at that exact value.
solve = @(T) stabz_timer(A0,B0,A1,B1,J,T,0,1,tol);
lo = 100; hi = 1000;
assert(solve(lo/1000).slack <= tol && solve(hi/1000).slack > tol);
while hi-lo > 1
    mid = floor((lo+hi)/2);
    if solve(mid/1000).slack > tol, hi = mid; else, lo = mid; end
end
Tstar = hi/1000;
sol = solve(Tstar);
assert(sol.slack > tol && Tstar > limit);
fprintf('Tmin %.3f, slack %.9g, LMI margin %.9g\n',Tstar,sol.slack,sol.margin);

% ---------------- verification: monodromy spectral radius vs Tbar -----------
Tgrid = linspace(0.6*Tstar, 1.8*Tstar, 40);
rad = arrayfun(@(T) mono_radius(A0,B0,A1,B1,J,sol,T), Tgrid);
radAt = mono_radius(A0,B0,A1,B1,J,sol,Tstar);
radBelow = mono_radius(A0,B0,A1,B1,J,sol,0.85*Tstar);
radAbove = mono_radius(A0,B0,A1,B1,J,sol,1.15*Tstar);
fprintf('   monodromy radius: at 0.85 Tmin=%.3f, at Tmin=%.3f, at 1.15 Tmin=%.3f\n', ...
    radBelow, radAt, radAbove);

% ---------------- closed-loop second-moment trajectory at Tmin -------------
[tt, trX] = cl_trajectory(A0,B0,A1,B1,J,sol,6);

% representative flow gain at tau = Tmin (theta = 1)
Kstar = gain_at(sol, 1.0);
fprintf('   representative flow gain K(Tmin) = [%.3f  %.3f]\n', Kstar(1), Kstar(2));

% ---------------- figure ----------------
fig = figure('Color','w','Units','centimeters','Position',[2 2 11 8]);
ax1 = axes(fig); hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');
plot(ax1, Tgrid, rad, '-', 'LineWidth',2.0,'Color',gc.order(1,:));
yline(ax1,1,'--','Color',gc.order(2,:),'LineWidth',1.5,'HandleVisibility','off');
xline(ax1,Tstar,':','Color',gc.onyx,'LineWidth',1.5,'HandleVisibility','off');
plot(ax1, Tstar, radAt, 'o','MarkerSize',7,'MarkerFaceColor',gc.order(3,:), ...
     'MarkerEdgeColor','k','HandleVisibility','off');
xlabel(ax1,'dwell-time $\bar T$','Interpreter','latex');
ylabel(ax1,'monodromy spectral radius','Interpreter','latex');
title(ax1,sprintf('$T_{\\min}=%.3f$',Tstar),'Interpreter','latex','FontWeight','normal');
mvst_savepdf(fig, fullfile(figdir,'stabz_sos_radius.pdf'));
fig2 = figure('Color','w','Units','centimeters','Position',[2 2 11 8]);
ax2 = axes(fig2); hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on');
plot(ax2, tt, trX, '-', 'LineWidth',1.8,'Color',gc.order(1,:));
set(ax2,'YScale','log');
% pad the log-scale y-limits by 3% of the decade range at both ends so the
% trace clears the top and bottom borders (same padding in the combined figure)
ly = log10([min(trX) max(trX)]);  ly = ly + 0.03*diff(ly)*[-1 1];
ylim(ax2, 10.^ly);
xlabel(ax2,'time $t$','Interpreter','latex');
ylabel(ax2,'$\mathrm{tr} X(t)$','Interpreter','latex');
title(ax2,'closed loop at $T_{\min}$','Interpreter','latex','FontWeight','normal');
mvst_savepdf(fig2, fullfile(figdir,'stabz_sos_decay.pdf'));

% native combined figure: the two panels above STACKED vertically (same
% content), full text width with readable fonts (no half-width tiling)
fig3 = figure('Color','w','Units','centimeters','Position',[2 2 14 12]);
tl = tiledlayout(fig3,2,1,'TileSpacing','compact','Padding','compact');
ax3 = nexttile(tl); hold(ax3,'on'); box(ax3,'on'); grid(ax3,'on');
plot(ax3, Tgrid, rad, '-', 'LineWidth',2.0,'Color',gc.order(1,:));
yline(ax3,1,'--','Color',gc.order(2,:),'LineWidth',1.5,'HandleVisibility','off');
xline(ax3,Tstar,':','Color',gc.onyx,'LineWidth',1.5,'HandleVisibility','off');
plot(ax3, Tstar, radAt, 'o','MarkerSize',7,'MarkerFaceColor',gc.order(3,:), ...
     'MarkerEdgeColor','k','HandleVisibility','off');
xlabel(ax3,'dwell-time $\bar T$','Interpreter','latex');
ylabel(ax3,'monodromy spectral radius','Interpreter','latex');
title(ax3,sprintf('$T_{\\min}=%.3f$',Tstar),'Interpreter','latex','FontWeight','normal');
ax4 = nexttile(tl); hold(ax4,'on'); box(ax4,'on'); grid(ax4,'on');
plot(ax4, tt, trX, '-', 'LineWidth',1.8,'Color',gc.order(1,:));
set(ax4,'YScale','log');
ylim(ax4, 10.^ly);
xlabel(ax4,'time $t$','Interpreter','latex');
ylabel(ax4,'$\mathrm{tr} X(t)$','Interpreter','latex');
title(ax4,'closed loop at $T_{\min}$','Interpreter','latex','FontWeight','normal');
set([ax3 ax4],'FontSize',10);
mvst_savepdf(fig3, fullfile(figdir,'stabz_sos_combined.pdf'));

% ---------------- data macros ----------------
w = mvst_texdata(fullfile(figdir,'data','stabz_sos.tex'));
w.num('StabzSosTbar', Tstar);
w.num('StabzSosLimit',limit,6);
w.num('StabzSosSigma', sigma);
w.num('StabzSosBeta', beta);
w.num('StabzSosJ', jfac);
w.num('StabzSosFlowAbscissa', absFlow,6);
w.num('StabzSosRadAt', radAt);
w.num('StabzSosRadBelow', radBelow);
w.num('StabzSosRadAbove', radAbove);
w.num('StabzSosGainK', Kstar(1));
w.num('StabzSosGainKtwo', Kstar(2));
w.close();
fprintf('   wrote stabilization figures and data/stabz_sos.tex\n');
end

function s = feas_constant(A0,B0,A1,B1,J)
%FEAS_CONSTANT  Arbitrary dwell-time, constant-certificate synthesis: constant Y,
%  U0 (no timer) with the jump block J Y J' <= Y.  Expansive J makes this
%  infeasible; returns the optimal slack (<= 0).  Solved with SOSTOOLS
%  (degree-0 matrices; sosmatrixineq on a constant matrix is the LMI M >= 0).
n = size(A0,1);
pvar th; sl = dpvar('sl');
prog = sosprogram(th);
prog = sosdecvar(prog, sl);
[prog,Y] = sospolymatrixvar(prog, monomials(th,0), [n n], 'symmetric');
[prog,U] = sospolymatrixvar(prog, monomials(th,0), [1 n]);
AY = A0*Y + B0*U;   V = A1*Y + B1*U;
Phif = [ (AY+AY') , V.' ; V , -Y ];
prog = sosmatrixineq(prog, -Phif - sl*eye(2*n));
Phij = [-Y (J*Y)'; J*Y -Y];
prog = sosmatrixineq(prog, -Phij - sl*eye(2*n));
prog = sosmatrixineq(prog, eye(n) - Y);        % Y <= I normalization
prog = sossetobj(prog, -sl);
o.solver = 'sedumi';  o.params.fid = 0;
prog = sossolve(prog, o);
s = double(sosgetsol(prog, sl));
end

function K = gain_at(sol,theta)
th = min(max(theta,0),1);
Y = sol.Y(:,:,1)+th*(sol.Y(:,:,2)+th*sol.Y(:,:,3));
U = sol.U(:,:,1)+th*(sol.U(:,:,2)+th*sol.U(:,:,3));
K = U/Y;
end

function rho = mono_radius(A0,B0,A1,B1,J,sol,Teval)
%MONO_RADIUS  Spectral radius of the one-period monodromy on the lifted
%  symmetric space: flow of F_{K0(theta)} over [0,Teval] (theta = t/Tstar,
%  frozen at theta = 1 for t > Tstar) then the jump J(.)J'.
Tstar = sol.Tbar;
m = size(mvst_liftsym(A0,{A1}),1);
Psi = eye(m); nstep = 480; ds = Teval/nstep;
for i = 1:nstep
    tmid = (i-0.5)*ds;
    K = gain_at(sol, tmid/Tstar);
    M = mvst_liftsym(A0+B0*K, {A1+B1*K});
    Psi = expm(M*ds)*Psi;
end
MJ = mvst_liftsym(zeros(size(A0)), {J});
rho = max(abs(eig(MJ*Psi)));
end

% =========================================================================
function [tt, trX] = cl_trajectory(A0,B0,A1,B1,J,sol,Ncyc)
%CL_TRAJECTORY  Trace of the closed-loop second moment over Ncyc dwell-time
%  periods at Tmin (midpoint integration with the synthesized timer gain, then
%  jump), started from X0 = I.
n = size(A0,1);  Tstar = sol.Tbar;
U = mvst_svecbasis(n);
MJ = mvst_liftsym(zeros(n), {J});
sx = U'*reshape(eye(n),[],1);
tt = []; trX = []; t0 = 0; npt = 40;
for c = 1:Ncyc
    ts = linspace(0,Tstar,npt); sxc = sx;
    for j = 1:npt
        if j > 1
            ds = ts(j)-ts(j-1); tmid = 0.5*(ts(j)+ts(j-1));
            K = gain_at(sol, tmid/Tstar);
            sxc = expm(mvst_liftsym(A0+B0*K,{A1+B1*K})*ds)*sxc;
        end
        X = reshape(U*sxc, n, n);
        tt(end+1) = t0+ts(j); trX(end+1) = trace(X); %#ok<AGROW>
    end
    sx = MJ*sxc; t0 = t0 + Tstar;
end
tt(end+1) = t0;
trX(end+1) = trace(reshape(U*sx,n,n));
end

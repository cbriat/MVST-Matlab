%% EX_GAME_POISSON  State-feedback H-infinity game with Poissonian jumps.
%  Zero-sum game (minimizer u, maximizer w) for the GBM + Poissonian-jump
%  system.  The flow includes the diffusion term sum_l C_l'P C_l.
%  At each Poisson event the state is
%  reset x -> J_1 x + BuJ u_J + BwJ w_J and the players solve a static
%  ISAACS SADDLE (minimizer u_J with weight Rd, maximizer w_J with weight
%  -gamma^2 I).  This reduces the jump-rate term to
%  lam (J_1' Phat J_1 - P) with Phat = P - P B (B'PB + D)^{-1} B'P,
%  B = [BuJ BwJ], D = blkdiag(Rd, -gamma^2 I).  Bisection estimates the
%  critical level using a zero terminal matrix at horizon 1000, a relative
%  tolerance of 1e-6 and a jump pivot margin of 1e-6 gamma^2. Evaluate the
%  Riccati gains at 1.2 times this estimate and plot the finite-horizon
%  matrices. The second plot uses horizon 12 throughout.
here = fileparts(mfilename('fullpath'));
% requires mvst_setup (library and solvers on the path)
mvst_latexdefaults(); gc = mvst_gemcolors();

A  = [0 1; 2 -0.5];  Bu = [0;1];  Bw = [1;0];
C1 = 0.2*eye(2);     J1 = 1.25*eye(2);   lam = 0.5;
Q  = eye(2);         Ru = 1;
% ----- jump channels: both control and disturbance enter the reset -----
BuJ = [0;0.5];       BwJ = [0.5;0];      Rd = 1;

[gstar,~,infP] = mvst_game_gamma_ct_poisson(A, Bu, Bw, {C1}, {J1}, lam, Q, Ru, 1000, ...
                                   {BuJ}, {BwJ}, {Rd}, 1e-6);
assert(infP.converged && infP.thetaMin > infP.threl*gstar^2, ...
    'Check the bisection tolerance and jump pivot.');
fprintf('Poisson game rejected %.9f and accepted %.9f, minimum disturbance pivot %.3e\n', ...
    infP.lo, infP.hi, infP.thetaMin);
gam   = 1.2*gstar;
assert(gam >= 2.9 && gam <= 3, 'Design level outside the verified range.');
[t, Pt, Kut, Kwt] = mvst_game_dre_ct_poisson(A, Bu, Bw, {C1}, {J1}, lam, ...
                                 Q, Ru, gam, [0 12], [], 1e-8, {BuJ}, {BwJ}, {Rd});
check_solution(t,Pt,gam,BwJ);
[tCheck, Pcheck] = mvst_game_dre_ct_poisson(A, Bu, Bw, {C1}, {J1}, lam, ...
                                 Q, Ru, gam, [0 24], [], 1e-8, {BuJ}, {BwJ}, {Rd});
check_solution(tCheck,Pcheck,gam,BwJ);
assert(norm(Pt(:,:,1)-Pcheck(:,:,1)) < 1e-5, 'Check convergence of the Poisson game.');
Ku = Kut(:,:,1); Kw = Kwt(:,:,1);
P12 = Pt(:,:,1);
% ----- static Isaacs jump saddle gains at horizon 12 -----
Br = [BuJ BwJ]; Dr = blkdiag(Rd, -gam^2);
KJ  = -(Br.'*P12*Br + Dr)\(Br.'*P12*J1);
P24 = Pcheck(:,:,1);
K24 = [-(Ru\(Bu.'*P24)); (Bw.'*P24)/gam^2; ...
       -(Br.'*P24*Br + Dr)\(Br.'*P24*J1)];
assert(norm([Ku; Kw; KJ]-K24,'fro') < 1e-5, 'Check the flow and jump gains.');
KuJ = KJ(1,:);   KwJ = KJ(2,:);
fprintf(['Poisson game (jump-io): gstar %.4f, gam %.4f\n' ...
         '  flow Ku = [% .4f % .4f], Kw = [% .4f % .4f]\n' ...
         '  jump KuJ = [% .4f % .4f], KwJ = [% .4f % .4f]\n'], ...
    gstar, gam, Ku, Kw, KuJ, KwJ);
fprintf('Poisson game: lambda_min(Q - gam^2 Kw''Kw) = %.4f\n', min(eig(Q - gam^2*(Kw.'*Kw))));

% ----- export data macros to LaTeX -----
w = mvst_texdata(fullfile(mvst_figdir(),'data','game_poisson.tex'));
w.mat('GApoi',A); w.mat('GJpoi',J1); w.num('GLamPoi',lam);
w.mat('GBuJpoi',BuJ); w.mat('GBwJpoi',BwJ); w.num('GRdPoi',Rd);
w.num('GGamPoi',gstar); w.mat('GKuPoi',Ku); w.mat('GKwPoi',Kw);
w.mat('GKuJPoi',KuJ); w.mat('GKwJPoi',KwJ);
w.close();

% ----- figure 1: convergence of the game value P_T(0) -----
Tg = linspace(0.1, 8, 40); P0 = zeros(2,2,numel(Tg));
for k = 1:numel(Tg)
    [tk, Ptk] = mvst_game_dre_ct_poisson(A, Bu, Bw, {C1}, {J1}, lam, ...
                        Q, Ru, gam, [0 Tg(k)], [], 1e-8, {BuJ}, {BwJ}, {Rd});
    check_solution(tk,Ptk,gam,BwJ);
    P0(:,:,k) = Ptk(:,:,1);
end
fig = figure('Color','w','Units','centimeters','Position',[2 2 12 9]);
ax = axes(fig); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h = gobjects(3,1);
h(1) = plot(ax, Tg, reshape(P0(1,1,:),1,[]), '-o','LineWidth',1.8,'MarkerSize',3,'Color',gc.order(1,:));
h(2) = plot(ax, Tg, reshape(P0(1,2,:),1,[]), '-s','LineWidth',1.8,'MarkerSize',3,'Color',gc.order(2,:));
h(3) = plot(ax, Tg, reshape(P0(2,2,:),1,[]), '-^','LineWidth',1.8,'MarkerSize',3,'Color',gc.order(3,:));
xlabel(ax,'$T$','Interpreter','latex');
ylabel(ax,'entries of $P_T(0)$','Interpreter','latex');
lg = legend(ax, h, {'$P_{11}$','$P_{12}$','$P_{22}$'},'Interpreter','latex', ...
            'Orientation','horizontal','Location','southoutside');
set(lg,'Box','off'); set(ax,'FontSize',11);
mvst_savepdf(fig, fullfile(mvst_figdir(),'ex_game_poisson_conv.pdf'));

% ----- figure 2: trace versus gamma at horizon 12 -----
gg = linspace(1.02*gstar, 3*gstar, 40); vv = zeros(size(gg));
for k = 1:numel(gg)
    [tk, Ptk] = mvst_game_dre_ct_poisson(A, Bu, Bw, {C1}, {J1}, lam, ...
                        Q, Ru, gg(k), [0 12], [], 1e-8, {BuJ}, {BwJ}, {Rd});
    check_solution(tk,Ptk,gg(k),BwJ);
    vv(k) = trace(Ptk(:,:,1));
end
fig2 = figure('Color','w','Units','centimeters','Position',[2 2 12 9]);
ax2 = axes(fig2); hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on');
h2 = gobjects(2,1);
h2(1) = plot(ax2, gg, vv, '-','LineWidth',2.0,'Color',gc.order(1,:));
h2(2) = xline(ax2, gstar, '--','LineWidth',1.8,'Color',[0.5 0.5 0.5]);
xlim(ax2, [gstar - 0.03*(gg(end)-gstar), gg(end)]);   % curve fills the axis
xlabel(ax2,'$\gamma$','Interpreter','latex');
ylabel(ax2,'$\mathrm{tr}(P_{12}(0))$','Interpreter','latex');
lg2 = legend(ax2, h2, {'$\mathrm{tr}(P_{12}(0))$','estimate of $\gamma^\star$'}, ...
             'Interpreter','latex','Orientation','horizontal','Location','southoutside');
set(lg2,'Box','off'); set(ax2,'FontSize',11);
mvst_savepdf(fig2, fullfile(mvst_figdir(),'ex_game_poisson_val.pdf'));

% ----- combined 2-up (stacked): value convergence (top) + value vs gamma (bottom) -----
figc = figure('Color','w','Units','centimeters','Position',[2 2 14 15]);
tlc = tiledlayout(figc,2,1,'TileSpacing','compact','Padding','compact');
axc = nexttile(tlc); hold(axc,'on'); box(axc,'on'); grid(axc,'on');
hc = gobjects(3,1);
hc(1) = plot(axc, Tg, reshape(P0(1,1,:),1,[]), '-o','LineWidth',1.8,'MarkerSize',3,'Color',gc.order(1,:));
hc(2) = plot(axc, Tg, reshape(P0(1,2,:),1,[]), '-s','LineWidth',1.8,'MarkerSize',3,'Color',gc.order(2,:));
hc(3) = plot(axc, Tg, reshape(P0(2,2,:),1,[]), '-^','LineWidth',1.8,'MarkerSize',3,'Color',gc.order(3,:));
ylim(axc,[0 16]); xlim(axc,[0 8.1]);
xlabel(axc,'$T$','Interpreter','latex');
ylabel(axc,'entries of $P_T(0)$','Interpreter','latex');
lg = legend(axc, hc, {'$P_{11}$','$P_{12}$','$P_{22}$'},'Interpreter','latex','Orientation','horizontal','Location','northoutside');
set(lg,'Box','off'); set(axc,'FontSize',11);
title(axc,'(a) Dependence on the horizon','Interpreter','latex','FontWeight','normal');
axc = nexttile(tlc); hold(axc,'on'); box(axc,'on'); grid(axc,'on');
hc2 = gobjects(2,1);
hc2(1) = plot(axc, gg, vv, '-','LineWidth',2.0,'Color',gc.order(1,:));
hc2(2) = xline(axc, gstar, '--','LineWidth',1.8,'Color',[0.5 0.5 0.5]);
xlim(axc, [gstar - 0.03*(gg(end)-gstar), gg(end)]);
xlabel(axc,'$\gamma$','Interpreter','latex');
ylabel(axc,'$\mathrm{tr}(P_{12}(0))$','Interpreter','latex');
lg2 = legend(axc, hc2, {'$\mathrm{tr}(P_{12}(0))$','estimate of $\gamma^\star$'}, ...
             'Interpreter','latex','Orientation','horizontal','Location','northoutside');
set(lg2,'Box','off'); set(axc,'FontSize',11);
title(axc,'(b) Disturbance level, $T=12$','Interpreter','latex','FontWeight','normal');
mvst_savepdf(figc, fullfile(mvst_figdir(),'ex_game_poisson_combined.pdf'));

function check_solution(t,P,g,BwJ)
assert(t(1) == 0 && all(isfinite(P(:))), ...
       'The Poisson game integration did not reach the requested horizon.');
for j = 1:size(P,3)
    assert(g^2 > BwJ.'*P(:,:,j)*BwJ, 'Loss of the jump disturbance pivot.');
end
end

function ex_perf_catalog()
%EX_PERF_CATALOG  Performance catalog of ONE impulsive system under several
%   dwell-time regimes (Chapter "Further Performance Measures", Ch. 11).
%
%   Section sec:perf:ex:dwell uses the drift and reset matrices of the
%   minimum dwell-time example in Section sec:OC:ex:dwell, omitting its
%   multiplicative noise and control inputs.
%     flow  dx = (A x + Bw w) dt,  z = C x,   A = [-1 1; -1 -1], Bw = [0; 1],
%           C = [1 0];
%     jump  x+ = J x,  J = 1.2 I_2 (expansive), no jump disturbance, no jump
%           output.
%   The H2 and peak calculations and the energy-to-peak Gramian use the
%   additive diffusion Bw dW. The trace and deterministic peak-to-peak
%   calculations use the deterministic lift.
%   Monodromy operator eq:perf:monodromy under constant dwell-time T_p:
%     M(S) = e^{A T_p} J S J' e^{A' T_p},  rho(M) = 1.44 e^{-2 T_p},
%   critical dwell-time T* = ln 1.2 (rho(M) = 1).
%
%   Measures and the Ch11 results used (one row per regime):
%
%   (a) CONSTANT dwell-time T_p (grid from T*+0.02 to 3, plus T_p = 1.2):
%     J_H2            th:perf:h2:periodic, periodic Gramian Pi_infty of
%                     lem:perf:pergram: J_H2^2 = (1/T_p) int_0^T_p C Pi_infty C'
%     gamma_e2p       th:perf:e2p:periodic(b) (single flow channel, no jump
%                     channel): gamma_e2p^2 = sup_tau C Pi_infty(tau) C'
%     gamma_peak      th:perf:peakgain(b), eq:perf:pkleast:
%                     gamma_peak = sup_tau C Pi_infty(tau) C'  (= gamma_e2p^2)
%     gamma_trace     th:perf:tracegain(b) with prop:perf:tracel2(a):
%                     gamma_trace = (mean-square L2 x l2 gain)^2. Estimate
%                     the gain by bisection using the periodic bounded-real
%                     Riccati equation (local TRACEGAIN_PERIODIC). Compare
%                     with the sufficient timer LMI eq:perf:tgconst at T_p = 1.2.
%     gamma_pp        prop:perf:ptpexact(b) along the constant dwell-time
%                     sequence (a fixed sequence): sup_t of the L1 norm of the
%                     hybrid kernel g(t,s) = C Phi(t,s) Bw (local
%                     PTP_PERIODIC).
%   (b) MINIMUM dwell-time T_min (grid 0.25:0.125:3), SOS-timer certificates of
%       degree 4, sufficient only:
%     peak bound      eq:perf:pkMDT of prop:perf:peakgaindwell(b)
%     e2p bound       eq:perf:e2pMDT of th:perf:e2p:MDT
%                     (same conditions with gamma^2 in place of gamma, so the
%                     least peak bound is the square of the least e2p bound)
%     trace bound     eq:perf:tgMDT of prop:perf:tracegaindwell(b)
%     H2 bound        eq:perf:h2MDT + eq:perf:h2MDTbudget of th:perf:h2:MDT
%                     (budget integral by Gauss-Legendre quadrature, exact for
%                     the polynomial certificate)
%     We omit the deterministic peak-to-peak bound of th:perf:ptp:dwell(b).
%   (c) CONTINUOUS-TIME slice (no jumps):
%     DC lower bound  prop:perf:ptplower, |C A^{-1} Bw|
%     gamma_pp        prop:perf:ptpexact(b): int_0^inf e^{-s}|sin s| ds
%                     = (1/2) coth(pi/2)
%     numerical level th:perf:ptp:seq, (lambda,nu) invariant-set LMIs
%                     (MVST_PERF 'p2p')
%     and the H2, e2p, peak and trace values obtained by removing the jumps.
%     For large T_p the periodic system still has an expansive reset.
%
%   Outputs (under MVST_FIGDIR, default ./figures):
%     figures/perf_catalog.pdf (constant dwell-time measures as lines over T_p,
%     minimum dwell-time bounds as markers over T_min, log scale, T* marked),
%     figures/data/perf_catalog.tex (\PerfCat... macros, one comment line
%     above each naming the quantity, the result, and the units).
%   The existing perf.tex / perf_dwell.tex are not touched.  Setting the
%   environment variable MVST_PNGDIR also writes a PNG preview there.
%
%   Printed checks (V1-V10): T* and rho(M); dispatcher vs grid and white-noise
%   Monte-Carlo at T_p = 1.2; peak = e2p^2 (constant and tube); large-T_p
%   values (J_H2 tends to the jump-free value, while e2p, peak, and the
%   peak-to-peak gain tend to 1.2, 1.44, and 1.2 times it, the state being
%   multiplied by 1.2 at the last jump); blow-up at T*; minimum dwell-time
%   bounds above the constant dwell-time values for T_p >= T_min; trace gain
%   by Riccati vs the timer LMI and vs the Riccati iteration from zero;
%   peak-to-peak gain by kernel quadrature, integration using an
%   antiderivative and sign-matched simulation; continuous-time bounds.
%   Failed solves are reported and omitted. If a tabulated value is
%   unavailable, the previous figure and data files are preserved.
%
%   From the folder containing mvst_setup.m, run
%     mvst_setup('examples',true); ex_perf_catalog
%
%   See also EX_PERF, EX_PERF_DWELL, MVST_PERF, MVST_PERF_DWELL.

% requires mvst_setup (library and solvers on the path)
gc = mvst_gemcolors(); mvst_latexdefaults();
figdir = mvst_figdir();
oo = mvst_opts(struct(), true, 'sos');            % SDP/SOS toolchain (SeDuMi by default)
solver = oo.solver;

A = [-1 1; -1 -1]; Bw = [0; 1]; C = [1 0]; J = 1.2*eye(2);
deg = 4;                                          % SOS timer degree (as ex_perf_dwell)

% ---- critical dwell-time: rho(M) = 1.44 e^{-2T} = 1 ------------------------
Tstar = log(1.2);
LF = mvst_liftsym(A,{}); LJ = mvst_liftsym(zeros(2),{J});
rhoM = @(T) max(abs(eig(LJ*expm(LF*T))));        % spectral radius of the monodromy operator

% ---- (a) constant dwell-time grid ------------------------------------------
Tref = 1.2;
TpGrid = Tstar + logspace(log10(0.02), log10(3 - Tstar), 60);
Tp = unique([TpGrid, Tref]);
nT = numel(Tp);
H2c = nan(1,nT); E2Pc = nan(1,nT); PKc = nan(1,nT); TRc = nan(1,nT); PPc = nan(1,nT);
for i = 1:nT
    g = gram_measures(A,Bw,C,J,Tp(i));
    H2c(i) = g.h2; E2Pc(i) = g.e2p; PKc(i) = g.peak;
    TRc(i) = tracegain_periodic(A,Bw,C,J,Tp(i));
    PPc(i) = ptp_periodic(A,Bw,C,J,Tp(i));
end
iref = find(abs(Tp - Tref) < 1e-12, 1);
if ~valid_level(TRc(iref))
    error('mvst:perf_catalog:missingData','The reference periodic trace estimate is unavailable.');
end

% reference values through the MVST_PERF dispatcher (as ex_perf.m) ---------
sysRef = struct('A',A,'J',J,'Tbar',Tref,'Bw',Bw,'C',C);
h2Ref  = mvst_perf(sysRef,'h2',  struct('npts',2001));
e2pRef = mvst_perf(sysRef,'e2p', struct('npts',2001));
pkRef  = mvst_perf(sysRef,'peak',struct('npts',2001));
mc = mvst_perf(struct('A',A,'J',J,'Tbar',Tref), struct('Bw',Bw,'C',C), ...
               struct('npts',2001,'mc',true));       % white-noise Monte-Carlo of J_H2^2

% constant dwell-time values at T_p = 0.5 and 1 (to compare with the minimum
% dwell-time bounds at T_min = T_p) and at T_p = 40 (large-T_p values)
Tcmp = [0.5 1 40];
cmp = repmat(struct('h2',0,'e2p',0,'peak',0,'trace',0,'pp',0), 1, numel(Tcmp));
for i = 1:numel(Tcmp)
    g = gram_measures(A,Bw,C,J,Tcmp(i));
    cmp(i) = struct('h2',g.h2,'e2p',g.e2p,'peak',g.peak, ...
                    'trace',tracegain_periodic(A,Bw,C,J,Tcmp(i)), ...
                    'pp',ptp_periodic(A,Bw,C,J,Tcmp(i)));
end

% ---- (b) minimum dwell-time grid -------------------------------------------
Tm = 0.25:0.125:3;  nM = numel(Tm);
PKm = nan(1,nM); E2Pm = nan(1,nM); TRm = nan(1,nM); H2m = nan(1,nM);
okm = false(4,nM);
s = struct('A',A,'Bw',Bw,'C',C,'J',J);
for i = 1:nM
    opts = struct('dwell','min','Tmin',Tm(i),'deg',deg,'solver',solver);
    [PKm(i), okm(1,i)] = checked_bound(@() mvst_perf(s,'peak',opts),'peak min',Tm(i),deg);
    [E2Pm(i), okm(2,i)] = checked_bound(@() mvst_perf(s,'e2p',opts),'e2p min',Tm(i),deg);
    [TRm(i), okm(3,i)] = trace_sos(A,Bw,C,J,Tm(i),deg,'min',solver);
    [eta, okm(4,i)]   = h2_mdt_sos(A,Bw,C,J,Tm(i),deg,solver);
    if okm(4,i); H2m(i) = sqrt(eta); end
end
ih = find(abs(Tm-0.5) < 1e-12, 1); i1 = find(abs(Tm-1) < 1e-12, 1);

% ---- (c) continuous-time slice ---------------------------------------------
ct = struct('A',A,'Bw',Bw,'C',C);
h2ct = mvst_perf(ct,'h2'); e2pct = mvst_perf(ct,'e2p'); pkct = mvst_perf(ct,'peak');
trct = mvst_perf(ct,'tracegain');
rp2p = mvst_perf(ct,'p2p',struct('solver',solver));
if ~valid_level(rp2p.gamma)
    error('mvst:perf_catalog:missingData','No usable jump-free peak-to-peak bound was obtained.');
end
gLB  = norm(C*(A\Bw), inf);                         % prop:perf:ptplower
gStar = 0.5*coth(pi/2);                             % prop:perf:ptpexact(b), closed form
tg = linspace(0,40,400001); starnum = trapz(tg, abs(exp(-tg).*sin(tg)));
realizedCT = realized_ptp(A,Bw,C);

% ======================= verification checks ================================
fprintf('\n[ex_perf_catalog] verification\n');
fprintf(' V1 T*: ln1.2 = %.6f; rho(M(T*)) = %.10f; rho(M(1.2)) = %.6f vs 1.44e^{-2.4} = %.6f\n', ...
        Tstar, rhoM(Tstar), rhoM(Tref), 1.44*exp(-2*Tref));
fprintf(' V2 dispatcher vs grid at Tp=1.2: J_H2 %.6f/%.6f, e2p %.6f/%.6f, peak %.6f/%.6f\n', ...
        h2Ref.gamma, H2c(iref), e2pRef.gamma, E2Pc(iref), pkRef.gamma, PKc(iref));
fprintf('    Monte-Carlo J_H2^2 = %.4f vs Gramian %.4f (rel. diff %.2f%%)\n', ...
        mc.mc.h2, H2c(iref)^2, 100*abs(mc.mc.h2 - H2c(iref)^2)/H2c(iref)^2);
fprintf(' V3 peak = e2p^2 (constant): max |peak - e2p^2| = %.2e\n', max(abs(PKc - E2Pc.^2)));
fprintf('    J_H2 <= e2p (average <= sup): min(e2p - J_H2) = %.2e\n', min(E2Pc - H2c));
fprintf(' V4 large-T_p values (constant regime) vs jump-free values. J_H2 (a period average)\n');
fprintf('    tends to the jump-free value; the supremum measures keep the last expansive jump:\n');
fprintf('    x(t_k^+) = 1.2 x(t_k^-) gives e2p -> 1.2 e2p_ct, peak -> 1.44 peak_ct, pp -> 1.2 pp_ct;\n');
fprintf('    The periodic trace entries are numerical estimates at the indicated periods.\n');
for TT = [10 20 40]
    gg = gram_measures(A,Bw,C,J,TT);
    fprintf('    Tp=%4.1f: J_H2 %.6f (ct %.6f), e2p %.6f (1.2*ct %.6f), peak %.6f (1.44*ct %.6f), trace %.6f (ct %.6f), pp %.6f (1.2*ct %.6f)\n', ...
        TT, gg.h2, h2ct.gamma, gg.e2p, 1.2*e2pct.gamma, gg.peak, 1.44*pkct.gamma, ...
        tracegain_periodic(A,Bw,C,J,TT), trct.gamma, ptp_periodic(A,Bw,C,J,TT), 1.2*gStar);
end
fprintf(' V5 blow-up at T*: \n');
for dT = [0.02 0.005 0.001]
    gg = gram_measures(A,Bw,C,J,Tstar+dT);
    fprintf('    Tp=T*+%.3f (rho=%.4f): J_H2 %.3f, e2p %.3f, peak %.3f, trace %.3f, pp %.3f\n', dT, ...
        rhoM(Tstar+dT), gg.h2, gg.e2p, gg.peak, tracegain_periodic(A,Bw,C,J,Tstar+dT), ...
        ptp_periodic(A,Bw,C,J,Tstar+dT));
end
fprintf(' V6 MDT tube relation peak = e2p^2: max |PKm - E2Pm.^2| = %.2e (rel %.2e)\n', ...
        max(abs(PKm - E2Pm.^2)), max(abs(PKm - E2Pm.^2)./PKm));
% Compare the numerical bounds with the sampled periodic values.
TpChk = unique([Tp, Tm, 4:1:40]);
chk = zeros(4,nM);
gcache = arrayfun(@(t) gram_measures(A,Bw,C,J,t), TpChk);
trcache = arrayfun(@(t) tracegain_periodic(A,Bw,C,J,t), TpChk);
for i = 1:nM
    sel = TpChk >= Tm(i) - 1e-12;
    chk(1,i) = PKm(i)  - max([gcache(sel).peak]);
    chk(2,i) = E2Pm(i) - max([gcache(sel).e2p]);
    chk(3,i) = TRm(i)  - max(trcache(sel));
    chk(4,i) = H2m(i)  - max([gcache(sel).h2]);
end
fprintf(' V7 MDT bound minus largest sampled periodic value for T_p >= T_min:\n');
fprintf('    peak %.2e, e2p %.2e, trace %.2e, H2 %.2e (minima over the T_min grid)\n', min(chk,[],2));
fprintf('    T_min points with numerical results: peak %d/%d, e2p %d/%d, trace %d/%d, H2 %d/%d\n', ...
        sum(okm(1,:)),nM,sum(okm(2,:)),nM,sum(okm(3,:)),nM,sum(okm(4,:)),nM);
% Compare the Riccati estimate with the timer LMI of th:perf:tracegain(b).
[trSos4, ok4] = trace_sos(A,Bw,C,J,Tref,4,'const',solver);
[trSos6, ok6] = trace_sos(A,Bw,C,J,Tref,6,'const',solver);
fprintf(' V8 trace estimate at Tp=1.2: Riccati %.6f; LMI eq:perf:tgconst deg4 %.6f (ok=%d), deg6 %.6f (ok=%d)\n', ...
        TRc(iref), trSos4, ok4, trSos6, ok6);
[okLo, okHi] = deal(ric_iter_bounded(A,Bw,C,J,Tref,0.999*sqrt(TRc(iref))), ...
                    ric_iter_bounded(A,Bw,C,J,Tref,1.001*sqrt(TRc(iref))));
fprintf('    Riccati iteration from 0, up to 20000 periods. Sampled checks passed at 0.999*gamma: %d, at 1.001*gamma: %d\n', okLo, okHi);
% Deterministic peak-to-peak at Tp=1.2, using the antiderivative for comparison.
[ppClosed, tauStar] = ptp_periodic_closed(Tref);
ppSim = realized_ptp_periodic(A,Bw,C,J,Tref,tauStar);
fprintf(' V9 gamma_pp(Tp=1.2): quadrature %.6f, antiderivative %.6f, sign-matched simulation %.6f\n', ...
        PPc(iref), ppClosed, ppSim);
fprintf(' V10 CT slice: DC %.4f <= achieved %.4f ~ star %.4f (numeric %.4f) <= numerical bound %.4f\n', ...
        gLB, realizedCT, gStar, starnum, rp2p.gamma);
fprintf('    CT: J_H2 %.4f, e2p %.4f, peak %.4f, trace %.4f\n', h2ct.gamma, e2pct.gamma, pkct.gamma, trct.gamma);

fprintf('\n[ex_perf_catalog] reference T_p=1.2: J_H2=%.4f e2p=%.4f peak=%.4f trace=%.4f pp=%.4f\n', ...
        H2c(iref), E2Pc(iref), PKc(iref), TRc(iref), PPc(iref));
fprintf('   MDT T_min=0.5: peak %.4f e2p %.4f trace %.4f H2 %.4f\n', PKm(ih), E2Pm(ih), TRm(ih), H2m(ih));
fprintf('   MDT T_min=1  : peak %.4f e2p %.4f trace %.4f H2 %.4f\n', PKm(i1), E2Pm(i1), TRm(i1), H2m(i1));
for i = 1:numel(Tcmp)
    fprintf('   constant T_p=%4.1f: J_H2 %.4f e2p %.4f peak %.4f trace %.4f pp %.4f\n', Tcmp(i), ...
            cmp(i).h2, cmp(i).e2p, cmp(i).peak, cmp(i).trace, cmp(i).pp);
end

% Preserve the previous figure and macros if a tabulated value is missing.
if ~all(okm(:,[ih i1]),'all') || ~all(isfinite([cmp.trace]))
    error('mvst:perf_catalog:missingData', ...
        'Some tabulated values are unavailable. See the solver diagnostics. No figure or data file was exported.');
end
% =============================== figure =====================================
% Constant dwell-time measures: solid curves over T_p.  Minimum dwell-time
% bounds: markers (no line) at the T_min grid points, one marker shape per
% measure, same color as the measure. Omit markers for failed solves.
fs = 12;
figure('Color','w','Units','centimeters','Position',[2 2 13 10]);
ax = axes; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
set(ax,'YScale','log','FontSize',fs);
col = gc.order;
yc = {H2c, E2Pc, PKc, TRc, PPc};
ym = {H2m, E2Pm, PKm, TRm, []};
mk = {'+','o','s','^',''};
for k = 1:5
    plot(ax, Tp, yc{k}, '-', 'Color', col(k,:), 'LineWidth', 1.8);
end
for k = 1:4
    plot(ax, Tm, ym{k}, mk{k}, 'Color', col(k,:), 'LineStyle','none', ...
         'LineWidth', 1.2, 'MarkerSize', 6);
end
xline(ax, Tstar, '-.', 'Color', [0 0 0], 'LineWidth', 1.4);
% legend proxies: one entry per measure (line with its minimum dwell-time
% marker), then the two regimes and the critical dwell-time
hm = gobjects(1,5);
for k = 1:5
    if isempty(mk{k})
        hm(k) = plot(ax, NaN, NaN, '-', 'Color', col(k,:), 'LineWidth', 1.8);
    else
        hm(k) = plot(ax, NaN, NaN, '-', 'Marker', mk{k}, 'Color', col(k,:), ...
                     'LineWidth', 1.8, 'MarkerSize', 6);
    end
end
hs1 = plot(ax, NaN, NaN, '-', 'Color', [0 0 0], 'LineWidth', 1.8);
hs2 = plot(ax, NaN, NaN, 'o', 'Color', [0 0 0], 'LineWidth', 1.2, 'MarkerSize', 6);
hs3 = plot(ax, NaN, NaN, '-.', 'Color', [0 0 0], 'LineWidth', 1.4);
xlim(ax, [0 3]); ylim(ax, [0.1 100]);
yticks(ax, [0.1 1 10 100]); yticklabels(ax, {'$0.1$','$1$','$10$','$100$'});
set(ax,'TickLabelInterpreter','latex');
xlabel(ax,'dwell-time $T_p$ (lines), $T_{\min}$ (markers)','Interpreter','latex');
ylabel(ax,'performance level','Interpreter','latex');
legend(ax, [hm hs1 hs2 hs3], ...
    {'$J_{H_2}$','$\gamma_{\mathrm{energy},\mathrm{peak}}$','$\gamma_{\mathrm{peak}}$', ...
     '$\gamma_{\mathrm{trace}}$','$\gamma_{\mathrm{peak},\mathrm{peak}}$', ...
     'constant $T_p$','minimum $T_{\min}$','$T_p=T^\star$'}, ...
    'Interpreter','latex','FontSize',fs,'NumColumns',2,'Location','northeast');
mvst_savepdf(gcf, fullfile(figdir,'perf_catalog.pdf'));
pngdir = getenv('MVST_PNGDIR');                     % optional PNG preview (inspection only)
if ~isempty(pngdir)
    exportgraphics(gcf, fullfile(pngdir,'perf_catalog.png'), 'Resolution', 200, 'BackgroundColor','white');
end

% ============================== data macros =================================
f = fullfile(figdir,'data','perf_catalog.tex');
fid = fopen(f,'w'); assert(fid > 0, 'cannot open %s', f);
fprintf(fid, '%% Auto-generated by matlab/examples/ex_perf_catalog.m. Do not edit.\n');
fprintf(fid, '%% Numerical bounds are rounded. A rounded number may lie below the computed bound.\n');
fprintf(fid, '%% System: A=[-1 1;-1 -1], Bw=[0;1], C=[1 0], J=1.2 I_2 (Section sec:perf:ex:dwell).\n');
mac = @(name, val, prec, cmt) emit(fid, name, val, prec, cmt);
mac('PerfCatTstar', Tstar, 3, 'critical dwell-time T^star = ln 1.2 (rho(M) = 1.44 e^{-2T_p} = 1, monodromy operator eq:perf:monodromy); time units');
mac('PerfCatTref', Tref, 1, 'reference constant dwell-time T_p; time units');
mac('PerfCatRhoRef', rhoM(Tref), 3, 'spectral radius of the monodromy operator at T_p = 1.2, rho(M) = 1.44 e^{-2.4}; dimensionless');
mac('PerfCatTpLo', Tp(1), 3, 'first point of the constant dwell-time grid (T^star + 0.02); time units');
mac('PerfCatTpHi', Tp(end), 0, 'last point of both dwell-time grids; time units');
mac('PerfCatTminLo', Tm(1), 2, 'first point of the minimum dwell-time grid; time units');
mac('PerfCatDeg', deg, 0, 'degree of the polynomial timer certificates of the minimum dwell-time bounds (SOS); integer');
mac('PerfCatHtwoRef', H2c(iref), 3, 'H2 cost J_{H_2} at T_p = 1.2, Theorem th:perf:h2:periodic (periodic Gramian of Lemma lem:perf:pergram); output units per unit noise intensity');
mac('PerfCatHtwoMC', sqrt(mc.mc.h2), 3, 'white-noise Monte-Carlo estimate of J_{H_2} at T_p = 1.2 (cross-check of Theorem th:perf:h2:periodic); same units');
mac('PerfCatEtpRef', E2Pc(iref), 3, 'energy-to-peak gain gamma_{energy,peak} at T_p = 1.2, Theorem th:perf:e2p:periodic(b); output amplitude per unit disturbance energy^{1/2}');
mac('PerfCatPeakRef', PKc(iref), 3, 'hybrid peak gain gamma_peak at T_p = 1.2, Theorem th:perf:peakgain(b), eq:perf:pkleast (= gamma_{energy,peak}^2); output intensity per unit disturbance intensity');
mac('PerfCatTraceRef', TRc(iref), 3, 'numerical estimate of the hybrid trace gain at T_p = 1.2 by periodic Riccati bisection, Theorem th:perf:tracegain(b) and Proposition prop:perf:tracel2(a); output energy per unit disturbance energy');
mac('PerfCatEnEnRef', sqrt(TRc(iref)), 3, 'numerical estimate of the mean-square hybrid L2 x l2 gain gamma_{energy,energy} = gamma_trace^{1/2} at T_p = 1.2, Proposition prop:perf:tracel2(a); dimensionless gain');
mac('PerfCatPtpRef', PPc(iref), 3, 'deterministic peak-to-peak gain gamma_{peak,peak} at T_p = 1.2, Proposition prop:perf:ptpexact(b) along the constant dwell-time sequence; output amplitude per unit disturbance amplitude');
nm = {'Half','One','Lim'}; lab = {'T_p = 0.5','T_p = 1','T_p = 40 (large-T_p value)'};
for i = 1:numel(Tcmp)
    mac(['PerfCatHtwo' nm{i}], cmp(i).h2, 3, ['H2 cost J_{H_2} at constant ' lab{i} ', Theorem th:perf:h2:periodic; output units per unit noise intensity']);
    mac(['PerfCatEtp' nm{i}], cmp(i).e2p, 3, ['energy-to-peak gain gamma_{energy,peak} at constant ' lab{i} ', Theorem th:perf:e2p:periodic(b); output amplitude per unit disturbance energy^{1/2}']);
    mac(['PerfCatPeak' nm{i}], cmp(i).peak, 3, ['hybrid peak gain gamma_peak at constant ' lab{i} ', Theorem th:perf:peakgain(b); output intensity per unit disturbance intensity']);
    mac(['PerfCatTrace' nm{i}], cmp(i).trace, 3, ['numerical estimate of the hybrid trace gain at constant ' lab{i} ', Theorem th:perf:tracegain(b); output energy per unit disturbance energy']);
    mac(['PerfCatPtp' nm{i}], cmp(i).pp, 3, ['deterministic peak-to-peak gain gamma_{peak,peak} at constant ' lab{i} ', Proposition prop:perf:ptpexact(b); output amplitude per unit disturbance amplitude']);
end
mac('PerfCatPeakMdtHalf', PKm(ih), 3, 'numerical peak bound at T_min = 0.5, tube eq:perf:pkMDT of Proposition prop:perf:peakgaindwell(b); output intensity per unit disturbance intensity');
mac('PerfCatPeakMdtOne', PKm(i1), 3, 'numerical peak bound at T_min = 1, tube eq:perf:pkMDT of Proposition prop:perf:peakgaindwell(b); same units');
mac('PerfCatEtpMdtHalf', E2Pm(ih), 3, 'numerical energy-to-peak bound at T_min = 0.5, tube eq:perf:e2pMDT of Theorem th:perf:e2p:MDT; output amplitude per unit disturbance energy^{1/2}');
mac('PerfCatEtpMdtOne', E2Pm(i1), 3, 'numerical energy-to-peak bound at T_min = 1, tube eq:perf:e2pMDT of Theorem th:perf:e2p:MDT; same units');
mac('PerfCatTraceMdtHalf', TRm(ih), 3, 'numerical trace-gain bound at T_min = 0.5, conditions eq:perf:tgMDT of Proposition prop:perf:tracegaindwell(b); output energy per unit disturbance energy');
mac('PerfCatTraceMdtOne', TRm(i1), 3, 'numerical trace-gain bound at T_min = 1, conditions eq:perf:tgMDT of Proposition prop:perf:tracegaindwell(b); same units');
mac('PerfCatHtwoMdtHalf', H2m(ih), 3, 'numerical H2 bound eta^{1/2} at T_min = 0.5, conditions eq:perf:h2MDT and eq:perf:h2MDTbudget of Theorem th:perf:h2:MDT; output units per unit noise intensity');
mac('PerfCatHtwoMdtOne', H2m(i1), 3, 'numerical H2 bound eta^{1/2} at T_min = 1, conditions eq:perf:h2MDT and eq:perf:h2MDTbudget of Theorem th:perf:h2:MDT; same units');
mac('PerfCatCtLB', gLB, 3, 'continuous-time slice: DC-gain lower bound |C A^{-1} B_w| on gamma_{peak,peak}, Proposition prop:perf:ptplower; output amplitude per unit disturbance amplitude');
mac('PerfCatCtPtp', gStar, 3, 'continuous-time slice: gamma_{peak,peak} = (1/2) coth(pi/2), Proposition prop:perf:ptpexact(b); same units');
mac('PerfCatCtSim', realizedCT, 3, 'continuous-time slice: peak of |z| under the sign-matched disturbance eq:perf:signmatched (no jumps), horizon 40; same units');
mac('PerfCatCtPtpCert', rp2p.gamma, 3, 'continuous-time slice: numerical peak-to-peak level gamma, Theorem th:perf:ptp:seq ((lambda,nu) invariant-set LMIs); same units');
mac('PerfCatCtHtwo', h2ct.gamma, 3, 'continuous-time slice: H2 cost J_{H_2} (= (1/8)^{1/2}), Proposition prop:perf:h2classic; output units per unit noise intensity');
mac('PerfCatCtEtp', e2pct.gamma, 3, 'continuous-time slice: energy-to-peak gain (C Pi C^*)^{1/2}, Theorem th:perf:e2p:seq; output amplitude per unit disturbance energy^{1/2}');
mac('PerfCatCtPeak', pkct.gamma, 3, 'continuous-time slice: hybrid peak gain C Pi C^*, Theorem th:perf:peakgain; output intensity per unit disturbance intensity');
mac('PerfCatCtTrace', trct.gamma, 3, 'continuous-time slice: trace gain = (H-infinity norm)^2 = 1/4, Theorem th:perf:tracegain(a); output energy per unit disturbance energy');
fclose(fid);
fprintf('[ex_perf_catalog] wrote %s and %s\n', fullfile(figdir,'perf_catalog.pdf'), f);
end

% ============================================================================
%  Covariance measures under constant dwell-time (periodic Gramian Pi_infty)
% ============================================================================
function g = gram_measures(A,Bw,C,J,Tp)
% Use the upper bound over the entire period, including the left limit.
r = mvst_perf(struct('A',A,'J',J,'Tbar',Tp), struct('Bw',Bw,'C',C));
if ~r.peakConverged
    warning('mvst:perf_catalog:peak','The peak bound did not reach the requested accuracy.');
end
lm = r.e2psq;
g = struct('h2', sqrt(r.H2sq), 'e2p', sqrt(lm), 'peak', lm);
end

% ============================================================================
%  Numerical estimate of the trace gain under constant dwell-time
% ============================================================================
function gtr = tracegain_periodic(A,Bw,C,J,Tp)
% Estimate gamma_trace by bisecting on g and squaring the resulting level.
% A positive semidefinite periodic solution of the bounded-real equation
%   -dP/dtau = A'P + P A + C'C + P Bw Bw' P / g^2   on (0,T_p),
%   P(T_p^-) = J' P(0^+) J,
% gives a sufficient bound. Use the period map Psi = expm(H T_p) blkdiag(J^{-1}, J')
% to form candidates S = Y X^{-1} from invariant subspaces. Check the
% backward flow at 200 points and compare the return value with S.
% The sampled checks do not exclude a singularity between samples.
lo = 0; hi = 0.5;
while ~ric_feasible(A,Bw,C,J,Tp,hi)
    hi = 2*hi;
    if hi > 1e8
        warning('mvst:perf_catalog:numerical','No periodic trace estimate found at T_p=%g.',Tp);
        gtr = NaN;
        return
    end
end
for it = 1:80
    mid = 0.5*(lo+hi);
    if ric_feasible(A,Bw,C,J,Tp,mid); hi = mid; else; lo = mid; end
    if hi - lo < 1e-10*hi; break; end
end
gtr = hi^2;
end

function ok = ric_feasible(A,Bw,C,J,Tp,g)
n = size(A,1);
R = Bw*Bw.'/g^2; Q = C.'*C;
H = [-A, -R; Q, A.'];                     % backward-time Hamiltonian (P = Y X^{-1})
Ns = 200; Eh = expm(H*Tp/Ns);
Psi = Eh^Ns*blkdiag(inv(J), J.');
[V,D] = eig(Psi); lam = diag(D);
ok = false;
idx = nchoosek(1:2*n, n);
for r = 1:size(idx,1)
    sel = idx(r,:);
    ls = lam(sel);
    % conjugate-closed selections only
    if any(abs(imag(ls)) > 1e-12) && ~all(arrayfun(@(z) any(abs(ls - conj(z)) < 1e-9*max(1,abs(z))), ls))
        continue;
    end
    W = V(:,sel); X = W(1:n,:); Y = W(n+1:end,:);
    if rcond(X) < 1e-12; continue; end
    S = Y/X;
    if norm(imag(S),'fro') > 1e-8*max(1,norm(S,'fro')); continue; end
    S = real(S); S = (S+S.')/2;
    if min(eig(S)) < -1e-9*max(1,norm(S)); continue; end
    % Sample the backward flow from P(T_p^-) = J' S J over one period.
    Z = [eye(n); J.'*S*J]; good = true;
    for k = 1:Ns
        Z = Eh*Z; Xk = Z(1:n,:);
        if rcond(Xk) < 1e-13; good = false; break; end
        Pk = Z(n+1:end,:)/Xk; Pk = (Pk+Pk.')/2;
        if min(eig(Pk)) < -1e-9*max(1,norm(Pk)); good = false; break; end
        Z = [eye(n); Pk];
    end
    if ~good; continue; end
    if norm(Pk - S) > 1e-6*max(1,norm(S)); continue; end
    ok = true; return;
end
end

function ok = ric_iter_bounded(A,Bw,C,J,Tp,g)
% Iterate the period map backward from P = 0 using 50 checks per period.
n = size(A,1); R = Bw*Bw.'/g^2; Q = C.'*C; H = [-A, -R; Q, A.'];
Ns = 50; Eh = expm(H*Tp/Ns); S = zeros(n); ok = true;
for k = 1:20000
    P = J.'*S*J;
    for j = 1:Ns
        Z = Eh*[eye(n); P]; X = Z(1:n,:);
        if rcond(X) < 1e-14; ok = false; return; end
        P = Z(n+1:end,:)/X; P = (P+P.')/2;
        if ~all(isfinite(P(:))) || norm(P) > 1e8 || min(eig(P)) < -1e-9*max(1,norm(P)); ok = false; return; end
    end
    if norm(P - S) < 1e-13*max(1,norm(P)); return; end
    S = P;
end
end

% ============================================================================
%  Timer SOS programs (SOSTOOLS): trace gain (constant / minimum dwell-time)
%  and H2 under minimum dwell-time
% ============================================================================
function [value,ok] = checked_bound(compute,measure,T,deg)
% Skip only the affected estimate. Unrelated errors must stop the example.
value = NaN; ok = false;
where = sprintf('%s, T=%g, degree %d',measure,T,deg);
try
    result = compute();
catch err
    switch err.identifier
        case 'mvst:perf:infeasible'
            warning('mvst:perf_catalog:infeasible', ...
                '%s. Solver reported infeasibility. %s',where,err.message);
        case 'mvst:perf:numerical'
            warning('mvst:perf_catalog:numerical', ...
                '%s. Numerical failure. %s',where,err.message);
        otherwise
            rethrow(err)
    end
    return
end
if isstruct(result); result = result.gamma; end
if ~valid_level(result)
    warning('mvst:perf_catalog:numerical','%s. Invalid level.',where);
    return
end
value = result; ok = true;
end

function ok = valid_level(v)
ok = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= 0;
end

function [gv, ok] = trace_sos(A,Bw,C,J,T,deg,mode,solver)
% mode 'const': eq:perf:tgconst of th:perf:tracegain(b) on [0,T_p];
% mode 'min'  : eq:perf:tgMDT of prop:perf:tracegaindwell(b) on [0,T_min].
% Deterministic lift F(X) = He([A Bw] X E'), output weight H*(I) = diag(C'C,0),
% jump J*(P) = diag(J'PJ, 0) (no jump disturbance, no jump output); timer
% tau = T*th, th in [0,1].  Minimizes the trace level gv.
n = size(A,1); m = size(Bw,2);
pvar th; prog = sosprogram(th); gvar = dpvar('gvar'); prog = sosdecvar(prog,gvar);
[prog,P] = sospolymatrixvar(prog,monomials(th,0:deg),[n n],'symmetric');
gt = th*(1-th); Pd = diff(P,th)/T;
Flow = [Pd + A.'*P + P*A + C.'*C, P*Bw; Bw.'*P, -gvar*eye(m)];
prog = mat_ge(prog, -Flow, gt, th, deg, n+m);                 % full block flow inequality
prog = mat_ge(prog, P, gt, th, deg, n);                       % P >= 0
P0 = subs(P,th,0); P1 = subs(P,th,1);
Jump = P1 - J.'*P0*J;
prog = sosmatrixineq(prog, Jump);                             % free block: -gvar <= 0
checks = {{-Flow,0,1},{P,0,1},{Jump,0,0}};
if strcmp(mode,'min')
    Tail = [A.'*P1 + P1*A + C.'*C, P1*Bw; Bw.'*P1, -gvar*eye(m)];
    prog = sosmatrixineq(prog, -Tail);                        % free phase at tau = T_min
    checks{end+1} = {-Tail,0,0};
end
prog = sossetobj(prog, gvar);
[prog,info] = mvst_sossolve(prog, mvst_sosopts(solver));
[gv,ok] = checked_bound(@() mvst_perf_check(prog,info,gvar,checks),['trace ' mode],T,deg);
end

function [eta, ok] = h2_mdt_sos(A,Bw,C,J,T,deg,solver)
% th:perf:h2:MDT for the white-noise lift: flow eq:perf:h2MDTflow, free phase
% eq:perf:h2MDTtail, jump eq:perf:h2MDTjump (no jump output), budget
% eq:perf:h2MDTbudget with h_c = tr(Qbar Bw Bw'), h_d(0) = 0 (B_d = 0).
% The budget integral of the degree-deg polynomial is evaluated EXACTLY by
% Gauss-Legendre quadrature with ceil((deg+1)/2) nodes.
n = size(A,1);
pvar th; prog = sosprogram(th); et = dpvar('et'); prog = sosdecvar(prog,et);
[prog,Q] = sospolymatrixvar(prog,monomials(th,0:deg),[n n],'symmetric');
gt = th*(1-th); Qd = diff(Q,th)/T;
Flow = -(Qd + A.'*Q + Q*A + C.'*C);
prog = mat_ge(prog, Flow, gt, th, deg, n);
prog = mat_ge(prog, Q, gt, th, deg, n);
Q0 = subs(Q,th,0); Q1 = subs(Q,th,1);
Jump = Q1 - J.'*Q0*J;
Tail = -(A.'*Q1 + Q1*A + C.'*C);
prog = sosmatrixineq(prog, Jump);
prog = sosmatrixineq(prog, Tail);
BB = Bw*Bw.';
[xg,wg] = gauss_legendre01(ceil((deg+1)/2));
intval = 0;
for i = 1:numel(xg); intval = intval + wg(i)*trace(subs(Q,th,xg(i))*BB); end
Budget = et*T - T*intval;
Rate = et - trace(Q1*BB);
prog = sosineq(prog, Budget);
prog = sosineq(prog, Rate);
prog = sossetobj(prog, et);
[prog,info] = mvst_sossolve(prog, mvst_sosopts(solver));
checks = {{Flow,0,1},{Q,0,1},{Jump,0,0},{Tail,0,0},{Budget,0,0},{Rate,0,0}};
[eta,ok] = checked_bound(@() mvst_perf_check(prog,info,et,checks),'H2 min',T,deg);
end

function prog = mat_ge(prog, M, gmul, th, deg, sz)
% M(th) >= 0 on [0,1]: M = gmul*S + SOS-matrix, S SOS-matrix (as MVST_PERF_DWELL).
[prog,S] = sospolymatrixvar(prog, monomials(th,0:2*deg), [sz sz], 'symmetric');
prog = sosmatrixineq(prog, M - gmul*S);
prog = sosmatrixineq(prog, S);
end

function [x,w] = gauss_legendre01(N)
% Gauss-Legendre nodes/weights on [0,1] (Golub-Welsch); exact up to degree 2N-1.
b = (1:N-1)./sqrt(4*(1:N-1).^2 - 1);
[V,D] = eig(diag(b,1) + diag(b,-1));
x = (diag(D).' + 1)/2; w = V(1,:).^2;
end

% ============================================================================
%  Deterministic peak-to-peak gain along the constant dwell-time sequence
% ============================================================================
function pp = ptp_periodic(A,Bw,C,J,Tp)
% prop:perf:ptpexact(b): gamma_pp = sup_t int |g(t,s)| ds, g(t,s) = C Phi(t,s) Bw
% (B_d = 0, no jump output).  At timer value tau after the K-th jump, with
% M = J e^{A T_p}, the kernel on the partial interval is C e^{A r} Bw
% (r in (0,tau)) and on the k-th completed period back it is
% C e^{A tau} M^k J e^{A r} Bw (r in (0,T_p)).  Letting the number of past
% periods grow (the integral is nondecreasing in it) and supremizing over tau
% gives the value.  Composite trapezoid in r, the series truncated at 1e-14.
n = size(A,1);
M = J*expm(A*Tp); rho = max(abs(eig(M)));
if rho >= 1; pp = Inf; return; end
Nr = 3001; r = linspace(0,Tp,Nr);
Er = zeros(n,Nr); for j = 1:Nr; Er(:,j) = J*expm(A*r(j))*Bw; end
Fr = zeros(n,Nr); for j = 1:Nr; Fr(:,j) = expm(A*r(j))*Bw; end
cumF = cumtrapz(r, abs(C*Fr));                  % int_0^tau |C e^{Ar} Bw|
K = ceil(log(1e-14)/log(max(rho,1e-3))) + 10;
vals = @(tau) local_val(tau);
tg = linspace(0,Tp,121); v = arrayfun(vals, tg);
[~,i] = max(v); a = tg(max(i-1,1)); b = tg(min(i+1,numel(tg)));
[~,fv] = fminbnd(@(t) -vals(t), a, b, optimset('TolX',1e-10));
pp = max(max(v), -fv);
    function val = local_val(tau)
        rows = zeros(K+1,n); w = C*expm(A*tau);
        for kk = 0:K; rows(kk+1,:) = w; w = w*M; end
        blk = trapz(r, abs(rows*Er), 2);
        val = interp1(r, cumF, tau) + sum(blk);
    end
end

function [pp, tauStar] = ptp_periodic_closed(Tp)
% J = 1.2 I_2 commutes with e^{At} and C e^{Ar} Bw = e^{-r} sin r.
% Integrate each period with the antiderivative of e^{-r}|sin r|, truncate
% the series and maximize the resulting expression numerically.
F = @(x) Fabs(x);
K = ceil(log(1e-17)/log(1.2*exp(-Tp))) + 5;        % series truncation (ratio 1.2 e^{-T_p} < 1)
val = @(tau) F(tau) + sum(1.2.^(1:K) .* (F(tau + (1:K)*Tp) - F(tau + (0:K-1)*Tp)));
tg = linspace(0,Tp,241); v = arrayfun(val, tg); [~,i] = max(v);
a = tg(max(i-1,1)); b = tg(min(i+1,numel(tg)));
[tauStar,fv] = fminbnd(@(t) -val(t), a, b, optimset('TolX',1e-12));
pp = max(max(v), -fv);
if max(v) > -fv; tauStar = tg(i); end
end

function y = Fabs(x)
% F(x) = int_0^x e^{-u}|sin u| du, exact (vectorized).
G = @(u) -exp(-u).*(sin(u) + cos(u))/2;            % antiderivative of e^{-u} sin u
m = floor(x/pi);
full = (1 + exp(-pi))/2 * (1 - exp(-m*pi))/(1 - exp(-pi));
y = full + (-1).^m .* (G(x) - G(m*pi));
end

function v = realized_ptp_periodic(A,Bw,C,J,Tp,tauStar)
% Sign-matched (bang-bang) disturbance eq:perf:signmatched along the constant
% dwell-time sequence: w(s) = sign(g(t*,s)) for the final instant
% t* = K T_p + tau*, exact zero-order-hold discretization on a fine grid with
% the jumps applied at the instants k T_p.  |z(t*)| approaches gamma_pp.
Kp = 60; h = Tp/2400; n = size(A,1);
Ad = expm(A*h); Bd = (Ad - eye(n))*(A\Bw);
tEnd = Kp*Tp + tauStar; N = round(tEnd/h); t = (0:N)*h;
% kernel sign at the midpoint of each step: g(tEnd,s) = 1.2^{#jumps in (s,tEnd)} e^{-(tEnd-s)} sin(tEnd-s)
smid = t(1:end-1) + h/2;
nj = floor(tEnd/Tp) - floor(smid/Tp);               % jumps at k*Tp in (s, tEnd]
g = (1.2.^nj) .* exp(-(tEnd - smid)) .* sin(tEnd - smid);
x = zeros(n,1); jumpIdx = round((1:Kp)*Tp/h);
for k = 1:N
    x = Ad*x + Bd*sign(g(k));
    if any(k == jumpIdx); x = J*x; end
end
v = abs(C*x);
end

function v = realized_ptp(A,Bw,C)
% Sign-matched disturbance on the continuous-time slice (as EX_PERF_DWELL).
T = 40; N = 8000; h = T/N; tg = (0:N)*h;
hker = arrayfun(@(r) C*expm(A*r)*Bw, tg);
Ad = expm(A*h); Bd = (Ad - eye(size(A)))*(A\Bw);
x = zeros(size(A,1),1); v = 0;
for k = 1:N
    tau = T - (k-1)*h;
    ws  = sign(interp1(tg, hker, max(tau,0), 'linear', 0));
    x   = Ad*x + Bd*ws;
    v   = max(v, abs(C*x));
end
end

% ============================================================================
function emit(fid, name, val, prec, cmt)
% One data macro with a comment line above it (quantity, result, units).
assert(all(isletter(name)), 'macro name must be letters only');
fprintf(fid, '%% %s\n', cmt);
fwrite(fid, ['\def\' name '{' mvst_fmtmat(val, prec) '}' newline]);
end

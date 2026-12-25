function [Tsweep,rhoBound,rhoPeriodic,Tstar] = ex_stab_rate_sos()
%EX_STAB_RATE_SOS  Guaranteed-rate study of the MASTER IMPULSIVE system of the
%  worked example ex:stab:imp (Stochastic systems with deterministic impulses),
%  run through the generic matrix-SOS analysis program MVST_STAB_SOS in the timer
%  (Stability chapter, persistent jumping, Definition def:stab:persjump).
%
%  System (analysis configuration of ex:stab:imp, state-only, u=w=0):
%     flow:  dx = A0 x dt + A1 x dW,   A0 = [0 1; 2 0.1] (a SADDLE: UNSTABLE),
%                                      A1 = 0.3 I,
%     jump:  x+ = J0 x + J1 x nu(k),   J0 = [0.7 0.3; 0 0.7], J1 = [0.2 0.1; -0.1 0.2]
%            (a deterministic reset plus one stochastic reset channel, CONTRACTING).
%  Second-moment flow operator  F(X) = A0 X + X A0' + A1 X A1',
%     jump operator  J(X) = J0 X J0' + J1 X J1'.
%
%  For each maximum dwell-time Tbar the quadratic matrix P is tested on
%  [0,Tbar]. The Lyapunov function is nonincreasing along flows and is
%  multiplied by at most rho at each jump. Zero is included by continuity.
%  The periodic monodromy radius at Tbar is a lower bound on any such rho.
%  Bisection gives a feasible upper bound. Neither value is assumed optimal
%  for arbitrary sequences with this maximum dwell-time.
%
%  Optional outputs give the unrounded grid, bounds, periodic radii and
%  period at which the monodromy radius equals one. Table 4.1 rounds each
%  entry separately, after all computations.
% requires mvst_setup (library and solvers on the path)
gc = mvst_gemcolors(); mvst_latexdefaults();
figdir = mvst_figdir();

% ---------------- system data (analysis config of ex:stab:imp) ----------------
A0 = [0 1; 2 0.1];  A1 = 0.3*eye(2);
J0 = [0.7 0.3; 0 0.7];  J1 = [0.2 0.1; -0.1 0.2];
sys = struct('A0',A0,'Ac',A1,'J',cat(3,J0,J1));
tol = 1e-6;

LF = mvst_liftsym(A0,{A1});        muF  = max(real(eig(LF)));   % flow abscissa
MJ = mvst_liftsym(zeros(2),{J0,J1}); rhoJ = max(abs(eig(MJ)));  % jump radius
mono = @(T) max(abs(eig(MJ*expm(LF*T))));                       % monodromy radius

fprintf('\n==== guaranteed-rate study, master impulsive system of ex:stab:imp ====\n');
fprintf('flow abscissa muF=%.4f (UNSTABLE), jump radius rhoJ=%.4f (CONTRACTING)\n',muF,rhoJ);
assert(muF>0 && rhoJ<1, 'expected unstable flow with contracting jump');

% ---------------- period at unit spectral radius ----------
Tstar = fzero(@(T) mono(T)-1, [0.02 0.3]);
fprintf('period T* = %.17g (monodromy radius = 1)\n', Tstar);

% ---------------- bound on the per-jump contraction --------------------------
Tsweep = linspace(0.02, 0.95*Tstar, 10);
rhoBound  = nan(size(Tsweep));
rhoPeriodic = arrayfun(mono, Tsweep);          % periodic comparison
for i = 1:numel(Tsweep)
    rhoBound(i) = bound_rho(sys, Tsweep(i), tol);
    fprintf('  Tbar=%.17g  SOS bound=%.17g  periodic radius=%.17g\n', ...
        Tsweep(i), rhoBound(i), rhoPeriodic(i));
    assert(rhoBound(i) < 1 && rhoBound(i) >= rhoPeriodic(i), ...
        'Check the SOS bound against the periodic radius and one.');
end

% ---------------- highlighted operating point ----------------
iH = 5; TbarH = Tsweep(iH); rhoH = rhoBound(iH);
fprintf('  highlighted point: (Tbar=%.17g, rho=%.17g)\n', TbarH, rhoH);

% ---------------- figure ----------------
figc = figure('Color','w','Units','centimeters','Position',[2 2 13 9]);
axc = axes(figc); hold(axc,'on'); box(axc,'on'); grid(axc,'on');
Tfine = linspace(Tsweep(1), Tstar, 200);
plot(axc, Tfine, arrayfun(mono,Tfine), '-','LineWidth',1.6,'Color',gc.order(2,:));
plot(axc, Tsweep, rhoBound, 'o','MarkerSize',5,'MarkerFaceColor',gc.order(1,:), ...
     'MarkerEdgeColor','k','LineStyle','none');
plot(axc, TbarH, rhoH, 'o','MarkerSize',9,'MarkerFaceColor',gc.order(3,:), ...
     'MarkerEdgeColor','k','HandleVisibility','off');
yline(axc, 1, ':','Color',[.4 .4 .4],'HandleVisibility','off');
xline(axc, Tstar, '--','Color',[.4 .4 .4],'HandleVisibility','off');
xlabel(axc,'maximum admissible dwell-time $\bar T$','Interpreter','latex');
ylabel(axc,'per-jump factor','Interpreter','latex');
title(axc,'Guaranteed rate versus maximum dwell-time', ...
      'Interpreter','latex','FontWeight','normal');
lg = legend(axc, {'periodic spectral radius','matrix-SOS bound $\rho$'}, ...
            'Interpreter','latex','Location','northwest'); set(lg,'Box','off');
set(axc,'FontSize',11);
mvst_savepdf(figc, fullfile(figdir,'stab_rate_sos_combined.pdf'));

% ---------------- data macros ----------------
w = mvst_texdata(fullfile(figdir,'data','stab_rate_sos.tex'));
w.num('StabRateSosMuF',    muF);
w.num('StabRateSosRhoJ',   rhoJ);
w.num('StabRateSosTstar',  Tstar);
w.num('StabRateSosPeriod', Tstar, 6);
w.num('StabRateSosTbar',   TbarH);
w.num('StabRateSosRho',    rhoH);
% sweep values (Short book, table tab:stab:ratesos; added 2026-11-29): the
% maximum dwell-times Tsweep(i), the certified contractions rhoBound(i), and
% the periodic spectral radii rhoPeriodic(i), indexed by words (letters-only rule)
idxw = {'One','Two','Three','Four','Five','Six','Seven','Eight','Nine','Ten'};
assert(numel(Tsweep) == numel(idxw), 'sweep length must match the word index');
for i = 1:numel(Tsweep)
    w.num(['StabRateSosSweepTbar'  idxw{i}], Tsweep(i));
    w.num(['StabRateSosSweepRho'   idxw{i}], rhoBound(i));
    w.num(['StabRateSosSweepExact' idxw{i}], rhoPeriodic(i));
end
w.close();
fprintf('   wrote stab_rate_sos_combined.pdf and data/stab_rate_sos.tex\n');
end

% =========================================================================
function rho = bound_rho(sys, Tbar, tol)
%BOUND_RHO  Upper endpoint of the bisection interval for the quadratic test.
if ~(slackval(sys,Tbar,0.999) > tol), rho = NaN; return; end
lo = 0.30; hi = 0.999;
if slackval(sys,Tbar,lo) > tol, rho = lo; return; end
for it = 1:22
    mid = 0.5*(lo+hi);
    if slackval(sys,Tbar,mid) > tol, hi = mid; else, lo = mid; end
end
rho = hi;
end

% =========================================================================
function s = slackval(sys, Tbar, rho)
%SLACKVAL  The flow is nonexpansive. The jump inequality has a strict
%  margin over the whole interval, including its limit at zero.
res = mvst_stab_sos(sys, struct('type','range','Tmin',0,'Tmax',Tbar, ...
                        'deg',2,'alpha',0,'rho',rho,'persist','jumping'));
s = res.slack;
end

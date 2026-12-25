function ex_dissyn_sos()
%EX_DISSYN_SOS  Bounded-real state-feedback synthesis in Section 10.7.3.
%  For each system we compare the level estimated by MVST_DISSYN_SOS
%  with the estimate obtained from the game Riccati equation for
%  Q = I_2 and R_u = 1. The synthesis test imposes a positive margin.
%  Agreement after rounding does not prove equality of the two infima.
%
%  In (ii) averaging over a period gives the continuous-time condition.
%  In (iii) the frozen inequality gives that condition for each drift.
%  Conversely, constant feasible variables satisfy the nonstrict timer
%  conditions in both cases. The identity reset then gives a singular
%  jump block. The small numerical differences between the estimates
%  do not establish a loss due to the timer dependence.
%
%  We use SOSTOOLS and SeDuMi for synthesis.

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..');
% requires mvst_setup (library and solvers on the path)
gc = mvst_gemcolors(); mvst_latexdefaults();

% Common state/control penalty z = [x1 ; x2 ; u]  (Q = I_2, R_u = 1), matching
% the Game chapter cost x^*Qx + u^*R_u u.
C  = [eye(2); zeros(1,2)];   Du = [0;0;1];
Bu = [0;1];  Q = eye(2);  Ru = 1;

% In (i) to (iii) the disturbance acts on the drift and the diffusion.
% Use the same diffusion column in the synthesis and game equations.
Dwc = 0.1*[1;0];

names={}; gsos=[]; gexa=[]; kind={};

% (i) Continuous time.
A=[0 1;-1 -1]; Bw=[1;0];
r1 = mvst_dissyn_sos(struct('A0',A,'B0',Bu,'Bw',Bw,'C',C,'Du',Du,'Dwc',Dwc), ...
                     struct('type','l2gain'), struct('type','arbitrary'), 'gamma');
% For the constant drifts in (i) to (iii), MVST_GAME_GAMMA_CT solves
% the algebraic equation and ignores the horizon argument. It checks
% the pivot and stability with the control gain alone and with both
% gains. The relative bisection tolerance for each game level is 1e-6.
g1 = mvst_game_gamma_ct(A,Bu,Bw,Q,Ru,1000,{},{Dwc},1e-6);
check_result(r1);
names{end+1}='CT'; gsos(end+1)=r1.gammastar; gexa(end+1)=g1; kind{end+1}='algebraic';
fprintf('(i)   SOS estimate=%.6f  game estimate=%.6f\n', r1.gammastar, g1);

% (ii) Constant dwell-time with identity resets.
Tbar=0.5;
r2 = mvst_dissyn_sos(struct('A0',A,'B0',Bu,'Bw',Bw,'C',C,'Du',Du,'J',eye(2),'Dwc',Dwc), ...
                     struct('type','l2gain'), ...
                     struct('type','periodic','Tbar',Tbar,'deg',2), 'gamma');
g2 = mvst_game_gamma_ct(A,Bu,Bw,Q,Ru,1000,{},{Dwc},1e-6);  % jump-free CT reference
check_result(r2);
names{end+1}='Periodic'; gsos(end+1)=r2.gammastar; gexa(end+1)=g2; kind{end+1}='algebraic';
fprintf('(ii)  SOS estimate=%.6f  game estimate=%.6f\n', r2.gammastar, g2);

% (iii) Minimum dwell-time with identity resets. Solve separately for
% each drift and report the larger estimate for each method. These
% calculations give no upper bound for arbitrary switching.
A1=[0 1;-2 -1]; A2=[0 1;-1 -2]; Td=0.5;
gS=[];
for Am = {A1,A2}
    ri = mvst_dissyn_sos(struct('A0',Am{1},'B0',Bu,'Bw',Bw,'C',C,'Du',Du,'Dwc',Dwc), ...
                         struct('type','l2gain'), ...
                         struct('type','minimum','Tbar',Td,'deg',2), 'gamma');
    check_result(ri);
    gS(end+1)=ri.gammastar; %#ok<AGROW>
end
% Compare the two constant drifts separately.
g3 = max(mvst_game_gamma_ct(A1,Bu,Bw,Q,Ru,1000,{},{Dwc},1e-6), ...
         mvst_game_gamma_ct(A2,Bu,Bw,Q,Ru,1000,{},{Dwc},1e-6));
names{end+1}='Two drifts'; gsos(end+1)=max(gS); gexa(end+1)=g3; kind{end+1}='algebraic';
fprintf('(iii) Larger SOS estimate=%.6f  larger game estimate=%.6f\n', ...
        max(gS), g3);

% (iv) Poissonian state resets. Only this game test integrates the
% Riccati differential equation over a horizon of 1000.
% Second-moment flow of the compound-Poisson jump x+ = J x at rate lam plus the
% Brownian channel A_1 = C1: it enters MVST_DISSYN_SOS as the drift shift
% A0 -> A0 - (lam/2) I and the completely-positive channels {C1, sqrt(lam) J},
% the covariance model of Section sec:pre:cov:ctjd.
Ap=[0 1;2 -0.5]; C1=0.2*eye(2); J1=1.25*eye(2); lam=0.5;
A0e = Ap - (lam/2)*eye(2); Ace = cat(3, C1, sqrt(lam)*J1);
r4 = mvst_dissyn_sos(struct('A0',A0e,'B0',Bu,'Bw',Bw,'Ac',Ace,'C',C,'Du',Du), ...
                     struct('type','l2gain'), struct('type','arbitrary'), 'gamma');
g4 = mvst_game_gamma_ct_poisson(Ap,Bu,Bw,{C1},{J1},lam,Q,Ru,1000,[],[],[],1e-6);
check_result(r4);
names{end+1}='Poisson'; gsos(end+1)=r4.gammastar; gexa(end+1)=g4; kind{end+1}='finite horizon';
fprintf('(iv)  SOS estimate=%.6f  game estimate=%.6f\n', r4.gammastar, g4);

% ===== summary =====
fprintf('\nEstimated bounded-real levels\n');
for i=1:numel(names)
    fprintf('  %-10s  gamma_SOS=%.6f  gamma_game=%.6f  |diff|=%.2e  (%s)\n', ...
        names{i}, gsos(i), gexa(i), abs(gsos(i)-gexa(i)), kind{i});
end

% Compare the numerical estimates in the four cases.
fig=figure('Color','w','Units','centimeters','Position',[2 2 13 8]);
ax=axes(fig); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
b=bar(ax,[gsos(:) gexa(:)],'grouped');
b(1).FaceColor=gc.order(1,:); b(2).FaceColor=gc.order(2,:);
set(ax,'XTick',1:numel(names),'XTickLabel',names,'FontSize',10);
ylabel(ax,'Estimated level $\gamma$','Interpreter','latex');
lg=legend(ax,{'$\gamma_{\mathrm{SOS}}$ (synthesis)','$\gamma_{\mathrm{Riccati}}$ (game)'}, ...
    'Interpreter','latex','Location','southoutside','Orientation','horizontal'); set(lg,'Box','off');
title(ax,'Bounded-real synthesis and game Riccati estimates', ...
    'Interpreter','latex','FontWeight','normal');
mvst_savepdf(fig, fullfile(mvst_figdir(),'dissyn_sos.pdf'));

% ===== data macros =====
w = mvst_texdata(fullfile(mvst_figdir(),'data','dissyn_sos.tex'));
w.num('DsynGsosCT',gsos(1));  w.num('DsynGexaCT',gexa(1));
w.num('DsynGsosSD',gsos(2));  w.num('DsynGexaSD',gexa(2));
w.num('DsynGsosSw',gsos(3));  w.num('DsynGexaSw',gexa(3));
w.num('DsynGsosPoi',gsos(4)); w.num('DsynGexaPoi',gexa(4));
w.close();
end

function check_result(r)
if ~r.feas
    error('mvst:ex_dissyn_sos:search','%s',r.info.gate.reason);
end
end

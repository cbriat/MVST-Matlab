%% EX_GAME_GAMMA_ITER  Worked gamma-iteration (bisection) for the H-infinity game.
%  Estimate the critical level with a finite-horizon test. Integrate the
%  game Riccati equation backward from P(1000) = 0. At each output time
%  check norm(P,2) < 1e6 and lambda_min(Theta) >= 1e-6 gamma^2, where
%  Theta = gamma^2 I - sum_l Dwc{l}'P Dwc{l}. The test alone does not
%  certify the infinite-horizon game. Stop when the interval is shorter
%  than 1e-4.
here = fileparts(mfilename('fullpath'));
% requires mvst_setup (library and solvers on the path)
mvst_latexdefaults(); gc = mvst_gemcolors();

% ----- game instance: mode 1 of the Markov-jump example (same w-actuated
%       diffusion channel: state-multiplicative C_1 = 0.2 I_2 and shared
%       disturbance-multiplicative column D_{w,1} = 0.1[1;0]) -----
A = [0 1;-2 -1];  Bu = [0;1];  Bw = [1;0];  Q = eye(2);  Ru = 1;
Cc = {0.2*eye(2)};  Dwc = {0.1*[1;0]};
Tlong = 1000;  cap = 1e6;  threl = 1e-6;
feas = @(g) gamefeas(A,Bu,Bw,Q,Ru,g,Tlong,cap,Cc,Dwc,threl);

% ----- Check both ends of the initial interval -----
lo = 0.05;  hi = 1.0;
assert(~feas(lo), 'The test must reject the initial lower level.');
for k = 1:40
    if feas(hi); break; end
    assert(k < 40, 'No accepted upper level found.');
    hi = hi*1.6;
end

% ----- bisection -----
loh = lo;  hih = hi;                          % history (step 0)
for it = 1:40
    mid = 0.5*(lo+hi);
    if feas(mid);  hi = mid;  else;  lo = mid;  end
    loh(end+1) = lo;  hih(end+1) = hi;        %#ok<SAGROW>
    if (hi-lo) < 1e-4;  break;  end
end
assert(hi-lo < 1e-4 && all(diff(loh)>=0) && all(diff(hih)<=0), ...
       'Check the numerical bisection.');
gstar = hi;  niter = numel(hih)-1;
fprintf('gamma-iteration: estimated level = %.5f in %d bisection steps\n', gstar, niter);

% ----- export -----
w = mvst_texdata(fullfile(mvst_figdir(),'data','game_gamma.tex'));
% GGamIterN is a step count, written with 0 decimals.
w.num('GGamIterStar', gstar);  w.num('GGamIterN', niter, 0);  w.close();

% ----- figure: accepted and rejected levels -----
fig = figure('Color','w','Units','centimeters','Position',[2 2 13 8]);
ax = axes(fig); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
it = 0:niter;
h1 = plot(ax, it, hih, '-o','LineWidth',1.8,'Color',gc.order(1,:),'MarkerSize',4);
h2 = plot(ax, it, loh, '-s','LineWidth',1.8,'Color',gc.order(2,:),'MarkerSize',4);
yline(ax, gstar, '--','Color',gc.onyx,'LineWidth',1.0,'HandleVisibility','off');
xlabel(ax,'bisection step $k$','Interpreter','latex');
ylabel(ax,'disturbance level $\gamma$','Interpreter','latex');
lg = legend(ax,[h1 h2], ...
      {'accepted $\gamma_{\mathrm{hi}}$','rejected $\gamma_{\mathrm{lo}}$'}, ...
      'Interpreter','latex','Orientation','horizontal','Location','southoutside');
set(lg,'Box','off');
set(ax,'FontSize',11);
mvst_savepdf(fig, fullfile(mvst_figdir(),'ex_game_gamma_iter.pdf'));

% ========================================================================
function ok = gamefeas(A,Bu,Bw,Q,Ru,g,Tlong,cap,Cc,Dwc,threl)
%GAMEFEAS  Test the trial level at the output times of the integration.
ok = false;
[t,Pt] = mvst_game_dre_ct(A,Bu,Bw,Q,Ru,g,[0 Tlong],[],1e-7,Cc,Dwc);
if t(1) > 1e-6; return; end                 % integration did not reach t = 0
m = size(Bw,2);
for k = 1:size(Pt,3)
    P = Pt(:,:,k);
    if ~all(isfinite(P(:))) || norm(P) >= cap; return; end
    Th = g^2*eye(m);
    for l = 1:numel(Dwc); Th = Th - Dwc{l}.'*P*Dwc{l}; end
    if min(eig((Th+Th.')/2)) < threl*g^2; return; end
end
ok = true;
end

%% EX_STEER_SD  Finite-time covariance steering by sampled-data control.
%  The held input is initially zero. EX_STEER_SD_SOLVE checks the input
%  block at every update and uses MVST_STEER for the covariance trajectory.
here = fileparts(mfilename('fullpath'));
% requires mvst_setup (library and solvers on the path)
mvst_latexdefaults(); D = ex_steer_data();
s = D.sd; T = 3.0;
X0 = [3 0;0 0.5]; Xf = [1.0 0;0 1.6];

res = ex_steer_sd_solve(s, X0, Xf, T);
M = res.M; it = res.searchIterations; tg = res.t; Sig = res.Sigma;
fprintf('Sampled-data steering: %d Newton iterations, terminal gap %.2e\n', it, res.res);

w = mvst_texdata(fullfile(mvst_figdir(),'data','ex_steer_sd.tex'));
w.mat('XzeroSd', X0); w.mat('XfSd', Xf); w.mat('MstarSd', M);
w.num('TSd', T); w.num('TbarSdS', s.Tbar);
w.num('MinPivotSd', min(res.pivots),6);
w.num('CostSteerSd', res.cost,6);
w.close();

mvst_steer_ellipse(Sig, X0, Xf, 'Sampled-data covariance steering', ...
   fullfile(mvst_figdir(),'ex_steer_sd.pdf'));
tk = s.Tbar:s.Tbar:(T-1e-9);                          % sampling instants
mvst_steer_components(tg, Sig, 'Sampled-data covariance components', ...
   fullfile(mvst_figdir(),'ex_steer_sd_comp.pdf'), tk);

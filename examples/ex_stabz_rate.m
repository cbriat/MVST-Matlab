function solutions = ex_stabz_rate()
%EX_STABZ_RATE  Prescribed rate for the system of ex_stabz_sos.
% Run mvst_setup('examples',true) first. The optional cell array contains
% the solution at alpha = 0 followed by the nine designs in the figure.
% The bound on the second moment includes exp(-alpha*t)*rho^kappa.
% Each jump multiplies the second moment by 1.21.
% The bisections use a resolution of 0.001 and a slack tolerance of 1e-7.
gc = mvst_gemcolors(); mvst_latexdefaults();
figdir = mvst_figdir();

% ---------------- system data (as in ex_stabz_sos) ----------------
A0 = [0 1; 2 0.1];  B0 = [0;1];  sigma = 0.3;  A1 = sigma*eye(2);
beta = 0.62;  B1 = beta*[0;1];
jfac = 1.1;   J = jfac*eye(2);
tol = 1e-7; rho = 0.9025;
[c,K] = stabz_limit(A0,B0,sigma,beta);
cost = log(jfac^2/rho);
limit = cost/c;
fprintf('Optimal constant gain [%.8f %.8f], rho %.4f, limiting dwell-time %.9f\n',K,rho,limit);
solve = @(T,a) stabz_timer(A0,B0,A1,B1,J,T,a,rho,tol);
lo = 100; hi = 1500;
assert(solve(lo/1000,0).slack <= tol && solve(hi/1000,0).slack > tol);
while hi-lo > 1
    mid = floor((lo+hi)/2);
    if solve(mid/1000,0).slack > tol, hi = mid; else, lo = mid; end
end
TminRho = hi/1000;
% Keep the comparison at 0.984 independent of solver tolerances.
Tgrid = [0.49 0.61 0.735 0.86 0.984 1.11 1.23 1.36 1.48];
solutions = cell(1,numel(Tgrid)+1);
solutions{1} = solve(TminRho,0);
assert(TminRho > limit && solutions{1}.slack > tol);
fprintf('At alpha=0, Tmin %.3f, slack %.9g\n',TminRho,solutions{1}.slack);
rates = zeros(size(Tgrid));
for i = 1:numel(Tgrid)
    T = Tgrid(i);
    lo = 0; hi = 1200;
    assert(solve(T,0).slack > tol && solve(T,hi/1000).slack <= tol);
    while hi-lo > 1
        mid = floor((lo+hi)/2);
        if solve(T,mid/1000).slack > tol, lo = mid; else, hi = mid; end
    end
    rates(i) = lo/1000;
    sol = solve(T,rates(i));
    assert(sol.slack > tol && rates(i) > 0 && rates(i) < c-cost/T);
    solutions{i+1} = sol;
    fprintf('T %.3f, alpha %.3f, limit %.9f, slack %.9g, LMI margin %.9g\n', ...
        T,rates(i),c-cost/T,sol.slack,sol.margin);
end
iHi = find(Tgrid == 0.984);
Tbar_hi = Tgrid(iHi); alpha_hi = rates(iHi);
fig = figure('Color','w','Units','centimeters','Position',[2 2 13 8]);
ax = axes(fig); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
T = linspace(limit,max(Tgrid),400);
plot(ax,T,c-cost./T,'LineWidth',1.8,'Color',gc.order(1,:));
plot(ax,Tgrid,rates,'o','MarkerSize',6,'Color',gc.order(2,:),'LineWidth',1.3);
legend(ax,{'Analytical limit','Quadratic SOS'},'Location','northoutside','Orientation','horizontal','Box','off');
xlabel(ax,'Minimum dwell-time $T_{\min}$','Interpreter','latex');
ylabel(ax,'Flow rate $\alpha$','Interpreter','latex');
title(ax,sprintf('Guaranteed-rate synthesis, $\\rho=%.4f$',rho), ...
     'Interpreter','latex','FontWeight','normal');
mvst_savepdf(fig, fullfile(figdir,'stabz_rate.pdf'));

% ---------------- data macros ----------------
w = mvst_texdata(fullfile(figdir,'data','stabz_rate.tex'));
w.num('StabzRateRho',rho,4);
w.num('StabzRateLimit',limit,6);
w.num('StabzRateAlphaLimit',c-cost/Tbar_hi,6);
w.num('StabzRateTbar', Tbar_hi);
w.num('StabzRateAlpha', alpha_hi);
w.num('StabzRateTminRho', TminRho);
w.num('StabzRateSigma', sigma);
w.num('StabzRateJ', jfac);
w.close();
fprintf('   wrote stabz_rate.pdf and data/stabz_rate.tex\n');
end

function [Tbar,sol] = ex_stabz_switched_sos(writeFiles)
%EX_STABZ_SWITCHED_SOS  Minimum dwell-time for a switched stochastic system.
%   [Tbar,sol] = ex_stabz_switched_sos() returns a sufficient
%   minimum dwell-time and the polynomials Y and U obtained using
%   SOSTOOLS and SeDuMi.
%   Pass false to omit the plot and data files.
%   This example includes an expansive reset at every change of mode.
%
%   In mode i, dx = (A_i x + B u) dt + (sigma x + B1 u) dW.
%   At a switch from i to j, x(t^+) = Jsw x(t^-). The timer tau starts at zero
%   in the new mode. Set theta = min(tau/Tbar,1) and apply
%   u = U_i(theta) Y_i(theta)^(-1) x.
%
%   With Z = A_i Y_i + B U_i and V = sigma Y_i + B1 U_i, impose
%      [ Z+Z' - (dY_i/dtheta)/Tbar, V'; V, -Y_i ] <= -s I_4   for 0 <= theta <= 1.
%   Once the timer stops, impose the same inequality at theta = 1 with
%   the derivative term set to zero. For both switches i -> j, impose
%      [ -Y_i(1), (Jsw Y_i(1))'; Jsw Y_i(1), -Y_j(0) ] <= -s I_4.
%   The flow condition and both bounds 0.001 I_2 <= Y_i <= I_2 use
%   matrix sums of squares with the multiplier theta(1-theta).
%
%   Bisection locates a feasible value for this degree-two formulation.
%   Solve again at the reported precision. The spectral radius and trace
%   illustrate the periodic case with both intervals equal to Tbar.
%   They are numerical approximations obtained by the exponential midpoint rule.
if nargin == 0, writeFiles = true; end

% ---------------- system data ----------------
A1 = [0 1; 2 0.1];  A2 = [0 1; -3 0.2];  B = [0;1];
sigma = 0.1;  beta = 0.55;  B1 = beta*[0;1];
jfac = 1.1;   Jsw = jfac*eye(2);
tol = 1e-5;
fprintf('\nSwitched stabilization under a minimum dwell-time constraint\n');
fprintf('A1 eig %s  A2 eig %s  B=[%g;%g]  sigma=%g  beta=%g  Jsw=%g*I\n', ...
    mat2str(eig(A1)',3), mat2str(eig(A2)',3), B(1),B(2), sigma, beta, jfac);

% ---------------- minimum dwell-time by bisection ----------------
lo = 0.4; hi = 1.6;
assert(synth(A1,A2,B,sigma,B1,Jsw,lo).slack <= tol, 'lower bracket already feasible');
assert(synth(A1,A2,B,sigma,B1,Jsw,hi).slack >  tol, 'upper bracket infeasible');
for it = 1:22
    mid = 0.5*(lo+hi);
    if synth(A1,A2,B,sigma,B1,Jsw,mid).slack > tol, hi = mid; else, lo = mid; end
end
% Round upward to the precision of the data file and solve at that value.
Tbar = ceil(1000*hi)/1000;
sol = synth(A1,A2,B,sigma,B1,Jsw,Tbar);
assert(isfinite(sol.slack) && sol.slack > tol, 'Insufficient slack at the reported Tbar.');
fprintf('  Sufficient minimum dwell-time = %.3f (slack %.6g)\n',Tbar,sol.slack);

% Use the same transitions for the radius and the trajectory.
cycles = 5;
[radAt,tt,trX] = simulate(A1,A2,B,sigma,B1,Jsw,sol,cycles);
K1s = gain_at(sol,1,1); K2s = gain_at(sol,2,1);
fprintf('  Approximate spectral radius over two intervals = %.6f\n',radAt);
fprintf('  Terminal gains K1=[%.3f %.3f]  K2=[%.3f %.3f]\n',K1s,K2s);
sol.radius = radAt;
sol.time = tt;
sol.trace = trX;
if ~writeFiles, return; end

gc = mvst_gemcolors(); mvst_latexdefaults();
figdir = mvst_figdir();
fig = figure('Color','w','Units','centimeters','Position',[2 2 13 8]);
ax = axes(fig); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
set(ax,'YScale','log');
for c = 1:2*cycles
    xline(ax,c*Tbar,':','Color',[0.55 0.55 0.55],'HandleVisibility','off');
end
plot(ax,tt,trX,'-','LineWidth',1.6,'Color',gc.order(1,:));
xlim(ax,[0 tt(end)+0.2*Tbar]);
xlabel(ax,'Time $t$','Interpreter','latex');
ylabel(ax,'$\mathrm{tr}(X(t))$','Interpreter','latex');
title(ax,sprintf('Switched system with $\\bar T=%.3f$',Tbar),'Interpreter','latex');
mvst_savepdf(fig,fullfile(figdir,'sw_stabz_sos.pdf'));

% ---------------- data macros ----------------
w = mvst_texdata(fullfile(figdir,'data','sw_stabz_sos.tex'));
w.num('SwStabzTbar', Tbar);
w.num('SwStabzSigma', sigma);
w.num('SwStabzBeta', beta);
w.num('SwStabzJ', jfac);
w.num('SwStabzKoneA', K1s(1));  w.num('SwStabzKoneB', K1s(2));
w.num('SwStabzKtwoA', K2s(1));  w.num('SwStabzKtwoB', K2s(2));
w.num('SwStabzRadAt', radAt);
w.close();
fprintf('  wrote sw_stabz_sos.pdf and data/sw_stabz_sos.tex\n');
end

% =========================================================================
function out = synth(A1,A2,B,sigma,B1,Jsw,Tbar)
%SYNTH  Maximize the common slack for a given minimum dwell-time.
n = size(A1,1);
pvar th; sl = dpvar('sl');
prog = sosprogram(th);  prog = sosdecvar(prog, sl);
[prog,Y1] = sospolymatrixvar(prog, monomials(th,0:2), [n n], 'symmetric');
[prog,Y2] = sospolymatrixvar(prog, monomials(th,0:2), [n n], 'symmetric');
[prog,U1] = sospolymatrixvar(prog, monomials(th,0:2), [1 n]);
[prog,U2] = sospolymatrixvar(prog, monomials(th,0:2), [1 n]);
[prog,S1] = sospolymatrixvar(prog, monomials(th,0), [2*n 2*n], 'symmetric');
[prog,S2] = sospolymatrixvar(prog, monomials(th,0), [2*n 2*n], 'symmetric');
[prog,L1] = sospolymatrixvar(prog, monomials(th,0), [n n], 'symmetric');
[prog,L2] = sospolymatrixvar(prog, monomials(th,0), [n n], 'symmetric');
gt = th*(1-th);
prog = flowblk(prog, A1,B,sigma,B1, Y1,U1,S1,L1, sl,gt,th,Tbar,n);
prog = flowblk(prog, A2,B,sigma,B1, Y2,U2,S2,L2, sl,gt,th,Tbar,n);
Y1_0 = subs(Y1,th,0); Y1_1 = subs(Y1,th,1);
Y2_0 = subs(Y2,th,0); Y2_1 = subs(Y2,th,1);
% switch blocks (expansive reset Jsw), mode 1 -> 2 and 2 -> 1
prog = sosmatrixineq(prog, -[ -Y1_1, (Jsw*Y1_1).'; Jsw*Y1_1, -Y2_0 ] - sl*eye(2*n));
prog = sosmatrixineq(prog, -[ -Y2_1, (Jsw*Y2_1).'; Jsw*Y2_1, -Y1_0 ] - sl*eye(2*n));
prog = sossetobj(prog, -sl);
o.solver = 'sedumi';  o.params.fid = 0;
prog = sossolve(prog, o);
info = prog.solinfo.info;
assert(~info.pinf && ~info.dinf && ~info.numerr, 'SeDuMi failed at Tbar = %.9g.',Tbar);
out.slack = double(sosgetsol(prog, sl));
out.Y = {sosgetsol(prog,Y1), sosgetsol(prog,Y2)};
out.U = {sosgetsol(prog,U1), sosgetsol(prog,U2)};
out.th = th;  out.Tbar = Tbar;
end

function prog = flowblk(prog, A,B,sigma,B1, Y,U,S,L, sl,gt,th,Tbar,n)
AY = A*Y + B*U;  V = sigma*Y + B1*U;
% The feedback and Y are constant for tau >= Tbar.
frozen = subs([AY+AY.' V.'; V -Y],th,1);
prog = sosmatrixineq(prog,-frozen-sl*eye(2*n));
Phi = [ -(1/Tbar)*diff(Y,th) + (AY+AY.') , V.' ;
         V                               , -Y  ];
prog = sosmatrixineq(prog, -Phi - sl*eye(2*n) - gt*S);   prog = sosmatrixineq(prog, S);
prog = sosmatrixineq(prog, Y - 1e-3*eye(n) - gt*L);      prog = sosmatrixineq(prog, L);
[prog,R] = sospolymatrixvar(prog, monomials(th,0), [n n], 'symmetric');
prog = sosmatrixineq(prog, eye(n) - Y - gt*R);
prog = sosmatrixineq(prog, R);
end

% =========================================================================
function K = gain_at(sol,m,theta)
Y = double(subs(sol.Y{m},sol.th,theta));
U = double(subs(sol.U{m},sol.th,theta));
K = U/Y;
end

function [radius,tt,trX] = simulate(A1,A2,B,sigma,B1,Jsw,sol,cycles)
% One period consists of mode 1, a reset, mode 2 and a reset.
A = {A1,A2};
n = size(A1,1);
U = mvst_svecbasis(n);
MJ = mvst_liftsym(zeros(n),{Jsw});
steps = 200;
dt = sol.Tbar/steps;
F = zeros(size(MJ,1),size(MJ,2),steps,2);
Psi = eye(size(MJ));
for m = 1:2
    for k = 1:steps
        K = gain_at(sol,m,(k-0.5)/steps);
        M = mvst_liftsym(A{m}+B*K,{sigma*eye(n)+B1*K});
        F(:,:,k,m) = expm(M*dt);
        Psi = F(:,:,k,m)*Psi;
    end
    Psi = MJ*Psi;
end
radius = max(abs(eig(Psi)));

% Include the left and right limits at each switch, including the last.
id = U'*reshape(eye(n),[],1);
sx = id;
tt = zeros(1,1+2*cycles*(steps+1));
trX = zeros(size(tt));
trX(1) = id'*sx;
q = 1;
for c = 1:2*cycles
    m = 1+mod(c-1,2);
    for k = 1:steps
        sx = F(:,:,k,m)*sx;
        q = q+1;
        tt(q) = (c-1+k/steps)*sol.Tbar;
        trX(q) = id'*sx;
    end
    sx = MJ*sx;
    tt(q+1) = tt(q);
    trX(q+1) = id'*sx;
    q = q+1;
end
end

function result = ex_stabz_sdrange()
%EX_STABZ_SDRANGE  Aperiodic sampling with a held input and diffusion.
% Solve the scheduled and constant-gain problems on two distinct windows.
% Compare periodic radii on a grid. Separately verify a common quadratic
% form over the entire interval [0.01,0.49] for the constant gains.
% Evaluate the scheduled gains with scheduled.KJfun and wideScheduled.KJfun.
gc = mvst_gemcolors(); mvst_latexdefaults();
figdir = mvst_figdir();
A = [0 1; 2 0.1]; B = [0; 1]; Ac = 0.2*eye(2);
B1 = 0.1*[0; 1];                 % input selector actuating the diffusion channel
Tc = 0.25;                       % center period
deg = 4;                         % timer polynomial degree
plant = struct('A',A,'Bu',B,'Ac',Ac,'Bc',B1);

fprintf('\n==== range sampled-data synthesis: scheduled vs constant refresh gain ====\n');
fprintf('A=[%g %g;%g %g] B=[%g;%g] Ac=0.2 I2 B1=0.1[0;1] Tc=%g deg=%d\n', ...
    A(1,1),A(1,2),A(2,1),A(2,2),B(1),B(2),Tc,deg);

solve = @(h,mode) mvst_stabz_sd_range(plant, ...
    struct('Tmin',Tc-h,'Tmax',Tc+h,'mode',mode,'deg',deg));

% The augmented drift has a positive eigenvalue. The frozen inequality
% would give 2*lambda*v'*Y*v <= 0 for its left eigenvector v, impossible
% for Y > 0. Use the frozen formulation only at zero window width.
assert(max(real(eig([A B;zeros(1,3)]))) > 0);
r0 = solve(0,'constant');
require_solution(r0);
Kconst = r0.KJfun(Tc);
halfs = [0 .025 .05 .075 .1 .225];
slkS = zeros(size(halfs)); slkX = slkS;
for i = 1:numel(halfs)
    h = halfs(i);
    scheduled = solve(h,'scheduled');
    fixed = solve(h,'slack');
    require_solution(scheduled);
    require_solution(fixed);
    slkS(i) = scheduled.slack;
    slkX(i) = fixed.slack;
    fprintf('h=%.3f, scheduled slack %.8g, constant gain with slack variable %.8g\n', ...
        h,slkS(i),slkX(i));
    if h == .05
        rS = scheduled;
        rX = fixed;
    end
end
assert(abs(slkS(1)-r0.slack)<1e-4 && slkX(1)>=r0.slack-1e-6);
hrep = .05;
Tmin = Tc-hrep; Tmax = Tc+hrep;
KsMin = rS.KJfun(Tmin); KsTc = rS.KJfun(Tc); KsMax = rS.KJfun(Tmax);
Kslack = rX.KJfun(Tc);
result = struct('periodic',r0,'scheduled',rS,'fixed',rX, ...
    'wideScheduled',scheduled,'wideFixed',fixed);
fprintf('Wider window [%.3f,%.3f], recomputed constant gain [%s]\n', ...
    fixed.Tmin,fixed.Tmax,num2str(fixed.KJ,' %.8f'));
gains = [Kconst; Kslack; fixed.KJ];
result.margin = verify_constant_gains([A B;zeros(1,3)],[Ac B1;zeros(1,3)],gains);
fprintf('Common P on [0.01,0.49], minimum eigenvalue for the coefficients %.8g\n',result.margin);

radS = grid_radius(A,B,Ac,B1,rS.KJfun,Tmin,Tmax);
radC = grid_radius(A,B,Ac,B1,r0.KJfun,Tmin,Tmax);
radX = grid_radius(A,B,Ac,B1,rX.KJfun,Tmin,Tmax);
fprintf('Largest radii on 25 periods in [%.3f,%.3f]: %.6f %.6f %.6f\n', ...
    Tmin,Tmax,radS,radC,radX);
assert(max([radS radC radX])<1,'A periodic check failed.');
fig1 = figure('Color','w','Units','centimeters','Position',[2 2 13 8]);
ax1 = axes(fig1); hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');
plot(ax1,halfs,slkS,'-o','LineWidth',1.6,'Color',gc.order(1,:));
plot(ax1,halfs,slkX,'-s','LineWidth',1.6,'Color',gc.order(2,:));
plot(ax1,0,r0.slack,'x','LineWidth',2,'MarkerSize',10,'Color',gc.onyx);
xlabel(ax1,'Window half-width $h$','Interpreter','latex');
ylabel(ax1,'Computed jump slack'); xlim(ax1,[-.007 .235]);
lg=legend(ax1,{'Scheduled','Constant gain','Frozen certificate'},'Location','northoutside','Orientation','horizontal','Box','off');
lg.ItemTokenSize = [17 12];
mvst_savepdf(fig1, fullfile(figdir,'stabz_sdrange_slack.pdf'));

fig2 = figure('Color','w','Units','centimeters','Position',[2 2 14 14]);
tl = tiledlayout(fig2,3,1,'TileSpacing','compact','Padding','compact');
thg = linspace(Tmin,Tmax,80);
Ks = cell2mat(arrayfun(@(t) rS.KJfun(t),thg','UniformOutput',false));
labels = {'$K_{J,x_1}$','$K_{J,x_2}$','$K_{J,u}$'};
for j = 1:3
    ax = nexttile(tl); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    plot(ax,thg,Ks(:,j),'LineWidth',1.6,'Color',gc.order(1,:));
    plot(ax,[Tmin Tmax],Kconst(j)*[1 1],'--','LineWidth',1.6,'Color',gc.order(2,:));
    plot(ax,[Tmin Tmax],Kslack(j)*[1 1],':','LineWidth',2,'Color',gc.onyx);
    ylabel(ax,labels{j},'Interpreter','latex'); xlim(ax,[Tmin Tmax]);
    y = [Ks(:,j);Kconst(j);Kslack(j)];
    dy = max(max(y)-min(y),1e-6);
    ylim(ax,[min(y)-0.06*dy max(y)+0.06*dy]);
    if j==1
        lg=legend(ax,{'Scheduled','Periodic design','Constant gain'},'Orientation','horizontal','Box','off');
        lg.Layout.Tile='north';
    end
end
xlabel(ax,'Elapsed period $\theta$','Interpreter','latex');
mvst_savepdf(fig2,fullfile(figdir,'stabz_sdrange_gain.pdf'));

% ---------------- data macros ----------------
w = mvst_texdata(fullfile(figdir,'data','ex_stabz_sdrange.tex'));
w.num('StabzSdrTc',   Tc);
w.num('StabzSdrDeg',  deg);
% Legacy keys for earlier editions denote tested widths only.
w.num('StabzSdrCritSched', halfs(end));
w.num('StabzSdrCritConst', 0);
w.num('StabzSdrGap',       halfs(end));
w.num('StabzSdrRepHalf',   hrep);
w.num('StabzSdrTmin',      Tmin);
w.num('StabzSdrTmax',      Tmax);
w.num('StabzSdrSlackSched', rS.slack);
w.mat('StabzSdrKsTmin', KsMin);
w.mat('StabzSdrKsTc',   KsTc);
w.mat('StabzSdrKsTmax', KsMax);
w.mat('StabzSdrKconst', Kconst);
w.num('StabzSdrRadSched', radS);
w.num('StabzSdrRadConst', radC);
w.num('StabzSdrConstExact', halfs(end));
% slack (dilated constant-gain, period-dependent certificate) mode
w.num('StabzSdrCritSlack',  halfs(end));
w.num('StabzSdrSlackSlack', rX.slack);
w.mat('StabzSdrKslack',     Kslack);
w.num('StabzSdrRadSlack',   radX);
w.close();
fprintf('   wrote stabz_sdrange_slack.pdf, stabz_sdrange_gain.pdf and data/ex_stabz_sdrange.tex\n');
end

function require_solution(r)
assert(r.feas && r.solverInfo.numerr==0 && ...
    all(isfinite(r.KJfun(r.Tmin))) && all(isfinite(r.KJfun(r.Tmax))), ...
    'No reliable %s solution on [%.6g,%.6g].',r.mode,r.Tmin,r.Tmax);
end

function margin = verify_constant_gains(A,C,gains)
% Check the polynomial coefficients for the three constant gains.
% Use the Frobenius norm to bound the Taylor remainder uniformly.
P = [63250 44633 14002;44633 32755 10108;14002 10108 3995];
a = 0.01; b = 0.49; N = 20;
x = b*(2*norm(A,'fro')+norm(C,'fro')^2);
assert(min(eig(P))>0 && x<2.45);
assert(trace(P)*25*exp(x)*x^(N+1)/factorial(N+1) < 1e-4);
margin = Inf;
% Convexity in the gain extends the exact exponential inequality from
% the eight vertices of each rounding box to all its points.
for row = 1:size(gains,1)
    center = round(gains(row,:),3);
    for k = 0:7
        K = center+0.0005*(2*bitget(k,1:3)-1);
        G = [eye(2) zeros(2,1);K];
        assert(norm(G,'fro')^2<25);
        D = zeros(3,3,N+1);
        D(:,:,1) = P-eye(3);
        X = G'*P*G;
        for j = 0:N
            for i = 0:j
                D(:,:,i+1) = D(:,:,i+1)-nchoosek(j,i)*a^(j-i)*(b-a)^i*X;
            end
            X = (A'*X+X*A+C'*X*C)/(j+1);
        end
        for i = 0:N
            H = zeros(3);
            for j = 0:i
                H = H+(nchoosek(i,j)/nchoosek(N,j))*D(:,:,j+1);
            end
            margin = min(margin,min(eig((H+H')/2)));
        end
    end
end
assert(isfinite(margin) && margin>1e-6,'Common quadratic check failed.');
end

function rad = grid_radius(A,B,Ac,B1,KJfun,Tmin,Tmax)
n = size(A,1); m = size(B,2); N = n+m;
Atil  = [A B; zeros(m,N)];
Actil = [Ac B1; zeros(m,N)];
J0    = [eye(n) zeros(n,m); zeros(m,N)];
BJ    = [zeros(n,m); eye(m)];
Mf = mvst_liftsym(Atil, {Actil});
Ud = mvst_svecbasis(N);
Ts = linspace(Tmin, Tmax, 25);
rad = 0;
for T = Ts
    K = KJfun(T);
    G  = J0 + BJ*K;
    MJ = Ud' * kron(G,G) * Ud;
    rad = max(rad, max(abs(eig(MJ*expm(T*Mf)))));
end
end

%% EX_GAME_SWITCHED  Two frozen games and a switched gain bound.
%  The algebraic tests concern constant schedules. For the switched
%  system verify a separate bound using fixed gains in each mode and
%  continuous piecewise affine storage matrices, constant after Td.
%  Panel (b) uses horizon 12 in mode 1. The dashed line gives the
%  larger of the two frozen estimates.
mvst_latexdefaults(); gc = mvst_gemcolors();
A1 = [0 1;-2 -1]; A2 = [0 1;-1 -2];
Bu = [0;1]; Bw = [1;0]; Dwc = {0.1*Bw};
Q = eye(2); Ru = 1; Td = 0.5;
[gstar1,~,~] = mvst_game_gamma_ct(A1,Bu,Bw,Q,Ru,[],{},Dwc,1e-6);
[gstar2,~,~] = mvst_game_gamma_ct(A2,Bu,Bw,Q,Ru,[],{},Dwc,1e-6);
gstar = max(gstar1,gstar2);
gam = 1.2*gstar;
assert(gam >= 2.095 && gam <= 2.098, 'Design level outside the verified interval.');
A = {A1,A2};
levels = [gstar1 gstar2];
Kfixed = zeros(2,2);
for i = 1:2
    [~,Ki,Wi] = frozen(A{i},Bu,Bw,Q,Ru,gam,Dwc);
    if i == 1
        Ku = Ki; Kw = Wi;
    end
    [~,Ktrial] = frozen(A{i},Bu,Bw,Q,Ru,1.76,Dwc);
    Kfixed(i,:) = round(Ktrial,4);
    fprintf('Mode %d: estimate %.8f, at %.8f Ku = %s, Kw = %s, min eig %.7f\n', ...
        i, levels(i), gam, mat2str(Ki,7), mat2str(Wi,7), ...
        min(eig(Q - gam^2*Wi.'*Wi)));
end
assert(isequal(Kfixed,[-0.5677 -0.8000;-1.6477 -1.0303]),'Check rounded gains.');
gstarDT = 1.83;
margin = verify_storage(A,Bu,Bw,Dwc{1},Kfixed,Td,gstarDT);
fprintf('Switched game: fixed gains %s, bound %.2f, minimum margin %.8g\n', ...
    mat2str(Kfixed),gstarDT,margin);
% ----- export data macros to LaTeX -----
w = mvst_texdata(fullfile(mvst_figdir(),'data','game_sw.tex'));
w.mat('GAswOne',A1); w.mat('GAswTwo',A2);
w.mat('GBu',Bu);     w.mat('GBw',Bw);
w.num('GGamSw',gstar);
w.num('GGamSwDT',gstarDT,2); w.num('GTdSw',Td);
w.mat('GKuSw',Ku);   w.mat('GKwSw',Kw);
w.close();

% ----- figure 1: convergence of the game value P_T(0) (mode 1) -----
Tg = linspace(0.1,8,40); P0 = zeros(2,2,numel(Tg));
for k = 1:numel(Tg)
    [tk,Ptk] = mvst_game_dre_ct(A1,Bu,Bw,Q,Ru,gam,[0 Tg(k)],[],[],{},Dwc);
    assert(tk(1) < 1e-8 && all(isfinite(Ptk(:))));
    P0(:,:,k) = Ptk(:,:,1);
end
game_conv_fig(Tg, P0, ...
    'Switched game: convergence of the game value $P_T(0)$', ...
    fullfile(mvst_figdir(),'ex_game_switched_conv.pdf'), gc);

% ----- figure 2: horizon-12 trace versus gamma (mode 1) -----
gg = linspace(1.02*gstar, 3*gstar, 40); vv = zeros(size(gg));
for k = 1:numel(gg)
    [tk,Ptk] = mvst_game_dre_ct(A1,Bu,Bw,Q,Ru,gg(k),[0 12],[],[],{},Dwc);
    assert(tk(1) < 1e-8 && all(isfinite(Ptk(:))));
    vv(k) = trace(Ptk(:,:,1));
end
game_val_fig(gg, vv, gstar, ...
    'Switched game value vs.\ disturbance level $\gamma$', ...
    fullfile(mvst_figdir(),'ex_game_switched_val.pdf'), gc);

% ----- combined 2-up: value mode 1 for varying horizons and disturbance levels -----
figc = figure('Color','w','Units','centimeters','Position',[2 2 14 15]);
tlc = tiledlayout(figc,2,1,'TileSpacing','compact','Padding','compact');
game_conv_ax(nexttile(tlc), Tg, P0, '(a) Constant mode 1', gc);
game_val_ax(nexttile(tlc), gg, vv, gstar, '(b) Constant mode 1, $T=12$', gc);
mvst_savepdf(figc, fullfile(mvst_figdir(),'ex_game_switched_combined.pdf'));

% ========================================================================
function game_conv_fig(Tg, P0, ttl, fname, gc)
%GAME_CONV_FIG  Standalone wrapper around GAME_CONV_AX.
fig = figure('Color','w','Units','centimeters','Position',[2 2 12 9]);
game_conv_ax(axes(fig), Tg, P0, '', gc);
mvst_savepdf(fig, fname);
end

% ========================================================================
function game_conv_ax(ax, Tg, P0, ttl, gc)
%GAME_CONV_AX  Plot the distinct entries of the game value P_T(0) vs horizon T.
hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h(1) = plot(ax, Tg, reshape(P0(1,1,:),1,[]), '-o', 'LineWidth',1.8, ...
            'MarkerSize',3, 'Color',gc.order(1,:));
h(2) = plot(ax, Tg, reshape(P0(1,2,:),1,[]), '-s', 'LineWidth',1.8, ...
            'MarkerSize',3, 'Color',gc.order(2,:));
h(3) = plot(ax, Tg, reshape(P0(2,2,:),1,[]), '-^', 'LineWidth',1.8, ...
            'MarkerSize',3, 'Color',gc.order(3,:));
xlabel(ax,'$T$','Interpreter','latex');
ylabel(ax,'entries of $P_T(0)$','Interpreter','latex');
lg = legend(ax, h, {'$P_{11}$','$P_{12}$','$P_{22}$'}, ...
            'Interpreter','latex','Orientation','horizontal', ...
            'Location','southoutside');
set(lg,'Box','off'); set(ax,'FontSize',11);
if ~isempty(ttl); title(ax, ttl, 'Interpreter','latex','FontWeight','normal'); end
end

% ========================================================================
function game_val_fig(gg, vv, gstar, ttl, fname, gc)
%GAME_VAL_FIG  Standalone wrapper around GAME_VAL_AX.
fig = figure('Color','w','Units','centimeters','Position',[2 2 12 9]);
game_val_ax(axes(fig), gg, vv, gstar, '', gc);
mvst_savepdf(fig, fname);
end

% ========================================================================
function game_val_ax(ax, gg, vv, gstar, ttl, gc)
%GAME_VAL_AX  Horizon-12 trace and the larger frozen-mode estimate.
hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h(1) = plot(ax, gg, vv, '-', 'LineWidth',1.8, 'Color',gc.order(1,:));
h(2) = xline(ax, gstar, '--', 'LineWidth',1.8, 'Color',[0.5 0.5 0.5]);
xlim(ax, [gstar - 0.03*(gg(end)-gstar), gg(end)]);   % curve fills the axis
xlabel(ax,'$\gamma$','Interpreter','latex');
ylabel(ax,'$\mathrm{tr}(P_{12}(0))$','Interpreter','latex');
lg = legend(ax, h, {'$\mathrm{tr}(P_{12}(0))$','larger frozen estimate'}, ...
            'Interpreter','latex','Orientation','horizontal', ...
            'Location','southoutside');
set(lg,'Box','off'); set(ax,'FontSize',11);
if ~isempty(ttl); title(ax, ttl, 'Interpreter','latex','FontWeight','normal'); end
end

function [P,K,W] = frozen(A,Bu,Bw,Q,Ru,g,Dwc)
[t,Pt,Ku,Kw] = mvst_game_dre_ct(A,Bu,Bw,Q,Ru,g,[0 80],[],1e-10,{},Dwc);
assert(t(1) < 1e-8 && all(isfinite(Pt(:))), 'Incomplete frozen game integration.');
P = Pt(:,:,1); K = Ku(:,:,1); W = Kw(:,:,1);
F = A.'*P + P*A + Q + P*Bu*K + P*Bw*W;
assert(norm(F) < 1e-7 && g^2 > Dwc{1}.'*P*Dwc{1}, 'Check the algebraic equation.');
Ac = A + Bu*K + Bw*W;
C = Dwc{1}*W;
assert(max(real(eig(kron(eye(2),Ac)+kron(Ac,eye(2))+kron(C,C)))) < 0);
end

function margin = verify_storage(A,Bu,Bw,D,K,Td,g)
% Rows are the 11, 12 and 22 entries at the five knots.
V = {[370381 160296 185733;401444 178425 196123;433967 194873 204157;
      465671 208205 209353;494212 217357 211699]/1e5, ...
     [488610 229512 183621;503545 252438 219205;527982 288129 271502;
      566306 341795 346629;623841 419548 451496]/1e5};
P = zeros(2,2,5,2);
for i = 1:2
    for j = 1:5
        v = V{i}(j,:);
        P(:,:,j,i) = [v(1) v(2);v(2) v(3)];
    end
end
margin = inf;
for i = 1:2
    Ac = A{i} + Bu*K(i,:);
    jump = P(:,:,5,i) - P(:,:,1,3-i);
    margin = min(margin,min(eig(jump)));
    for j = 1:5
        if j < 5
            slope = (P(:,:,j+1,i)-P(:,:,j,i))/(Td/4);
        else
            slope = zeros(2);
        end
        for k = j:min(j+1,5)
            S = P(:,:,k,i);
            F = slope + Ac.'*S + S*Ac + eye(2) + K(i,:).'*K(i,:);
            M = [F S*Bw;Bw.'*S D.'*S*D-g^2];
            margin = min([margin; eig(S); eig(-M)]);
        end
    end
end
assert(margin > 0.002, 'The switched storage inequalities failed.');
end

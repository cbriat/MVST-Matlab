function [t, Pt, Kut, Kwt] = mvst_game_dre_ct_poisson(A, Bu, Bw, Cc, Jc, lam, Q, Ru, gam, tspan, Pterm, reltol, BuJc, BwJc, Rdc)
%MVST_GAME_DRE_CT_POISSON  Backward game (HJI) Riccati for GBM+Poisson systems.
%   Same as MVST_GAME_DRE_CT but with the multiplicative-noise term
%   sum_l Cc{l}'P Cc{l} and the Poissonian jump-rate term added to the flow.
%
%   STATE-ONLY JUMP (default, BuJc/BwJc/Rdc omitted or empty), reset x -> J_r x:
%     -Pdot = A'P + P A + sum_l Cc{l}'P Cc{l} + sum_r lam_r (Jc{r}'P Jc{r} - P)
%             + Q - P Bu Ru^{-1} Bu' P + (1/gam^2) P Bw Bw' P.
%
%   JUMP WITH BOTH PLAYERS' CHANNELS (BuJc,BwJc,Rdc supplied as cells, one
%   entry per jump map r), reset x -> J_r x + BuJ_r u_J + BwJ_r w_J: at each
%   Poisson event the players solve a STATIC ISAACS SADDLE, minimizer over the
%   jump control u_J (weight Rd_r > 0), maximizer over the jump disturbance w_J
%   (weight -gam^2 I).  With B_r = [BuJ_r, BwJ_r] and D_r = blkdiag(Rd_r,
%   -gam^2 I), the saddle value uses the reduced post-jump operator
%     Phat_r = P - P B_r (B_r'P B_r + D_r)^{-1} B_r'P ,
%   and the jump-rate term becomes sum_r lam_r (Jc{r}'Phat_r Jc{r} - P).  The
%   numerical test requires a positive control block and a negative
%   disturbance block at the integration nodes. The routine raises an
%   error on incomplete integration or a failed pivot check. Such failure
%   by itself says nothing about attainment in the game.
%
%   Returns increasing times t, Pt(:,:,k)=P(t(k)), and the flow gains
%   Ku = -Ru^{-1}Bu'P and Kw = gam^{-2}Bw'P.
%
%   See also MVST_GAME_DRE_CT, MVST_GAME_GAMMA_CT_POISSON, MVST_DRE_CT_POISSON.
if nargin < 11 || isempty(Pterm), Pterm = zeros(size(A,1)); end
if nargin < 12 || isempty(reltol), reltol = 1e-8; end
if nargin < 13, BuJc = {}; end
if nargin < 14, BwJc = {}; end
if nargin < 15, Rdc = {}; end
[t,Pt,ok] = mvst_game_poisson_arc(A,Bu,Bw,Cc,Jc,lam,Q,Ru,gam,tspan, ...
    Pterm,reltol,BuJc,BwJc,Rdc,0,inf);
if ~ok
    error('mvst:game_dre_ct_poisson:integration', ...
        'The integration or a jump pivot test failed on the requested horizon.');
end
n = size(A,1);
nt = numel(t);
Kut = zeros(size(Bu,2),n,nt); Kwt = zeros(size(Bw,2),n,nt);
for k = 1:nt
    P = Pt(:,:,k);
    Kut(:,:,k) = -(Ru\(Bu.'*P));
    Kwt(:,:,k) = (1/gam^2)*(Bw.'*P);
end

end

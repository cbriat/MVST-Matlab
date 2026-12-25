function [gstar, lo, out] = mvst_game_gamma_sd_held(A, Bu, Bw, Q, Ru, Tp, Dwc, relgap, Nmax)
%MVST_GAME_GAMMA_SD_HELD  Estimate the stabilizing level of the held-input game.
%   [GSTAR,LO,OUT] = MVST_GAME_GAMMA_SD_HELD(A,BU,BW,Q,RU,TP,DWC,RELGAP,NMAX)
%   bisects using the numerical tests of MVST_GAME_SD_HELD. OUT is the
%   solution at the accepted GSTAR. LO is the last rejected trial, or
%   zero if all trials passed. Failure does not prove infeasibility.
%   Stop at relative width RELGAP (default 1e-6) or after 100 bisections.
%   NMAX limits the iteration for each level (default 5000).
%   See also MVST_GAME_SD_HELD, MVST_GAME_GAMMA_CT.
if nargin < 7; Dwc = []; end
if nargin < 8 || isempty(relgap); relgap = 1e-6; end
if nargin < 9 || isempty(Nmax); Nmax = 5000; end
feas = @(g) mvst_game_sd_held(A, Bu, Bw, Q, Ru, g, Tp, Dwc, Nmax);
validateattributes(relgap,{'numeric'},{'real','scalar','positive','<',1});
lo = 0; hi = sqrt(norm(Q))*max([1,norm(Bw),norm(Dwc)]);
if hi==0, hi = 1; end
for it = 1:60
    o = feas(hi); if o.ok; out = o; break; end
    lo = hi; hi = 1.6*hi;
    if it == 60; error('mvst:game_gamma_sd_held:nohi', 'No level passed the numerical tests.'); end
end
for it = 1:100
    if hi-lo <= relgap*hi; break; end
    mid = 0.5*(lo + hi);
    o = feas(mid);
    if o.ok; hi = mid; out = o; else; lo = mid; end
end
gstar = hi;
end

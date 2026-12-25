function [gstar, Pinf, info] = mvst_game_gamma_ct_poisson(A, Bu, Bw, Cc, Jc, lam, Q, Ru, Tlong, BuJc, BwJc, Rdc, rtol, threl)
%MVST_GAME_GAMMA_CT_POISSON  Finite-horizon estimate for Poisson games.
%   Integrate the game Riccati equation from zero terminal weight over
%   Tlong (default 30). Jc and lam give the resets and rates. Optional
%   cells BuJc, BwJc and Rdc specify the two jump inputs and control
%   weights. Use empty cells for absent inputs. See MVST_GAME_DRE_CT_POISSON.
%
%   GSTAR is a numerically accepted upper trial. PINF is the matrix at
%   the initial time for that trial. INFO.lo is the last rejected trial
%   or zero if none was rejected. The tests require complete integration,
%   norm below 1e6 in the original coordinates and at most 1e12 in
%   scaled coordinates, and strict jump signs at the integration nodes.
%   INFO.converged indicates whether the requested width was reached.
%   RTOL sets the relative width of the search (default 1e-3). With an
%   explicit RTOL, the default lower margin on the disturbance pivot
%   divided by gamma^2 is 1e-6. Set THREL to choose a different margin.
%   Without RTOL or THREL only a strict positive pivot is required.
%   INFO.thetaMin gives the smallest sampled disturbance pivot at GSTAR.
%   Failure to find an accepted upper trial raises an error. Rejection
%   does not establish infeasibility or bound the infinite-horizon level.
%
%   See also MVST_GAME_DRE_CT_POISSON, MVST_GAME_GAMMA.
if nargin < 9 || isempty(Tlong), Tlong = 30; end
if nargin < 10, BuJc = {}; end
if nargin < 11, BwJc = {}; end
if nargin < 12, Rdc = {}; end
if nargin < 13 || isempty(rtol)
    rtol = 1e-3; mode = 'legacy'; defaultMargin = 0;
else
    mode = 'longhorizon'; defaultMargin = 1e-6;
end
if nargin < 14 || isempty(threl), threl = defaultMargin; end
validateattributes(Tlong,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(rtol,{'numeric'},{'real','scalar','finite','>=',eps,'<',1});
validateattributes(threl,{'numeric'},{'real','scalar','finite','nonnegative','<',1});
terminal = zeros(size(A,1));
lo = 0; hi = 1;
for k = 1:60
    [ok,Pinf,th] = trial(hi);
    if ok, break; end
    lo = hi; hi = 2*hi;
end
if ~ok
    error('mvst:game_gamma_ct_poisson:nohi','No level passed the finite-horizon tests.');
end
for k = 1:120
    if hi-lo<=rtol*hi, break; end
    mid = lo+(hi-lo)/2;
    if mid==hi || mid==lo, break; end
    [ok,P,theta] = trial(mid);
    if ok
        hi = mid; Pinf = P; th = theta;
    else
        lo = mid;
    end
end
gstar = hi;
info = struct('lo',lo,'hi',hi,'threl',threl,'thetaMin',th,'mode',mode, ...
    'converged',hi-lo<=rtol*hi);

    function [pass,X,minimum] = trial(g)
        [~,Y,pass,minimum] = mvst_game_poisson_arc(A,Bu,Bw,Cc,Jc,lam,Q,Ru, ...
            g,[0 Tlong],terminal,1e-10,BuJc,BwJc,Rdc,threl,1e6);
        X = [];
        if pass, X = Y(:,:,1); end
    end
end

function gam = mvst_l2gain_ct(A, Bw, C, Dw, Cc, Dwc)
%MVST_L2GAIN_CT  Continuous-time L2-gain (H-infinity norm) by bisection.
%   GAM = MVST_L2GAIN_CT(A,BW,C,DW) returns the L2-gain (i.e. the
%   H-infinity norm) of the LTI system
%        xdot = A x + Bw w,   z = C x + Dw w,
%   with A Hurwitz.  No Control System Toolbox is used: the test
%   "gain < gamma" is the standard Hamiltonian imaginary-eigenvalue
%   test of the bounded-real lemma.
%
%   For a trial gamma > norm(Dw), with R = gamma^2 I - Dw'Dw (pos. def.),
%        H = [ A + Bw R^{-1} Dw' C ,            Bw R^{-1} Bw'        ;
%             -(C'C + C' Dw R^{-1} Dw' C) ,  -(A + Bw R^{-1} Dw' C)' ].
%   The gain is strictly below gamma iff H has no imaginary eigenvalue.
%   The search starts at norm(Dw) and requires a feasible upper bound.
%   It returns the tested upper endpoint to absolute tolerance 1e-4 or
%   the precision of the endpoints. The eigenvalue test is numerical.
%
%   Works uniformly for SISO and MIMO via matrix operations.
%
%   GAM = MVST_L2GAIN_CT(A,BW,C,DW,CC,DWC) additionally accepts the
%   state-multiplicative and disturbance-multiplicative Brownian channels of
%   the diffusion system
%        dx = (A x + Bw w)dt + sum_l (Cc{l} x + Dwc{l} w) dW_l,   z = C x + Dw w,
%   as 1 x q cells CC (state noise) and DWC (disturbance noise; empty entries
%   or a shorter cell are padded with zeros).  When either cell is non-empty the
%   MEAN-SQUARE L2-gain is returned through the exact stochastic bounded-real
%   shooting Riccati (MVST_L2GAIN_CT_POISSON with no jumps): the deterministic
%   Hamiltonian test above no longer applies once multiplicative noise is
%   present.  With CC and DWC absent or empty the deterministic path is taken
%   unchanged (identical output to the four-argument call).
%
%   Example:
%       gam = mvst_l2gain_ct([-1 1; 0 -2], [1;0], [1 0], 0);
%       gam = mvst_l2gain_ct([0 1;-2 -1], [0;1], [1 0], 0.5, {0.15*eye(2)});
%
%   See also MVST_L2GAIN, MVST_L2GAIN_CT_POISSON, MVST_L2GAIN_CT_MJLS,
%   MVST_DISS_PT_CT, MVST_PASSIVITY_CT.
if nargin < 5; Cc  = {}; end
if nargin < 6; Dwc = {}; end
if ~iscell(Cc);  Cc  = tocell3(Cc);  end
if ~iscell(Dwc); Dwc = tocell3(Dwc); end
hasNoise = anynz(Cc) || anynz(Dwc);   % all-zero channels stay on the exact path
if hasNoise
    % Multiplicative noise present: route to the exact mean-square backend.
    % (Same Ci' Si Ci fold as the Poisson class, with no spontaneous jumps.)
    if size(A,1) ~= size(A,2)
        error('mvst:l2gain_ct:notSquare', 'A must be square; got %d x %d.', size(A,1), size(A,2));
    end
    n = size(A,1); m = size(Bw,2);
    if isempty(Dwc); Dwc = repmat({zeros(n,m)}, 1, numel(Cc)); end
    if numel(Dwc) < numel(Cc); Dwc(end+1:numel(Cc)) = {zeros(n,m)}; end
    % Pad the state channels to the disturbance channels as well (fix
    % 2026-10-04): with CC = {} and DWC nonempty the backend loops over
    % numel(CC) and silently dropped every disturbance-multiplicative channel.
    if numel(Cc) < numel(Dwc); Cc(end+1:numel(Dwc)) = {zeros(n)}; end
    if isempty(Dw) || (isscalar(Dw) && Dw == 0); Dw = zeros(size(C,1), m); end
    gam = mvst_l2gain_ct_poisson(A, Bw, C, Dw, Cc, Dwc, {}, [], {});
    return;
end
if size(A,1) ~= size(A,2)
    error('mvst:l2gain_ct:notSquare', 'A must be square; got %d x %d.', size(A,1), size(A,2));
end
if size(Bw,1) ~= size(A,1)
    error('mvst:l2gain_ct:dim', 'BW must have %d rows to match A.', size(A,1));
end
if size(C,2) ~= size(A,1)
    error('mvst:l2gain_ct:dim', 'C must have %d columns to match A.', size(A,1));
end
% Internal stability is a hypothesis of the bounded-real test.
if any(real(eig(A)) >= 0)
    error('mvst:l2gain_ct:unstable','The deterministic gain test requires a Hurwitz matrix A.');
end
nz  = size(C,1);    % number of performance outputs z (rows of C, Dw)
nw  = size(Bw,2);   % number of disturbance inputs w (cols of Bw, Dw)

% Normalise the feedthrough Dw to an nz x nw matrix.  Callers routinely pass
% the scalar 0 as shorthand for "no feedthrough"; expand it here so the
% bounded-real R block below is sized by the disturbance count nw (NOT nz).
if isempty(Dw) || (isscalar(Dw) && Dw == 0)
    Dw = zeros(nz, nw);
end
if ~isequal(size(Dw), [nz nw])
    error('mvst:l2gain_ct:dim', ...
        'DW must be %d x %d (rows of C by cols of BW); got %d x %d.', ...
        nz, nw, size(Dw,1), size(Dw,2));
end
tolBis = 1e-4;
dnorm = norm(Dw);
if ~any(Bw(:)) || ~any(C(:))
    gam = dnorm;
    return
end

% Use the frequency variable s/a. Normalize the input and output matrices
% separately. In these coordinates G(a*s)/g = D + k*E*(s*I-A0)^(-1)*B,
% where D = Dw/g and k = b*c/(a*g). Splitting off powers of two avoids
% overflow in intermediate products when the units differ substantially.
a = max(abs(A(:))); b = max(abs(Bw(:))); c = max(abs(C(:)));
A0 = A/a; B = Bw/b; E = C/c;
[fa,ea] = log2(a); [fb,eb] = log2(b); [fc,ec] = log2(c);

    function ok = feasible(g)
        ok = false;
        if ~isfinite(g) || g <= dnorm
            return
        end
        [fg,eg] = log2(g);
        k = pow2((fb*fc)/(fa*fg),eb+ec-ea-eg);
        if ~isfinite(k) || k <= 0
            return
        end
        D = Dw/g;
        R = eye(nw) - D'*D;
        [U,flag] = chol((R+R')/2);
        if flag ~= 0
            return
        end
        % Split k evenly between B and E. This is a state scaling and
        % leaves the singular values of the transfer matrix unchanged.
        X = B/U;
        Y = (E'*D)/U;
        F = A0 + k*(X*Y');
        H = [F k*(X*X'); -k*(E'*E+Y*Y') -F'];
        if any(~isfinite(H(:)))
            return
        end
        ev = eig(H);
        tol = 64*eps(class(H))*size(H,1);
        if any(~isfinite(ev)) || any(abs(real(ev)) <= tol*abs(ev))
            return
        end
        % A multiple imaginary eigenvalue may split under roundoff.
        % Reject a trial if the transfer at a candidate frequency
        % attains the level, including a possible crossing at zero.
        w = unique([0; imag(ev)]);
        % Two nearby crossings can round toward the outside of the
        % interval on which the gain exceeds g. Test its interior too.
        w = [w; w(1:end-1)/2+w(2:end)/2];
        for ii = 1:numel(w)
            G = D + k*(E*((1i*w(ii)*eye(size(A0))-A0)\B));
            if any(~isfinite(G(:))) || norm(G) >= 1-tol
                return
            end
        end
        ok = true;
    end

% Retain the trial grid used in the examples. The offset places the
% first trial above the feedthrough norm, without assuming infeasibility
% at that trial.
lo = dnorm;
edge = lo+1e-6;
hi = max(2*edge,1);
for kk = 1:60
    if feasible(hi)
        break
    end
    if kk == 60 || hi > realmax(class(hi))/2
        error('mvst:l2gain_ct:nohi','No finite upper bound passed the Hamiltonian test.');
    end
    hi = 2*hi;
end

while hi-lo > tolBis
    mid = edge + (hi-edge)/2;
    if mid <= lo || mid >= hi
        break
    end
    if feasible(mid)
        hi = mid;
    else
        lo = mid;
        edge = mid;
    end
end
gam = hi;
end

% ------------------------------------------------------------------------
function c = tocell3(X)
%TOCELL3  Slice a 3-D array along its 3rd dimension into a row cell.
if iscell(X)
    c = X;
elseif isempty(X)
    c = {};
else
    p = size(X, 3);
    c = cell(1, p);
    for k = 1:p; c{k} = X(:,:,k); end
end
end

% ------------------------------------------------------------------------
function tf = anynz(C)
%ANYNZ  True if a channel cell carries any structurally nonzero matrix.
%   An explicit all-zero channel is treated as absent, so it stays on the
%   deterministic exact path rather than switching to the shooting Riccati.
if ~iscell(C); tf = ~isempty(C) && nnz(C) > 0; return; end
tf = any(cellfun(@(x) ~isempty(x) && nnz(x) > 0, C));
end

function [nu, P] = mvst_isp_margin_ct(A, Bw, C, Dw, Cc, Dwc, opts)
%MVST_ISP_MARGIN_CT  Input-strict-passivity index of a (stochastic) LTI flow.
%   [NU,P] = MVST_ISP_MARGIN_CT(A,BW,C,DW,CC,DWC) estimates the largest
%   index for the supply He(w'z) - nu |w|^2 of the Ito system
%       dx = (A x + Bw w)dt + sum_l (Cc{l} x + Dwc{l} w) dW_l,   z = C x + Dw w.
%   CC and DWC are cells in the same Brownian channel order. Missing
%   trailing channels are zero. The port must be square.
%
%   The constant storage is S = -P >= 0. The routine checks the inequality
%       [ A'P + P A + sum Cc'P Cc , P Bw + sum Cc'P Dwc + C'       ]
%       [        (.)'              , Dw + Dw' - nu I + sum Dwc'P Dwc ] >= 0
%   at the returned index and matrix. NU is a numerical lower bound on
%   the optimum. The routine raises an error if it cannot verify a pair.
%   A nonpositive NU alone does not disprove input strict passivity.
%   If the solve fails to give a verified pair and CC is zero, the routine
%   also tests the lossless equations for the drift. With nonzero DWC,
%   this additional test requires controllability of (A,BW) and retains
%   the diffusion penalty in the input block.
%
%   OPTS.solver selects the SDP backend (default 'sedumi').
%   See also MVST_PASSIVITY_CT, MVST_PASSIVITY, MVST_DISS_SOS.
if nargin < 5 || isempty(Cc);  Cc  = {}; end
if nargin < 6 || isempty(Dwc); Dwc = {}; end
if nargin < 7; opts = struct(); end
if ~iscell(Cc);  Cc  = {Cc};  end
if ~iscell(Dwc); Dwc = {Dwc}; end
n = size(A,1); m = size(Bw,2);
assert(size(C,1) == m, 'mvst:isp_margin_ct:square', ...
    'Passivity needs a square port (size(C,1) == size(Bw,2)).');
if isempty(Dw) || isequal(Dw,0); Dw = zeros(m); end
q = max(numel(Cc), numel(Dwc));
Cc(end+1:q)  = {zeros(n)};
Dwc(end+1:q) = {zeros(n,m)};
checkdata(A,n,n); checkdata(Bw,n,m); checkdata(C,m,n); checkdata(Dw,m,m);
for l = 1:q
    checkdata(Cc{l},n,n); checkdata(Dwc{l},n,m);
end
oo = mvst_opts(opts, true, 'sos');
D = Dw + Dw.';
if ~all(isfinite(D(:)))
    error('mvst:isp_margin_ct:scale','Rescale the feedthrough before solving.');
end
upper = min(eig(D));
if ~any(C(:))
    % S = 0 attains the feedthrough bound, even for an unstable hidden state.
    nu = upper; P = zeros(n); return
end

% Normalize time and the state before solving. No a priori upper bound
% on the storage is needed. A scalar shift removes the feedthrough level.
rate = norm(A,'fro');
for l = 1:q; rate = max(rate,norm(Cc{l},'fro')^2); end
if rate == 0; rate = 1; end
b = norm(Bw,'fro')/rate;
for l = 1:q; b = max(b,norm(Dwc{l},'fro')/sqrt(rate)); end
if b == 0; b = 1; end
c = norm(C,'fro');
gain = c*b;
store = c/(rate*b);
if ~all(isfinite([gain,store,upper])) || min(gain,store) <= 0
    error('mvst:isp_margin_ct:scale','Rescale the system data before solving.');
end

% When the state block vanishes identically the cross block must vanish
% too, i.e., S*B = C'. The least positive semidefinite solution then
% minimizes the diffusion penalty for every input. With no input noise
% the same candidate can attain the feedthrough bound even for Q ~= 0.
B = Bw; a = 2*A(1,1);
scalar = isequal(A,A(1,1)*eye(n));
for l = 1:q
    g = Cc{l}(1,1);
    scalar = scalar && isequal(Cc{l},g*eye(n));
    a = a+g^2; B = B+g*Dwc{l};
end
zeroBlock = scalar && a==0;
inputNoise = any(cellfun(@(X) any(X(:)),Dwc));
if zeroBlock || ~inputNoise
    U = C/c; V = B/(rate*b);
    S = store*(U.'*pinv(U*V)*U);
    [nu,P] = verify(S,upper);
    if ~isempty(P) && (zeroBlock || nu==upper); return; end
    % A lossless realization can require a full-rank storage.
    [~,j] = max(abs(B(:)));
    if B(j)~=0
        Ct = C.';
        [nu,P] = verify((Ct(j)/B(j))*eye(n),upper);
        if ~isempty(P) && nu==upper; return; end
    end
end
if ~zeroBlock
    % Retry slightly inside the cone if a boundary solution fails the
    % check. The first solve also permits singular storage and flow blocks.
    for margin = [0 1e-7]
        th = pvar('th'); nuv = dpvar('nuv');
        prog = sosprogram(th); prog = sosdecvar(prog, nuv);
        [prog, Pv] = sospolymatrixvar(prog, monomials(th,0), [n n], 'symmetric');
        [Q,Y,W] = blocks(Pv,A/rate,Bw/(rate*b),C/c,(D-upper*eye(m))/gain, ...
                         Cc,Dwc,sqrt(rate),b);
        CM = [Q, Y; Y.', W-nuv*eye(m)];
        prog = sosmatrixineq(prog, CM-margin*eye(n+m));
        prog = sosmatrixineq(prog, -Pv-margin*eye(n));
        prog = sossetobj(prog, -nuv);
        [prog, info] = mvst_sossolve(prog, mvst_sosopts(oo));
        if ~(info.pinf==0 && info.dinf==0 && ismember(info.numerr,[0 1])); break; end
        objective = upper + gain*double(sosgetsol(prog, nuv));
        S = -store*double(sosgetsol(prog, Pv));
        [nu,P] = verify(S,objective);
        if ~isempty(P); return; end
    end
end
% The equations S*A = -A'*S and S*Bw = C' imply
% S*A^j*Bw = (-A')^j*C'. In the absence of state diffusion they
% still cancel the state and cross blocks. The verifier subtracts
% sum Dwc'*S*Dwc before selecting the index and checks the full LMI.
if all(cellfun(@(X) ~any(X(:)),Cc))
    S = lossless(A,Bw,C,inputNoise);
    if ~isempty(S)
        [nu,P] = verify(S,upper);
        if ~isempty(P) && (inputNoise || nu==upper); return; end
    end
end
error('mvst:isp_margin_ct:unverified', ...
    'Could not verify the storage and passivity inequality at the computed index.');

    function [v,p] = verify(S,objective)
        v = []; p = [];
        if ~isfinite(objective) || ~isreal(S) || ~all(isfinite(S(:))); return; end
        S = (S+S.')/2;
        if ~psd(S); return; end
        % Recompute the blocks in the original units. The Schur complement
        % bounds the objective for this particular storage matrix.
        [Q,Y,W] = blocks(-S,A,Bw,C,D,Cc,Dwc,1,1);
        Q = (Q+Q.')/2; W = (W+W.')/2;
        if ~psd(Q) || ~all(isfinite([Y;W]),'all'); return; end
        [R,flag] = chol(Q);
        if flag==0
            T = R.'\Y;
            H = W-T.'*T;
        else
            H = W-Y.'*pinv(Q)*Y;
        end
        if ~all(isfinite(H(:))); return; end
        v = min([objective,upper,min(eig((H+H.')/2))]);
        % Guard against roundoff at equality, then verify the entire LMI.
        for backoff = [0 64*eps(max([abs(v),norm(W,'fro'),gain]))]
            if psd([Q Y; Y.' W-(v-backoff)*eye(m)])
                v = v-backoff; p = -S; return
            end
        end
    end
end

function S = lossless(A,B,C,inputNoise)
[n,m] = size(B);
S = [];
if ~any(B(:)); return; end
% Apply the same power-of-two scaling to both sides at each step.
[~,e] = log2(norm(A,'fro'));
F = pow2(A,-e);
X = zeros(n,n*m); Y = X;
X(:,1:m) = B; Y(:,1:m) = C.';
for j = 1:n-1
    cols = (j-1)*m+(1:m);
    X(:,cols+m) = F*X(:,cols);
    Y(:,cols+m) = -F.'*Y(:,cols);
end
if ~all(isfinite([X;Y]),'all'); return; end
[~,R,p] = qr(X,0);
r = sum(abs(diag(R(:,1:n))) > n*eps(abs(R(1,1))));
if r==0; return; end
U = X(:,p(1:r)); V = Y(:,p(1:r));
if r==n
    S = V/U;
    if inputNoise
        % Restrict the extension to the unique lossless candidate.
        S = (S+S.')/2;
        if any(A.'*S+S*A,'all') || any(S*B-C.','all'); S = []; end
    end
elseif ~inputNoise
    % Try the least positive semidefinite solution of S*U = V.
    M = U.'*V;
    if all(isfinite(M(:))); S = V*pinv(M)*V.'; end
end
end

function [Q,Y,W] = blocks(P,A,B,C,D,G,H,t,b)
Q = A.'*P + P*A; Y = P*B + C.'; W = D;
for j = 1:numel(G)
    L = G{j}/t; N = H{j}/(t*b);
    Q = Q + L.'*P*L;
    Y = Y + L.'*P*N;
    W = W + N.'*P*N;
end
end

function ok = psd(M)
% A zero diagonal entry requires a zero row. Equilibrate the remaining
% diagonal before checking eigenvalues, so units cannot hide a violation.
d = diag(M);
ok = all(isfinite(M(:))) && all(d>=0) && ~any(M(d==0,:),'all');
if ~ok || ~any(d); return; end
j = d>0; t = sqrt(d(j));
H = M(j,j)./t./t.';
ok = all(isfinite(H(:))) && min(eig((H+H.')/2)) >= -32*eps*numel(t);
end

function checkdata(X,n,m)
if ~isnumeric(X) || ~isreal(X) || ~isequal(size(X),[n,m]) || ...
        ~all(isfinite(X(:))) || m==0
    error('mvst:isp_margin_ct:data','Check the dimensions and finite real entries of the system matrices.');
end
end

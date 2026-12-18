function [G, K, Theta, S] = mvst_ric_ct(P, md, Pcoupling)
%MVST_RIC_CT  Continuous-time I-GRE residual and optimal gain for one mode.
%   [G,K,Theta,S] = MVST_RIC_CT(P,MD) returns, for a symmetric P and a mode
%   MD built by MVST_MODE, the residual of the continuous-time I-GRE
%
%       G(P) = He[A'P] + sum_l Ac_l'P Ac_l + Q - S'*Theta^{-1}*S
%              + sum_r lamf(r)*(Jf_r'P Jf_r - P),
%       Theta = R + sum_l Bc_l'P Bc_l,
%       S     = B'P + Scross' + sum_l Bc_l'P Ac_l,
%
%   together with the optimal gain K = -Theta^{-1} S (control law u = K x),
%   where He[M] = M + M'. The differential I-GRE is Pdot = -G(P) with
%   P(T) = ZT; the infinite-horizon dual variable solves G(P) = 0.
%
%   [..] = MVST_RIC_CT(P,MD,PCOUPLING) adds the Markov-coupling term
%   PCOUPLING (an n x n matrix, e.g. sum_j pi_ij P_j) to G; this is used by
%   the coupled Markov-jump solver and defaults to zero.
%
%   See also MVST_DRE_CT, MVST_CARE_CT, MVST_RIC_CT_TV, MVST_MODE.
if ~isstruct(md) || ~isfield(md,'A')
    error('mvst:ric_ct:input', ...
        'MD must be a mode struct carrying at least .A (see MVST_MODE).');
end
if size(P,1) ~= size(md.A,1) || size(P,2) ~= size(md.A,1)
    error('mvst:ric_ct:dim', ...
        'P must be %d x %d to match MD.A.', size(md.A,1), size(md.A,1));
end
A = md.A; B = md.B; Q = md.Q; R = md.R; Scr = md.S;
Theta = R;
S     = B.'*P + Scr.';
acc   = A.'*P + P*A + Q;
for l = 1:md.Nc
    Acl = md.Ac(:,:,l);  Bcl = md.Bc(:,:,l);
    Theta = Theta + Bcl.'*P*Bcl;
    S     = S     + Bcl.'*P*Acl;
    acc   = acc   + Acl.'*P*Acl;
end
if isfield(md,'Jf') || isfield(md,'lamf') || isfield(md,'BJf')
    J = mvst_getf(md,'Jf',[]); rates = mvst_getf(md,'lamf',[]);
    if ~isempty(mvst_getf(md,'BJf',[])) && any(md.BJf(:)~=0)
        error('mvst:ric_ct:jumpControl','Only state resets are supported at Poisson times.');
    end
    if ~isempty(J) || ~isempty(rates)
        n = size(A,1);
        if ~isnumeric(J) || ~isreal(J) || ndims(J)>3 || size(J,1)~=n || size(J,2)~=n || ...
                any(~isfinite(J(:))) || ~isnumeric(rates) || ~isreal(rates) || ...
                ~isvector(rates) || numel(rates)~=size(J,3) || any(~isfinite(rates(:)) | rates(:)<0)
            error('mvst:ric_ct:jumps','Provide one finite nonnegative rate per state reset.');
        end
        for r=1:numel(rates)
            Jr = J(:,:,r);
            acc = acc + rates(r)*(Jr.'*P*Jr-P);
        end
    end
end
Theta = (Theta + Theta.')/2;
if isempty(Theta)
    K = zeros(0,size(A,1));
else
    if any(~isfinite(Theta(:)))
        error('mvst:ric_ct:pivot','The input block must be finite.');
    end
    [U,flag] = chol(Theta);
    if flag
        error('mvst:ric_ct:pivot','The input block must be positive definite for this solver.');
    end
    K = -(U\(U.'\S));
end
G = acc + S.'*K;
if nargin >= 3 && ~isempty(Pcoupling)
    G = G + Pcoupling;
end
G = (G + G.')/2;
end

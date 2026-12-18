function [P, K, info] = mvst_care_ct(md, opts)
%MVST_CARE_CT  Infinite-horizon CT I-GRE (stochastic ARE) for one mode.
%   [P,K,info] = MVST_CARE_CT(MD) computes the stabilizing solution of the
%   algebraic equation with a positive definite input block. The gain is
%   optimal among stabilizing controls under the usual LQ hypotheses.
%   With an undetectable state penalty, minimization over unrestricted
%   controls may have a different solution. The solver checks the equation
%   and the second-moment generator, including the Poisson reset terms.
%   OPTS.tol (default 1e-9) controls the equation error. OPTS.Tstart (5),
%   Tmax (400) and reltol (1e-9) control the backward integrations.
%
%   Example:
%       md = mvst_mode([-1 0.5; 0 -2], [1;1], eye(2), 1);
%       [P,K] = mvst_care_ct(md);
%
%   See also MVST_DRE_CT, MVST_RIC_CT, MVST_MODE, MVST_SOLVE_INFINITE.
if nargin < 2; opts = struct(); end
if ~isstruct(md) || ~isfield(md, 'A')
    error('mvst:care_ct:mode', ...
        'MD must be a mode struct from MVST_MODE (missing field .A).');
end
if size(md.A,1) ~= size(md.A,2)
    error('mvst:care_ct:notSquare', ...
        'MD.A must be square; got %d x %d.', size(md.A,1), size(md.A,2));
end
tol    = getf(opts,'tol',1e-9);
T      = getf(opts,'Tstart',5);
Tmax   = getf(opts,'Tmax',400);
reltol = getf(opts,'reltol',1e-9);

validateattributes(T,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(Tmax,{'numeric'},{'scalar','real','finite','>=',T});
validateattributes(tol,{'numeric'},{'scalar','real','finite','positive'});
n = md.n; U = mvst_svecbasis(n);
Z = zeros(n); it = 0;
while true
    it = it+1;
    [~,~,P] = mvst_dre_ct(md,T,Z,reltol);
    % On the stabilizing branch the derivative is the adjoint of the
    % closed-loop second-moment generator. Refine by Newton iteration.
    for j=1:16
        [G,K] = mvst_ric_ct(P,md);
        L = mvst_oc_generator(md,K);
        abscissa = max(real(eig(L)));
        if abscissa >= -100*eps(norm(L,1)); break; end
        err = norm(G,'fro');
        if err <= tol
            info = struct('residual',err,'horizon',T,'iters',it,'abscissa',abscissa);
            return
        end
        if rcond(L)<eps; break; end
        step = U*(L.'\(U.'*G(:)));
        P = P-reshape(step,n,n);
        P = (P+P.')/2;
    end
    if (~any(md.B(:)) && ~any(md.Bc(:)) && abscissa>=0) || T>=Tmax
        error('mvst:care_ct:converge','No stabilizing solution was verified within the specified limits.');
    end
    % A zero terminal matrix can give an unstable stationary solution
    % when an unstable mode is unpenalized. Try a positive terminal matrix.
    if abscissa>=0 && norm(G,'fro')<=tol; Z = eye(n); end
    T = min(1.6*T,Tmax);
end
end

function v = getf(s,f,d)
if isfield(s,f) && ~isempty(s.(f)); v = s.(f); else; v = d; end
end

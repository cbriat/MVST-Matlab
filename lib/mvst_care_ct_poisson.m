function [P, K, info] = mvst_care_ct_poisson(A, B, Cc, Dc, Jc, lam, Q, R)
%MVST_CARE_CT_POISSON  Algebraic generalized Riccati for GBM+Poisson systems.
%   [P,K,INFO] = MVST_CARE_CT_POISSON(A,B,CC,DC,JC,LAM,Q,R) computes the
%   stabilizing solution of the algebraic Riccati equation of
%   MVST_DRE_CT_POISSON. MVST_CARE_CT verifies the equation and the
%   closed-loop second-moment generator, including all reset channels.
%
%   Inputs: A (n x n drift), B (n x m control), CC/DC (1 x q cells of the
%   diffusion state/input channels), JC (1 x p cell of jump maps), LAM
%   (1 x p rate vector), Q (n x n state weight), R (m x m input weight).
%
%   See also MVST_DRE_CT_POISSON, MVST_CARE_CT, MVST_L2GAIN_CT_POISSON.
if size(A,1) ~= size(A,2)
    error('mvst:care_ct_poisson:notSquare', ...
        'A must be square; got %d x %d.', size(A,1), size(A,2));
end
if size(B,1) ~= size(A,1)
    error('mvst:care_ct_poisson:dim', ...
        'B must have %d rows to match A.', size(A,1));
end
if ~isequal(size(Q), [size(A,1) size(A,1)])
    error('mvst:care_ct_poisson:dim', ...
        'Q must be %d x %d to match A.', size(A,1), size(A,1));
end
md = mvst_oc_poisson_mode(A,B,Cc,Dc,Jc,lam,Q,R);
[P,K,info] = mvst_care_ct(md,struct('Tmax',800));
end

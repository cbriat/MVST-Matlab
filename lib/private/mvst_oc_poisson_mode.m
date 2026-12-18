function md = mvst_oc_poisson_mode(A,B,Cc,Dc,Jc,lam,Q,R)
% Convert the cell arguments of the Poisson solvers to the common mode data.
if isempty(Cc); Cc = {}; end
if isempty(Dc); Dc = {}; end
if isempty(Jc); Jc = {}; end
if ~iscell(Cc) || ~iscell(Dc) || ~iscell(Jc)
    error('mvst:oc:channels','The diffusion and reset arguments must be cell arrays.');
end
md = mvst_mode(A,B,Q,R,'Ac',cat(3,Cc{:}),'Bc',cat(3,Dc{:}), ...
    'Jf',cat(3,Jc{:}),'lamf',lam);
end

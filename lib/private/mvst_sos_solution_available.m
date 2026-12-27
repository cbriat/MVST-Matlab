function ok = mvst_sos_solution_available(prog,info)
%MVST_SOS_SOLUTION_AVAILABLE  Check status and decision values before extraction.
% This check alone does not establish feasibility of the inequalities.
ok = false;
if ~isstruct(info) || ~isscalar(info), return; end
for name = {'pinf','dinf','numerr'}
    v = mvst_getf(info,name{1},[]);
    if ~(isnumeric(v) || islogical(v)) || ~isreal(v) || ~isscalar(v) || ~isfinite(v)
        return
    end
end
if info.pinf~=0 || info.dinf~=0 || ~ismember(info.numerr,[0 1]), return; end
if ~isfield(prog,'solinfo') || ~isfield(prog.solinfo,'RRx'), return; end
x = prog.solinfo.RRx;
if ~isnumeric(x) || ~isreal(x) || ~isvector(x) || isempty(x) || ...
        numel(x)<numel(prog.decvartable) || ~all(isfinite(x(:)))
    return
end
ok = true;
end

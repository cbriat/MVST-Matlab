function [ok,status,slack] = mvst_stabz_solution(prog,info,sl,tol)
%MVST_STABZ_SOLUTION  Check solver output before recovering any gains.
% A numerical failure or an insufficient margin does not prove infeasibility.
ok = false;
status = 'solver';
slack = NaN;
if ~isstruct(info) || ~isscalar(info), return; end
for key = {'pinf','dinf','numerr'}
    x = mvst_getf(info,key{1},[]);
    if ~(isnumeric(x) || islogical(x)) || ~isscalar(x) || ~isreal(x) || x~=0
        return
    end
end
status = 'solution';
if ~isfield(prog,'solinfo') || ~isfield(prog.solinfo,'RRx'), return; end
x = prog.solinfo.RRx;
if ~isnumeric(x) || ~isreal(x) || ~isvector(x) || ...
        numel(x)<numel(prog.decvartable) || ~all(isfinite(x(:)))
    return
end
v = double(sosgetsol(prog,sl));
if ~isscalar(v) || ~isfinite(v) || ~isreal(v), return; end
slack = v;
status = 'slack';
if slack <= tol, return; end
status = 'verification';
ok = true;
end

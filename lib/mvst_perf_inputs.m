function mvst_perf_inputs(sys,opts)
%MVST_PERF_INPUTS  Check the data for the Gramian and dwell-time calculations.
%   These calculations use one deterministic mode, a disturbance Bw on
%   flows and state outputs C and Cd. A zero optional channel is allowed.
if isa(sys,'mvst.System')
    if sys.M > 1
        error('mvst:perf:unsupported','This calculation requires a single mode.');
    end
    sys = sys.modes{1};
end
for data = {sys,opts}
    s = data{1};
    if ~isstruct(s), continue; end
    if ~isscalar(s) || numel(mvst_getf(s,'modes',[])) > 1 || ...
            numel(mvst_getf(s,'Pig',[])) > 1 || numel(mvst_getf(s,'Pi',[])) > 1
        error('mvst:perf:unsupported','This calculation requires a single mode.');
    end
    % Even Jf = 0 changes the state at a Poisson event.
    for key = {'Jf','lamf','BJf','Bdf'}
        if ~isempty(mvst_getf(s,key{1},[]))
            error('mvst:perf:unsupported','This calculation does not support Poisson jumps.');
        end
    end
    % The first thin mode may supply A alongside a stack of drifts in A0.
    for key = {'A','A0','Bw','C','J'}
        D = mvst_getf(s,key{1},[]);
        if ~isempty(D) && (iscell(D) || ~ismatrix(D))
            error('mvst:perf:unsupported', ...
                'This calculation requires a single matrix in .%s.',key{1});
        end
    end
    for key = {'F','perfF','Bd','DJ'}
        D = mvst_getf(s,key{1},[]);
        if ~isempty(D) && (~(isnumeric(D) || islogical(D)) || any(D(:) ~= 0))
            error('mvst:perf:jumpInput', ...
                'This calculation requires zero jump input and feedthrough (.%s).',key{1});
        end
    end
    for key = {'Ac','Dwc','Dw'}
        D = mvst_getf(s,key{1},[]);
        if ~isempty(D) && (~(isnumeric(D) || islogical(D)) || any(D(:) ~= 0))
            error('mvst:perf:unsupported', ...
                'This calculation does not support nonzero .%s.',key{1});
        end
    end
end
end

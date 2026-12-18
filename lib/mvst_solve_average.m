function res = mvst_solve_average(sys, opts)
%MVST_SOLVE_AVERAGE  Long-term average-cost optimal control (CT).
%   RES = MVST_SOLVE_AVERAGE(SYS) solves the infinite-horizon I-GRE and
%   returns the optimal expected long-term average cost rate among
%   stabilizing controls under the assumptions of MVST_SOLVE_INFINITE,
%       rho* = sum_i piss(i)*trace(P_i W_i).
%   W_i = SYS.modes{i}.W is the additive process-noise covariance in
%   mode i. RES.piss is the limiting mode distribution for SYS.pi0
%   (default first mode). Each closed class has its own stationary law,
%   weighted by the probability of eventually entering that class.
%   With several closed classes, RES.rho can depend on SYS.pi0 and the
%   average along one trajectory can differ from the expected rate.
%   The other fields of RES are those of MVST_SOLVE_INFINITE.
%
%   See also MVST_SOLVE_INFINITE, MVST_SIMULATE_MJLS, MVST_CARE_CT.
if nargin < 2; opts = struct(); end
if ~isstruct(sys) || ~isfield(sys,'modes') || ~iscell(sys.modes) || isempty(sys.modes)
    error('mvst:solve_average:sys', ...
        'SYS must be a thin system struct with a .modes cell (see MVST_SYSTEM).');
end
M = numel(sys.modes);
Pi = mvst_getf(sys,'Pi',zeros(M));
pi0 = mvst_getf(sys,'pi0',[1 zeros(1,M-1)]);
if ~isnumeric(Pi) || ~isreal(Pi) || ~isequal(size(Pi),[M M]) || ...
        any(~isfinite(Pi(:))) || any(diag(Pi)>0)
    error('mvst:solve_average:generator','Expected a finite M-by-M Markov generator.');
end
Pi = double(Pi);
R = Pi; R(1:M+1:end) = 0;
if any(R(:)<0) || any(abs(sum(Pi,2)) > 100*M*eps(full(max(abs(Pi),[],2))))
    error('mvst:solve_average:generator','Require nonnegative off-diagonal rates and zero row sums.');
end
if ~isnumeric(pi0) || ~isreal(pi0) || ~isvector(pi0) || numel(pi0)~=M || ...
        any(~isfinite(pi0)) || any(pi0<0) || abs(sum(double(pi0))-1)>100*M*eps
    error('mvst:solve_average:pi0','Expected M nonnegative initial probabilities summing to one.');
end
pi0 = double(pi0(:).');
sys.Pi = Pi; sys.pi0 = pi0;
piss = limitingLaw(R,pi0);
res = mvst_solve_infinite(sys, opts);
rho = 0;
for i = 1:M
    rho = rho + piss(i)*trace(res.P{i}*sys.modes{i}.W);
end
res.rho = rho; res.piss = piss;
end

function p = limitingLaw(R,pi0)
% R contains only the off-diagonal transition rates.
M = numel(pi0);
if M==1; p = 1; return; end
group = conncomp(digraph(R>0),'Type','strong');
[i,j] = find(R);
closed = true(1,max(group));
cross = group(i)~=group(j);
closed(group(i(cross))) = false;
transient = find(~closed(group));
recurrent = find(closed(group));

% Eliminate transient states. On eliminating k, the next distinct state
% among those remaining has probabilities R(k,J)/sum(R(k,J)).
% Redirect all incoming rates and the current mass using this same law.
% Diagonal entries created by this step are excluded from subsequent sums.
p = pi0;
for k = 1:numel(transient)
    i = transient(k);
    J = [transient(k+1:end) recurrent];
    h = R(i,J)/sum(R(i,J));
    p(J) = p(J)+p(i)*h; p(i) = 0;
    R(J,J) = R(J,J)+R(J,i)*h;
end
for c = find(closed)
    C = find(group==c);
    p(C) = sum(p(C))*stationary(R(C,C));
end
if any(~isfinite(p)) || abs(sum(p)-1)>100*M*eps
    error('mvst:solve_average:probabilities','Could not compute the limiting mode probabilities.');
end
end

function p = stationary(R)
% State elimination within an irreducible class. At each step use the
% sum of the remaining off-diagonal rates to avoid subtracting close rates.
m = size(R,1);
p = zeros(1,m); p(m) = 1;
for i = 1:m-1
    J = i+1:m;
    R(J,J) = R(J,J)+R(J,i)*(R(i,J)/sum(R(i,J)));
end
% On restoring state i, balance the incoming and outgoing flow at i.
for i = m-1:-1:1
    J = i+1:m;
    incoming = p(J)*R(J,i);
    outgoing = sum(R(i,J));
    scale = max(incoming,outgoing);
    p(i) = incoming/scale;
    p(J) = (outgoing/scale)*p(J);
    p(i:m) = p(i:m)/sum(p(i:m));
end
end

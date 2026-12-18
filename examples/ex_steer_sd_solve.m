function res = ex_steer_sd_solve(s, X0, Xf, T)
%EX_STEER_SD_SOLVE  Solve and check the two sampled-data steering examples.
%   The input is zero until the first sample. Only the state covariance is
%   prescribed at T. The examples have one scalar input, one noise channel
%   and no additive forcing. The drift may depend on time.
%
%   Reaching Xf alone does not establish optimality. During the search for
%   the multiplier, require a positive input block at every sample. Use
%   MVST_STEER for the trajectory and check its gains and integrated cost
%   against the moment transitions on the sampling intervals.

n = size(X0,1);
d = n+1;
edges = [0 s.Tbar:s.Tbar:(T-1e-9) T];
N = numel(edges)-2;
C = [s.Ac s.Bc; zeros(1,d)];
Q = blkdiag(s.Q,s.R);
% The last row integrates the running cost over the interval.
Y0 = [eye(d*d); zeros(1,d*d)];
opts = odeset('RelTol',1e-11,'AbsTol',1e-13);
L = cell(1,N+1);
for j = 1:N+1
    [~,Y] = ode45(@transition,edges(j:j+1),Y0(:),opts);
    L{j} = reshape(Y(end,:),size(Y0));
end
[M,hist,it] = mvst_steer_newton(@gap,zeros(n),n,struct('tol',1e-10));
[r,pivots,cost,K] = gap(mvst_vech(M));
assert(norm(r)<1e-9 && all(pivots>0),'No admissible multiplier found.');

res = mvst_steer(s,Xf,T,struct('class','sd','X0',X0,'M0',M,'tol',1e-7));
assert(norm(res.M-M,'fro')<1e-7 && norm(res.Sigma(:,:,end)-Xf,'fro')<1e-7, ...
    'The MVST solution did not reproduce the terminal covariance.');
for k = 1:N
    assert(norm(res.K{k}-K{k})<1e-7,'Gain mismatch at sample %d.',k);
end
res.pivots = pivots;
res.cost = cost;
res.searchHistory = hist;
res.searchIterations = it;
fprintf('Sample time and input block of the Riccati solution:\n');
fprintf('  %6.3f  %12.9f\n',[edges(2:end-1);pivots]);
fprintf('Cost %.9f, terminal covariance error %.3e\n',cost, ...
    norm(res.Sigma(:,:,end)-Xf,'fro'));

    function dy = transition(t,y)
        A = [mvst_evalc(s.A,t) s.B; zeros(1,d)];
        G = kron(eye(d),A)+kron(A,eye(d))+kron(C,C);
        F = reshape(y,size(Y0));
        dy = reshape([G;Q(:).']*F(1:end-1,:),[],1);
    end

    function [err,p,costValue,gains] = gap(v)
        terminal = mvst_unvech(v,n);
        P = blkdiag(terminal,0);
        p = zeros(1,N);
        gains = cell(1,N);
        err = inf(size(v));
        costValue = inf;
        for k = N:-1:1
            P = reshape(L{k+1}.'*[P(:);1],d,d);
            P = (P+P.')/2;
            p(k) = P(d,d);
            if ~isfinite(p(k)) || p(k)<=0
                return  % MVST_STEER_NEWTON shortens the step.
            end
            gains{k} = -P(d,1:n)/p(k);
            P = blkdiag(P(1:n,1:n)+P(1:n,d)*gains{k},0);
        end
        Z = blkdiag(X0,0);
        dual = [P(:);1].'*L{1}*Z(:);
        costValue = 0;
        for k = 1:N+1
            y = L{k}*Z(:);
            costValue = costValue+y(end);
            Z = reshape(y(1:end-1),d,d);
            X = Z(1:n,1:n);
            if k<=N
                J = [eye(n);gains{k}];
                Z = J*X*J.';
            end
        end
        err = mvst_vech(X-Xf);
        if nargout>1
            assert(abs(costValue+sum(terminal(:).*X(:))-dual)<1e-8, ...
                'The forward and backward costs disagree.');
        end
    end
end

function [t,Pt,ok,thetaMin] = mvst_game_poisson_arc(A,Bu,Bw,C,J,lam,Q,Ru,g,tspan,Pterm,tol,U,W,R,margin,cap)
%MVST_GAME_POISSON_ARC  Integrate a zero-sum game over a complete horizon.
%   Internal routine for the direct equation and both numerical searches.
n = size(A,1);
validateattributes(A,{'numeric'},{'real','finite','square','nonempty'});
validateattributes(Q,{'numeric'},{'real','finite','size',[n n]});
validateattributes(Pterm,{'numeric'},{'real','finite','size',[n n]});
validateattributes(Bu,{'numeric'},{'real','finite','2d','nrows',n});
validateattributes(Bw,{'numeric'},{'real','finite','2d','nrows',n});
validateattributes(g,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(tspan,{'numeric'},{'real','finite','numel',2,'increasing'});
validateattributes(tol,{'numeric'},{'real','scalar','finite','positive','<',1});
m = size(Bu,2);
validateattributes(Ru,{'numeric'},{'real','finite','size',[m m]});
if ~issymmetric(Q) || ~issymmetric(Pterm)
    error('mvst:game_poisson:cost','Require symmetric state and terminal weights.');
end
if ~issymmetric(Ru) || (m && min(eig(Ru))<=0)
    error('mvst:game_poisson:Ru','Require a positive definite flow control weight.');
end
p = numel(J);
if isempty(C), C = {}; end
if isempty(J), J = {}; end
if ~iscell(C) || ~iscell(J)
    error('mvst:game_poisson:channels','Supply diffusion and reset matrices in cell arrays.');
end
validateattributes(lam,{'numeric'},{'real','finite','nonnegative','numel',p});
% In the eigenbasis of Q, normalize each nonzero state weight. A
% single absolute tolerance can miss escape in a weakly weighted mode.
if isdiag(Q)
    V = eye(n); q = diag(Q);
else
    [V,q] = eig(Q,'vector');
end
sx = sqrt(abs(q));
sx(sx==0) = max(sx);
if ~any(sx), sx(:) = 1; end
weight = sx*sx.';
ratio = sx./sx.';
A = (V.'*A*V).*ratio;
Bu = sx.*(V.'*Bu);
Bw = sx.*(V.'*Bw);
Q = diag(sign(q));
original = Pterm;
Pterm = (V.'*Pterm*V)./weight;
Pterm = (Pterm+Pterm.')/2;
for i = 1:numel(C)
    validateattributes(C{i},{'numeric'},{'real','finite','size',[n n]});
    C{i} = (V.'*C{i}*V).*ratio;
end
if isempty(U), U = cell(1,p); end
if isempty(W), W = cell(1,p); end
if isempty(R), R = cell(1,p); end
if ~iscell(U) || ~iscell(W) || ~iscell(R) || any([numel(U),numel(W),numel(R)]~=p)
    error('mvst:game_poisson:channels','Supply one entry per reset for each jump channel and weight.');
end
B = cell(1,p); E = cell(1,p);
active = find(lam(:).'>0);
for i = active
    validateattributes(J{i},{'numeric'},{'real','finite','size',[n n]});
    if isempty(U{i}), U{i} = zeros(n,0); end
    if isempty(W{i}), W{i} = zeros(n,0); end
    validateattributes(U{i},{'numeric'},{'real','finite','2d','nrows',n});
    validateattributes(W{i},{'numeric'},{'real','finite','2d','nrows',n});
    k = size(U{i},2);
    if isempty(R{i}), R{i} = eye(k); end
    validateattributes(R{i},{'numeric'},{'real','finite','size',[k k]});
    if ~issymmetric(R{i})
        error('mvst:game_poisson:Rd','Require symmetric jump control weights.');
    end
    if k
        [L,flag] = chol(R{i});
        if flag, error('mvst:game_poisson:Rd','Require positive definite jump control weights.'); end
        U{i} = U{i}/L;
    end
    % Use unit input weights. Test both diagonal blocks at accepted integration nodes.
    J{i} = (V.'*J{i}*V).*ratio;
    U{i} = sx.*(V.'*U{i});
    W{i} = (sx.*(V.'*W{i}))/g;
    B{i} = [U{i} W{i}];
    E{i} = blkdiag(eye(k),-eye(size(W{i},2)));
end
t = []; Pt = []; ok = false; thetaMin = inf;
D = (Bw/g)*(Bw/g).'-Bu*(Ru\Bu.');
if any(~isfinite(D(:))) || ~valid(Pterm), return; end
% A large terminal entry must not loosen the tolerance on other modes.
scale = max(abs(Pterm(:)),norm(Q)*min(1,tspan(2)-tspan(1)));
if ~any(scale)
    scale(:) = 1;
elseif any(scale==0)
    scale(scale==0) = min(scale(scale>0));
end
opts = odeset('RelTol',tol,'AbsTol',max(realmin,scale*tol/100), ...
    'Refine',1,'OutputFcn',@stop);
[s,Y] = ode45(@rhs,[0 tspan(2)-tspan(1)],Pterm(:),opts);
if s(end)~=tspan(2)-tspan(1) || any(~isfinite(Y(:))), return; end
P = reshape(Y(end,:),n,n);
if ~valid((P+P.')/2), return; end
t = tspan(2)-flipud(s);
t(1) = tspan(1);
Pt = reshape(flipud(Y).',n,n,[]);
Pt = Pt.*weight;
if ~isequal(V,eye(n))
    for i = 1:numel(t)
        Pt(:,:,i) = V*Pt(:,:,i)*V.';
    end
end
Pt = (Pt+permute(Pt,[2 1 3]))/2;
Pt(:,:,end) = original;
ok = true;

    function accepted = valid(X)
        accepted = false;
        if any(~isfinite(X(:))) || norm(X.*weight)>=cap, return; end
        if isfinite(cap) && norm(X)>1e12, return; end
        for j = active
            if ~isempty(U{j})
                H = eye(size(U{j},2))+U{j}.'*X*U{j};
                [~,f] = chol((H+H.')/2);
                if f, return; end
            end
            if ~isempty(W{j})
                H = eye(size(W{j},2))-W{j}.'*X*W{j};
                h = min(eig((H+H.')/2));
                thetaMin = min(thetaMin,g^2*h);
                if h<=margin, return; end
            end
        end
        accepted = true;
    end

    function done = stop(~,y,flag)
        done = false;
        if ~isempty(flag), return; end
        X = reshape(y(:,end),n,n);
        done = ~valid((X+X.')/2);
    end

    function v = rhs(~,y)
        X = reshape(y,n,n); X = (X+X.')/2;
        F = A.'*X+X*A+Q+X*D*X;
        for j = 1:numel(C)
            F = F+C{j}.'*X*C{j};
        end
        for j = active
            H = X;
            if ~isempty(B{j})
                XB = X*B{j};
                M = E{j}+B{j}.'*XB;
                if any(~isfinite(M(:))) || rcond(M)<100*eps
                    v = nan(n*n,1); return
                end
                H = X-XB*(M\XB.');
            end
            F = F+lam(j)*(J{j}.'*H*J{j}-X);
        end
        F = (F+F.')/2;
        v = F(:);
    end
end

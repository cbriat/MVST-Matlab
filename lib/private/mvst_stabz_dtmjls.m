function res = mvst_stabz_dtmjls(res,sys,modes,opts)
%MVST_STABZ_DTMJLS  Discrete-time Markov jump synthesis with observed modes.
% P(i,j) is the probability of entering j from i. The control uses i only.
M = numel(modes);
n = size(modes{1}.A,1);
P = mvst_getf(sys,'P',[]);
if ~isnumeric(P) || ~isreal(P) || ~isequal(size(P),[M M]) || ...
        any(~isfinite(P(:))) || any(P(:)<0) || any(abs(sum(P,2)-1)>1e-12)
    error('mvst:stabilize:transition','Supply a row-stochastic M-by-M transition matrix P.');
end
d = mvst_getf(opts,'dwell',struct());
rho = mvst_getf(d,'rho',1);
if ~isstruct(d) || ~isscalar(d) || ~strcmp(mvst_getf(d,'type','discrete'),'discrete') || ...
        ~isnumeric(rho) || ~isscalar(rho) || ~isreal(rho) || ~(rho>0 && rho<=1) || ...
        ~isequal(mvst_getf(d,'alpha',0),0)
    error('mvst:stabilize:discrete','Use a discrete-time specification with 0 < rho <= 1.');
end
if ~isempty(mvst_getf(sys,'J',[])) || any(mvst_getf(sys,'Pi',0),'all')
    error('mvst:stabilize:coupling','Specify P without an additional reset or continuous-time generator.');
end
o = mvst_sosopts(mvst_opts(opts,true,'sos'));
pvar th
prog = sosprogram(th);
sl = dpvar('sl'); prog = sosdecvar(prog,sl);
Y = cell(1,M); U = cell(1,M);
for i = 1:M
    md = modes{i};
    if any(cellfun(@(key) ~isempty(mvst_getf(md,key,[])),{'J','BJ','Jf','BJf','lamf'}))
        error('mvst:stabilize:coupling','Separate reset channels are unsupported in this discrete-time model.');
    end
    if isempty(md.B) && ~isempty(mvst_getf(md,'Bc',[]))
        md.B = zeros(n,size(md.Bc,2));
        modes{i}.B = md.B;
    end
    m = size(md.B,2);
    C = mvst_getf(md,'Ac',zeros(n,n,0));
    D = mvst_getf(md,'Bc',zeros(n,m,0));
    q = max(size(C,3),size(D,3));
    if isempty(C), C = zeros(n,n,q); end
    if isempty(D), D = zeros(n,m,q); end
    if ~isequal(size(md.A),[n n]) || ~isequal(size(md.B),[n m]) || ...
            ndims(C)>3 || ndims(D)>3 || size(C,1)~=n || size(C,2)~=n || ...
            size(D,1)~=n || size(D,2)~=m || size(C,3)~=q || size(D,3)~=q
        error('mvst:stabilize:channels','Check matrix dimensions and channel counts in mode %d.',i);
    end
    for a = {md.A,md.B,C,D}
        validateattributes(a{1},{'numeric'},{'real','finite'});
    end
    modes{i}.Ac = C; modes{i}.Bc = D;
    [prog,Y{i}] = sospolymatrixvar(prog,monomials(th,0),[n n],'symmetric');
    if m>0
        [prog,U{i}] = sospolymatrixvar(prog,monomials(th,0),[m n]);
    else
        U{i} = zeros(0,n);
    end
    prog = sosmatrixineq(prog,eye(n)-Y{i});
end
for i = 1:M
    md = modes{i};
    W = md.A*Y{i};
    if ~isempty(U{i}), W = W+md.B*U{i}; end
    for l = 1:size(md.Ac,3)
        Z = md.Ac(:,:,l)*Y{i};
        if ~isempty(U{i}), Z = Z+md.Bc(:,:,l)*U{i}; end
        W = [W;Z]; %#ok<AGROW>
    end
    % Each destination contributes one copy of Y_j per channel.
    V = []; H = [];
    for j = find(P(i,:)>0)
        V = [V;sqrt(P(i,j))*W]; %#ok<AGROW>
        for l = 0:size(md.Ac,3)
            z = zeros(size(H,1),n);
            H = [H z;z.' Y{j}]; %#ok<AGROW>
        end
    end
    L = [rho*Y{i} V.';V H];
    prog = sosmatrixineq(prog,L-sl*eye(size(L,1)));
end
prog = sossetobj(prog,-sl);
[prog,info] = mvst_sossolve(prog,o);
res.method = 'sos'; res.feas = false; res.verified = false;
res.solverInfo = info;
[ok,res.status,res.slack] = mvst_stabz_solution(prog,info,sl,1e-7);
if ~ok, return; end
K = cell(1,M); X = cell(1,M); closed = cell(1,M);
for i = 1:M
    y = double(sosgetsol(prog,Y{i}));
    if any(~isfinite(y(:))) || ~isequal(y,y.') || ...
            min(eig(y))<=1e-9 || max(eig(y))>1+1e-8, return; end
    X{i} = eye(n)/y;
    u = U{i};
    if ~isempty(u), u = double(sosgetsol(prog,u)); end
    K{i} = u/y;
    if any(~isfinite(K{i}(:))), return; end
    md = modes{i};
    C = md.Ac;
    for l = 1:size(C,3)
        C(:,:,l) = C(:,:,l)+md.Bc(:,:,l)*K{i};
    end
    closed{i} = mvst_mode(md.A+md.B*K{i},zeros(n,0),zeros(n),zeros(0),'Ac',C);
end
% Check the original coupled Lyapunov inequalities and the lifted map.
for i = 1:M
    Q = zeros(n);
    for j = 1:M, Q = Q+P(i,j)*X{j}; end
    md = closed{i};
    R = rho*X{i}-md.A.'*Q*md.A;
    for l = 1:size(md.Ac,3)
        C = md.Ac(:,:,l);
        R = R-C.'*Q*C;
    end
    if any(~isfinite(R(:))) || min(eig((R+R.')/2))<=1e-10*norm(X{i},2), return; end
end
cl = mvst_system(closed,'P',P);
check = mvst_stability(cl,struct('class','dtmjls'));
if ~check.stable || ~(max(abs(check.spectrum))<rho), return; end
res.K = K; res.P = X; res.closedloop = cl; res.check = check;
res.feas = true; res.verified = true; res.status = 'verified';
end

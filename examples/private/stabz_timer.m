function sol = stabz_timer(A0,B0,A1,B1,J,Tbar,alpha,rho,tol)
%STABZ_TIMER  Quadratic synthesis for the two impulsive examples.
% theta = tau/Tbar. The multipliers for theta*(1-theta) are constant.
% Y <= I fixes the scale. A positive slack also implies Y > 0 from
% the lower diagonal block of the flow inequality.
n = size(A0,1);
pvar th; sl = dpvar('sl');
prog = sosprogram(th);
prog = sosdecvar(prog, sl);
[prog,Y]    = sospolymatrixvar(prog, monomials(th,0:2), [n n], 'symmetric');
[prog,U]    = sospolymatrixvar(prog, monomials(th,0:2), [1 n]);
[prog,Sig1] = sospolymatrixvar(prog, monomials(th,0),   [2*n 2*n], 'symmetric');
[prog,Xi1]  = sospolymatrixvar(prog, monomials(th,0),   [n n], 'symmetric');

Yp = diff(Y,th);                       % dY/dtheta ; real-time Ydot = Yp/Tbar
AY = A0*Y + B0*U;   V = A1*Y + B1*U;
% Shift the flow by alpha and scale the jump by rho.
Phif = [ -(1/Tbar)*Yp + (AY+AY') + alpha*Y , V.' ;
          V                                 , -Y  ];
gt = th*(1-th);

% flow block matrix-SOS on [0,1] via the interval multiplier theta(1-theta)
prog = sosmatrixineq(prog, -Phif - sl*eye(2*n) - gt*Sig1);
prog = sosmatrixineq(prog, Sig1);
% scale normalization Y(theta) <= I on [0,1] (keeps the slack scale-fixed)
prog = sosmatrixineq(prog, eye(n) - Y - gt*Xi1);
prog = sosmatrixineq(prog, Xi1);
% jump block: single constant LMI at theta = 1
Y1 = subs(Y,th,1);  Y0 = subs(Y,th,0);
Phij = [ -rho*Y1 , (J*Y1).' ; J*Y1 , -Y0 ];
prog = sosmatrixineq(prog, -Phij - sl*eye(2*n));

% After Tbar the gain and Y are constant. Omit the derivative.
D = subs(AY,th,1);
W = subs(V,th,1);
PhiFree = [D+D'+alpha*Y1 W'; W -Y1];
prog = sosmatrixineq(prog,-PhiFree-sl*eye(2*n));

prog = sossetobj(prog, -sl);
o.solver = 'sedumi';  o.params.fid = 0;
prog = sossolve(prog, o);
info = prog.solinfo.info;
assert(~info.pinf && ~info.dinf && info.numerr < 2, 'SeDuMi failed.');
sol.slack = double(sosgetsol(prog,sl));
assert(isfinite(sol.slack),'Invalid slack.');
sol.Tbar = Tbar;
sol.alpha = alpha;
sol.rho = rho;
if sol.slack <= tol, return; end

% Recover the power coefficients from the three values of each quadratic.
sol.Y = coefficients(sosgetsol(prog,Y),th);
sol.U = coefficients(sosgetsol(prog,U),th);
% Reconstruct the LMIs independently from the returned coefficients.
flow = zeros(2*n,2*n,3);
frozen = zeros(2*n);
for i = 1:3
    y = sol.Y(:,:,i);
    u = sol.U(:,:,i);
    d = A0*y+B0*u;
    v = A1*y+B1*u;
    H = [d+d'+alpha*y v'; v -y];
    frozen = frozen + H;
    if i < 3
        H(1:n,1:n) = H(1:n,1:n)-i*sol.Y(:,:,i+1)/Tbar;
    end
    flow(:,:,i) = -H;
end
y1 = sum(sol.Y,3);
jump = [rho*y1 -(J*y1)'; -J*y1 sol.Y(:,:,1)];
B = flow(:,:,1);
C = B+flow(:,:,2)/2;
E = sum(flow,3);
sol.margin = min([lower_bound(B,C,E,16),min(eig(-frozen)),min(eig(jump))]);
assert(sol.margin > 0,'The recovered matrices fail the independent LMI check.');
end

function M = coefficients(p,th)
a = double(subs(p,th,0));
b = double(subs(p,th,0.5));
c = double(subs(p,th,1));
M = cat(3,a,4*b-3*a-c,2*(a-2*b+c));
end

function m = lower_bound(B,C,E,depth)
% The quadratic is a convex combination of its Bernstein coefficients.
% Bisect only where the three matrices do not yet prove positivity.
m = min([eig(B);eig(C);eig(E)]);
if m > 1e-10 || depth == 0 || min([eig(B);eig(E)]) <= 0, return; end
L = (B+C)/2;
R = (C+E)/2;
M = (L+R)/2;
m = min(lower_bound(B,L,M,depth-1),lower_bound(M,R,E,depth-1));
end

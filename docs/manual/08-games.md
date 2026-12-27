# 8. Games

[Manual index](index.md) | Prev: [Dissipativity](07-dissipativity.md) | Next: [Dissipative synthesis](09-dissipative-synthesis.md)

We consider a state-feedback zero-sum $H_\infty$ game and compare
the levels computed by `mvst_game_gamma` (method `S.gamegamma`)
and the sum-of-squares program `mvst_game_sos`.

## Mathematical setting

**The two-player system.** The control $u$ has dimension $m_u$
and the disturbance $w$ has dimension $m_w$. Consider
$$
\mathrm{d}x=(Ax+B_u u+B_w w)\mathrm{d}t
+\sum_l(A_l x+B_l u+D_{w,l}w)\mathrm{d}W_l.
$$
The direct continuous-time call to `mvst_game_gamma` uses `A` or
`A0`, `Bu`, `Bw`, `Q` and `Ru`. This case allows `Ac` and `Dwc`
for the state and disturbance diffusions and requires zero control
diffusion. The flow model of `mvst_game_sos` allows `Ac` and `Bc`
for the state and control diffusions and assumes zero disturbance
diffusion.

**The minimax payoff.** Take $Q\succeq0$, $R_u\succ0$ and $\gamma>0$.
Let $X$ be the second moment of the column formed by $x,u,w$, with
diagonal blocks $X_1,X_{22},X_{33}$. For finite expected energies
and $z=\operatorname{col}(Q^{1/2}x,R_u^{1/2}u)$, the payoff is
$$
\begin{aligned}
J(u,w)&=\int_0^\infty\left(\langle Q,X_1\rangle
+\langle R_u,X_{22}\rangle-\gamma^2\langle I_{m_w},X_{33}\rangle\right)
\mathrm{d}t\\
&=\mathbb E\int_0^\infty
\left(\lVert z\rVert^2-\gamma^2\lVert w\rVert^2\right)\mathrm{d}t.
\end{aligned}
$$
The control minimizes this payoff and the disturbance maximizes it.
If an admissible feedback saddle exists, the value satisfies
$$
J^\circ=\min_u\max_w J(u,w)=\max_w\min_u J(u,w).
$$

**Isaacs condition.** In the deterministic case the control and
disturbance block of the Hamiltonian is
$$
\mathcal G=\begin{bmatrix} R_u&0\\0&-\gamma^2 I_{m_w}\end{bmatrix}.
$$
The diagonal blocks give strict convexity in $u$ and strict
concavity in $w$, so the pointwise optimizations commute.
These signs alone do not ensure a finite infinite-horizon value
or admissible saddle policies. With diffusion, the quadratic
coefficient for a value matrix $P$ also contains
$$
\sum_l \begin{bmatrix}B_l&D_{w,l}\end{bmatrix}^*P\begin{bmatrix}B_l&D_{w,l}\end{bmatrix}.
$$

**Game Riccati equation.** For the deterministic continuous-time
system assume that $(A,B_u)$ is stabilizable and $(Q^{1/2},A)$
is detectable. Let $\gamma^\star$ denote the infimum of achievable
attenuation levels with stabilizing state feedback. For
$\gamma>\gamma^\star$ the stabilizing solution $P\succeq0$ of
$$
A^*P+PA+Q-PB_uR_u^{-1}B_u^*P
+\frac{1}{\gamma^2}PB_wB_w^*P=0
$$
gives the control gain and the maximizing gain in the Hamiltonian,
$$
K_u=-R_u^{-1}B_u^*P,\qquad K_w=\frac{1}{\gamma^2}B_w^*P.
$$
The positive sign of the disturbance term follows from maximization.
The disturbance policy must be admissible for the game under
consideration before one can assert that it attains the value.

## The bounded-real interpretation, in the toolbox

A feasible sum-of-squares certificate gives a sufficient level.
A failed numerical test alone does not establish infeasibility.

## Critical level: `S.gamegamma`

The method `S.gamegamma` estimates the attenuation level using the
routine for the system class. For `mvst.System.ct`, pass the control
matrix as the second argument and supply `Q`, `R` and `Bw` as follows.

```matlab
S = mvst.System.ct([0 1;-1 -0.5], [0;1], 'Q', eye(2), 'R', 1, 'Bw', [1;0]);
r = S.gamegamma();
fprintf('gamma* = %.6f  method=%s\n', r.gammastar, r.method);
```
```
gamma* = 1.293272  method=ct
```

For constant continuous-time data, `res.P` satisfies the algebraic
game Riccati equation at `res.gammastar` to numerical tolerance.
The field `res.info.equationError` gives the relative equation error.
The field `res.info.thetaMin` is the smallest eigenvalue of the
**negative** of the disturbance block,
$$
\Theta=\gamma^2 I_{m_w}-\sum_l D_{w,l}^*P D_{w,l}.
$$
The two lifted spectral abscissae `controlAbscissa` and
`saddleAbscissa` in `res.info` must be negative.
The upper level is accepted numerically. The lower level
`res.info.lo` may be zero or a rejected trial.
Numerical rejection alone does not imply infeasibility.

For a function handle `A`, the calculation concerns the finite horizon
`Tlong`. The coupled Markov jump and Poisson shooting methods also use
finite horizons. With a sampling period `Tbar` or `Tp`, the control
is held between samples. The sampled-data method requires a constant
plant, an identity state reset, zero cross weight, no state or control
diffusion and at most one disturbance diffusion channel. It returns
the pre-sample value matrix `res.P` and the gain `res.info.Ku`.

## SOS relaxation: `mvst_game_sos`

The call `mvst_game_sos(sys, game, dwell, mode)` uses
`mode = 'gamma'` for bisection and `mode = 'feas'` for a test at
`game.gamma`. Check `res.feas`, `res.slack` and
`res.info.solverinfo` before using the gains.

The game Riccati inequality need not be convex in $P$.
For the deterministic continuous-time problem above, the
bounded-real inequality with $Y=P^{-1}$ and $W=K_uY$ gives
a convex state-feedback synthesis problem at fixed level.
For unrestricted positive definite storage the infimum of the
strict bounded-real levels gives the optimal attenuation.
In the numerical program the bounds on $Y$, the slack tolerance
and the bisection interval affect the estimate. Restricting the
timer dependence to polynomials of prescribed degree gives a
sufficient test. The expression returned for `res.Kw` on flows
is $\gamma^{-2}B_w^*Y^{-1}$. A feasible inequality alone does
not prove that this feedback attains the game value.

The example below solves the same system by the arbitrary-dwell-time SOS program and
compares the result with the algebraic calculation.

```matlab
Ag=[0 1;-1 -0.5]; Bu=[0;1]; Bw=[1;0]; Q=eye(2); Ru=1;
rg = mvst_game_sos(struct('A0',Ag,'Bu',Bu,'Bw',Bw), ...
                   struct('Q',Q,'Ru',Ru), struct('type','arbitrary'), 'gamma');
ex = mvst_game_gamma(struct('A',Ag,'Bu',Bu,'Bw',Bw,'Q',Q,'Ru',Ru));
fprintf('SOS gamma=%.6f  Riccati gamma*=%.6f\n', rg.gamma, ex.gammastar);
```
```
SOS gamma=1.293271  Riccati gamma*=1.293272
```

The estimates agree to five decimal places. The other values of
`dwell.type` are `'discrete'`, `'periodic'`, `'minimum'` and `'range'`.
Pair the diffusion channels in `Ac` and `Bc`. For pure control
diffusion one may omit `Ac`. Use `Jf` and `lamf` for Poisson resets.
In discrete time `res.Kw` is empty. For a controlled scheduled reset evaluate
`res.KJfun(tau)` at the elapsed time. For a controlled Poisson reset of positive rate use
`res.Kffun(tau)`. The corresponding matrix fields `res.KJ` and
`res.Kf` are empty when the gains depend on the timer. In the
minimum dwell-time case the timer stops at `dwell.Tbar`.
The SOS program requires SOSTOOLS and
a compatible solver. For the example above, `S.gamegamma` needs
only base MATLAB.

## Worked case study: the critical level and the bounded-real crossover

For the following oscillator we compute both feedback gains at the
accepted level. We then test the SOS conditions at 90 and 110 percent
of this level.

```matlab
A = [0 1; -2 -1]; Bu = [0;1]; Bw = [1;0]; Q = eye(2); Ru = 1;
S  = mvst.System.ct(A, Bu, 'Q', Q, 'R', Ru, 'Bw', Bw);
ex = S.gamegamma();
sos = mvst_game_sos(struct('A0',A,'Bu',Bu,'Bw',Bw), ...
                    struct('Q',Q,'Ru',Ru), struct('type','arbitrary'), 'gamma');
P  = ex.P;
Ku = -Ru\(Bu'*P);           % optimal control gain
Kw = (1/ex.gammastar^2)*(Bw'*P);  % worst-case disturbance gain
fprintf('Riccati gamma* = %.6f   SOS gamma = %.6f   |diff| = %.2e\n', ...
        ex.gammastar, sos.gamma, abs(ex.gammastar-sos.gamma));
fprintf('Ku = %s\nKw = %s\n', mat2str(Ku,5), mat2str(Kw,5));
for g = [0.9 1.1]*ex.gammastar
    rf = mvst_game_sos(struct('A0',A,'Bu',Bu,'Bw',Bw), ...
             struct('Q',Q,'Ru',Ru,'gamma',g), struct('type','arbitrary'), 'feas');
    fprintf('  gamma=%.4f (=%.2f*gamma*)  feas=%d\n', g, g/ex.gammastar, rf.feas);
end
```
```
Riccati gamma* = 1.336044   SOS gamma = 1.336044   |diff| = 2.68e-08
Ku = [-10.545 -8.2404]
Kw = [9.2393 5.9075]
  gamma=1.2024 (=0.90*gamma*)  feas=0
  gamma=1.4696 (=1.10*gamma*)  feas=1
```

Both estimates round to 1.336044. The two gains are evaluated
at the unrounded Riccati value.
The SOS program accepts the larger trial and rejects the smaller
one. The displayed trial levels are rounded to four decimal places.

## Further game engines

Call the following routines directly. The method `S.gamegamma`
selects the attenuation calculation for the system class.

### `mvst_game_average`: ergodic zero-sum value

The call `res = mvst_game_average(sys, opts)` estimates the average
payoff for the constant deterministic game with additive forcing
in the second-moment equation. Choose `sys.gamma` above the critical
level. The routine integrates the homogeneous Riccati equation
over `opts.Tlong` (default 40) to approximate $P_\infty$.
For a constant covariance rate `sys.W` the estimate is
$\langle P_\infty,W\rangle$. For a periodic rate, specify a function
handle `sys.W` and its period `sys.Tp`. The routine averages this
pairing by trapezoidal quadrature. A jump increment `sys.Wk` once
per period adds $\langle P_\infty,W_k\rangle/T_p$.

```matlab
sys = struct('A',[-1 0.5;0 -2],'Bu',[1;0.5],'Bw',[0.3;0.6],'Q',eye(2),'Ru',1);
g = mvst_game_gamma(sys); sys.gamma = 1.3*g.gammastar; sys.W = eye(2);
r = mvst_game_average(sys);
fprintf('gammastar=%.4f rho=%.4f error=%.1e\n',g.gammastar,r.rho,r.residual);
```
```
gammastar=0.3839 rho=0.7496 error=3.7e-10
```

The fields `res.Pinf`, `res.Ku` and `res.Kw` give the approximate
value matrix and the two Riccati gains. Check the equation error
`res.residual` and the closed-loop stability before interpreting the result.

### `mvst_game_mixed`: mixed H2 / H-infinity design

The call `res = mvst_game_mixed(sys, opts)` applies a Gauss-Seidel
iteration to a nonzero-sum game. At fixed disturbance feedback,
the designer minimizes the quadratic cost with weights `Q`, `Su`
and `Ru`. At fixed control feedback, the disturbance maximizes
the integral of $x^*Qx-\gamma^2 w^*w$. Specify `sys.gamma`.
For bounded disturbance value matrices the disturbance gain
tends to zero as $\gamma$ increases without bound. The limiting
control equation is then the pure $H_2$ equation.

```matlab
sys = struct('A',[-1 0.5;0 -2],'Bu',[1;0.5],'Bw',[0.3;0.6],'Q',eye(2),'Ru',1,'Su',zeros(2,1));
sys.gamma = 2*0.3840;                       % about twice the critical level
r = mvst_game_mixed(sys);
fprintf('iters=%d residual=%.1e h2cost=%.4f\n',r.iters,r.residual,r.h2cost);
```
```
iters=8 residual=6.0e-11 h2cost=0.7082
```

The gains are `res.Ku = [-0.4606 -0.2072]` and
`res.Kw = [0.1978 0.2655]`. Check `res.residual` and `res.iters`.
Reaching `opts.maxit` can leave `res.feasible` true without
convergence. A failed iteration does not determine the critical level.

### `mvst_game_nash`: N-player Nash equilibrium

The call `res = mvst_game_nash(sys, opts)` applies Gauss-Seidel
iteration to the coupled Riccati equations. Use one cell per player
in `sys.Bu` and `sys.Q` and a cell of cells for `sys.R`.
The entry `sys.R{i}{j}` weights the control of player `j` in
the cost of player `i`. In the two-player zero-sum example below,
a Nash equilibrium is a saddle point.

```matlab
sys = struct('A',[-1 0.5;0 -2],'Bu',{{[1;0.5],[0.3;0.6]}},'Q',{{eye(2),-eye(2)}},'R',{{{1,-4},{-1,4}}});
r = mvst_game_nash(sys);
fprintf('iters=%d residual=%.1e cost=%s\n',r.iters,r.residual,mat2str(r.cost,4));
```
```
iters=3 residual=4.8e-14 cost=[0.665 -0.665]
```

The entries `res.K{i}` and `res.P{i}` are the final gains and
value matrices. Check `res.iters`, `res.residual`, stability and
the best-response conditions before claiming an equilibrium.
The two costs in this example have opposite signs.

### `mvst_game_sd_held` and `mvst_game_gamma_sd_held`: held-input sampled-data game

`out = mvst_game_sd_held(A,Bu,Bw,Q,Ru,gam,Tp,Dwc,Nmax,tol)` solves by backward
iteration the periodic HJI Riccati equation of the zero-sum game on a
sampled-data plant whose control is held between samples of period `Tp`
(`Dwc` is the optional disturbance-multiplicative noise matrix, `[]` for none).
`[gstar,lo,out] = mvst_game_gamma_sd_held(A,Bu,Bw,Q,Ru,Tp,Dwc)` estimates
the stabilizing level by bisection. The accepted level is `gstar` and
`lo` is the last rejected trial, or zero if all trials passed. The search
stops at the requested relative width or after 100 bisections. A rejection
can result from the iteration limit or a small positive pivot. The two
numbers need not bracket the exact infimum.

```matlab
A=[-1 0.5;0 -2]; Bu=[1;0.5]; Bw=[0.3;0.6]; Q=eye(2); Ru=1; Tp=0.2;
[gstar,lo] = mvst_game_gamma_sd_held(A,Bu,Bw,Q,Ru,Tp,[]);
o = mvst_game_sd_held(A,Bu,Bw,Q,Ru,1.2*gstar,Tp,[]);
fprintf('gstar=%.4f ok=%d reason=%s Ku=%s\n',gstar,o.ok,o.reason,mat2str(o.Ku,4));
```
```
gstar=0.3839 ok=1 reason=converged Ku=[-0.4623 -0.2479]
```

The iteration starts at zero and uses complete periods. Each period
includes the initial sample and excludes the terminal sample. The solver
scales the state in an eigenbasis of `Q` and checks the relative change of
the plant block. An extra period gives the jump error `out.jumpRes` in
the original coordinates. The relative correction `out.correction` is
computed from the linearization of the period map in scaled coordinates.
Both relative tests use `tol` (default `1e-10`).

`out.ok` requires convergence, a positive control pivot, a flow pivot
above the numerical margin and both spectral radii below one. The margin
for the flow pivot divided by the squared disturbance level is the square
root of the relative integration tolerance. The state transition with
zero disturbance gives `out.controlRadius`. The second moment with both
Riccati gains gives `out.jointRadius`. The sample gain is `out.Ku`.
These tests do not establish that the maximizing gain attains the value.

On failure, `out.reason` is `'escape'`, `'isaacs_flow'`, `'isaacs_jump'`,
`'blowup'`, `'maxiter'` or `'verification'`. Near the critical level,
increase `Nmax` and compare the estimates.

### Games with Poissonian jumps

For the direct Poisson routines, pass the reset matrices and rates
as `Jc` and `lam`. The optional cells `BuJc`, `BwJc` and `Rdc`
give the jump control and disturbance matrices and control weights.
For each active reset, `mvst_game_dre_ct_poisson` checks both
diagonal block signs at the integration nodes. It raises an error
if a check fails or integration stops early. The Poisson branch of
`mvst_game_gamma` uses `Jf` and `lamf` and passes the state
diffusion channels without jump control or jump disturbance data.

With zero terminal weight, `mvst_game_gamma_ct_poisson` searches over
the prescribed horizon. It rejects trials if the matrix norm reaches
$10^6$ or the norm in scaled coordinates exceeds $10^{12}$. The default
relative tolerance is $10^{-3}$. Specifying `rtol` also sets the default
lower margin on the disturbance pivot divided by $\gamma^2$ to $10^{-6}$
instead of zero. Use `threl` to set this margin explicitly.

The routine returns an accepted level or raises an error if none is found.
Check `info.converged` for the requested relative width. `info.lo` is the
last rejected level or zero if there was none. Numerical rejection does
not prove infeasibility.

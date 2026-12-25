# 8. Games

[Manual index](index.md) | Prev: [Dissipativity](07-dissipativity.md) | Next: [Dissipative synthesis](09-dissipative-synthesis.md)

This chapter covers the state-feedback zero-sum `H_infinity` game and the numerical
level returned by `mvst_game_gamma` (method `S.gamegamma`) and the SOS
relaxation of `mvst_game_sos`. It corresponds to the book chapter **Differential
Games** of the companion monograph. The section below states the game in full so
the chapter is self-contained.

## Mathematical setting

**The two-player system.** The state `x` is driven by a **minimizing** control
`u` (mu channels) and a **maximizing** disturbance `w` (mw channels):

$$
\mathrm{d}x = (A x + B_u u + B_w w)\,\mathrm{d}t
   + \sum_l (A_l x + B_l u)\,\mathrm{d}W_l .
$$

The toolbox carries `A` (`A0`), the control input `Bu`, the disturbance input
`Bw`, the state weight `Q`, and the control weight `Ru`.

**The minimax payoff.** With `Q >= 0`, `Ru > 0`, and a disturbance penalty
`gamma^2`, the players share the quadratic cost, linear in the joint second
moment `X`,

$$
J(u,w) = \int_0^\infty \Big(\langle Q, X_1\rangle + \langle R_u, X_{22}\rangle
    - \gamma^2 \langle I, X_{33}\rangle\Big)\,\mathrm{d}t
   = \mathbb{E}\int_0^\infty \big(\lVert z\rVert^2 - \gamma^2 \lVert w\rVert^2\big)\,\mathrm{d}t ,
$$

where `z = [Q^{1/2} x;  R_u^{1/2} u]` is the performance output and
`X_{22}, X_{33}` are the control and disturbance second-moment blocks. The
minimizer picks `u` to reduce `J`, the maximizer picks `w` to increase it. The
negative sign on the `w`-block encodes the opposing objective. The game value is
the saddle

$$
J^{\circ} = \min_{u} \max_{w}  J(u,w) .
$$

**Isaacs condition.** The value is well defined (min-max equals max-min, a
saddle point exists) when **Isaacs' condition** holds: the bottom-right Isaacs
block of the augmented weight,

$$
\mathcal{G} = \begin{bmatrix} R_u & 0 \\ 0 & -\gamma^2 I \end{bmatrix}
\qquad (\mathcal{G}_{uu} = R_u \succ 0,  \mathcal{G}_{ww} = -\gamma^2 I \prec 0),
$$

has the saddle inertia that lets the order of min and max be exchanged.
`G` is **indefinite** (positive on the control block, negative on the
disturbance block); this indefiniteness is what separates the game from ordinary
optimal control.

**The game generalized Riccati equation (game GRE).** The saddle is
characterized by a stabilizing Hermitian solution `P >= 0` of the indefinite
(Hamilton-Jacobi-Isaacs) Riccati equation

$$
\operatorname{He}(A^{*}P) + Q
   - P B_u R_u^{-1} B_u^{*} P
   + \tfrac{1}{\gamma^2}  P B_w B_w^{*} P = 0 ,
$$

whose defining feature is the `+ (1/gamma^2)` disturbance term (opposite in sign
to the control term). The saddle policies are the two central gains

$$
K_u = -R_u^{-1} B_u^{*} P \quad (\text{optimal control}),
\qquad
K_w = \tfrac{1}{\gamma^2} B_w^{*} P \quad (\text{worst-case disturbance}).
$$

For the deterministic continuous-time game, assume that $(A,B_u)$ is
stabilizable, $(Q^{1/2},A)$ is detectable, $Q\geq0$ and $R_u>0$.
The infimum of the achievable attenuation levels is denoted by
$\gamma^\star$. For $\gamma>\gamma^\star$, the stabilizing solution
of the game Riccati equation yields a state-feedback gain. The solver
tests successive values of $\gamma$ by bisection.

## The bounded-real interpretation, in the toolbox

A feasible sum-of-squares certificate gives a sufficient level.
A failed numerical test alone does not establish infeasibility.

## Critical level: `S.gamegamma`

`S.gamegamma` computes `gamma*` by gamma-bisection over the game Riccati of the
resolved class. Supply the state weight `Q`, control weight `R`, control input
`B`, and disturbance input `Bw` through the factory:

```matlab
S = mvst.System.ct([0 1;-1 -0.5], [0;1], 'Q', eye(2), 'R', 1, 'Bw', [1;0]);
r = S.gamegamma();
fprintf('gamma* = %.6f  method=%s\n', r.gammastar, r.method);
```
```
gamma* = 1.293272  method=ct
```

For constant continuous-time data, `res.P` solves the algebraic
game Riccati equation at `res.gammastar` to numerical tolerance.
The fields `equationError` and `thetaMin` of `res.info` give the
relative equation error and the smallest eigenvalue of the disturbance
block. The fields `controlAbscissa` and `saddleAbscissa` must both be
negative. The upper endpoint is a numerically accepted level. A
rejected trial at `res.info.lo` need not be infeasible.

For a function handle `A`, the calculation concerns the finite horizon
`Tlong`. The coupled Markov jump and Poisson shooting methods also use
finite horizons. With a sampling period `Tbar` or `Tp`, the control
is held between samples. The sampled-data method requires a constant
plant, an identity state reset, zero cross weight, no state or control
diffusion and at most one disturbance diffusion channel. It returns
the pre-sample value matrix `res.P` and the gain `res.info.Ku`.

## SOS relaxation: `mvst_game_sos`

`mvst_game_sos(sys, game, dwell, mode)` returns the critical level and central
gains over every dwell-time type of the chapter.

**Caveat.** The book's game Riccati inequality is not jointly convex in
the dual variable (the Isaacs block `G` is indefinite, so the generalized Schur
complement is rational in `P` and paired with the saddle-inertia condition), so
it cannot be handed to an SDP solver as stated. This routine instead solves the
sufficient convex relaxation from the classical bounded-real change of
variables. For the separated continuous-time LTI game (zero cross term) the
relaxation is **exact** and reproduces the true `gamma*`; for the
timer-dependent / dwell-time certificates it returns a certified **upper bound**
for the chosen certificate degree.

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
SOS gamma=1.293300  Riccati gamma*=1.293272
```

The SOS value (1.293300) and the Riccati value (1.293272) differ by about 0.000028. The `dwell` struct extends to `'discrete'`,
`'periodic'`, `'minimum'`, and `'range'`, and the system may carry
state-multiplicative and Poisson jump data. This routine requires SOSTOOLS and
an SDP backend. For the example above, `S.gamegamma` needs only base MATLAB.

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
Riccati gamma* = 1.336044   SOS gamma = 1.336055   |diff| = 1.05e-05
Ku = [-10.545 -8.2404]
Kw = [9.2393 5.9075]
  gamma=1.2024 (=0.90*gamma*)  feas=0
  gamma=1.4696 (=1.10*gamma*)  feas=1
```

The Riccati and SOS calculations give 1.336044 and 1.336055,
respectively. The two gains are evaluated at the Riccati value.
The SOS program gives a certificate at 1.4696 and none at 1.2024.

## Further game engines

These engines are called directly as `mvst_*` functions; the object method
`S.gamegamma` covers the critical level only.

### `mvst_game_average`: ergodic zero-sum value

`res = mvst_game_average(sys, opts)` returns the long-run average value `rho` of
the zero-sum game under a persistent forcing `sys.W` (a constant covariance, or
a handle `@(t)` with period `sys.Tp`), at a level `sys.gamma` above the critical
level. The homogeneous part is the H-infinity game dual; the value is linear in
the forcing.

```matlab
sys = struct('A',[-1 0.5;0 -2],'Bu',[1;0.5],'Bw',[0.3;0.6],'Q',eye(2),'Ru',1);
g = mvst_game_gamma(sys); sys.gamma = 1.3*g.gammastar; sys.W = eye(2);
r = mvst_game_average(sys);
fprintf('gammastar=%.4f rho=%.4f error=%.1e\n',g.gammastar,r.rho,r.residual);
```
```
gammastar=0.3839 rho=0.7496 error=3.7e-10
```

`res.Pinf` is the homogeneous game dual and `res.Ku`, `res.Kw` the saddle gains.

### `mvst_game_mixed`: mixed H2 / H-infinity design

`res = mvst_game_mixed(sys, opts)` solves the mixed design as a two-player
nonzero-sum Nash game: the designer carries the H2 control cost, the fictitious
disturbance carries the bounded-real cost at level `sys.gamma` (required). The
two coupled Riccati legs are solved by a Gauss-Seidel iteration. As `gamma`
grows, the solution tends to the pure H2 solution and `Kw` to zero.

```matlab
sys = struct('A',[-1 0.5;0 -2],'Bu',[1;0.5],'Bw',[0.3;0.6],'Q',eye(2),'Ru',1,'Su',zeros(2,1));
sys.gamma = 2*0.3840;                       % about twice the critical level
r = mvst_game_mixed(sys);
fprintf('iters=%d residual=%.1e h2cost=%.4f\n',r.iters,r.residual,r.h2cost);
```
```
iters=8 residual=6.0e-11 h2cost=0.7082
```

The gains are `res.Ku = [-0.4606 -0.2072]` and `res.Kw = [0.1978 0.2655]`. Below
the critical level the iteration does not converge.

### `mvst_game_nash`: N-player Nash equilibrium

`res = mvst_game_nash(sys, opts)` solves the coupled generalized Riccati system
of an N-player game by a Gauss-Seidel sweep. `sys.Bu`, `sys.Q` are 1-by-N cells
and `sys.R{i}{j}` is player `i`'s weight on control `j`. A two-player zero-sum
instance reproduces the H-infinity saddle.

```matlab
sys = struct('A',[-1 0.5;0 -2],'Bu',{{[1;0.5],[0.3;0.6]}},'Q',{{eye(2),-eye(2)}},'R',{{{1,-4},{-1,4}}});
r = mvst_game_nash(sys);
fprintf('iters=%d residual=%.1e cost=%s\n',r.iters,r.residual,mat2str(r.cost,4));
```
```
iters=3 residual=4.8e-14 cost=[0.665 -0.665]
```

`res.K{i}` and `res.P{i}` are the equilibrium gains and duals; the zero-sum
costs are opposite, as expected.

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

Supply the reset matrices and rates in `Jc` and `lam`. The optional
cells `BuJc`, `BwJc` and `Rdc` give the jump control and disturbance
matrices and the control weights. For each active reset,
`mvst_game_dre_ct_poisson` checks the strict signs of both diagonal
blocks at the integration nodes. It raises an error if a check fails or
the integration stops early.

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

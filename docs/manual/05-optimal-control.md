# 5. Optimal control

[Manual index](index.md) | Prev: [Stabilization](04-stabilization.md) | Next: [Steering](06-steering.md)

This chapter covers linear-cost optimal control over the three horizons and the
sum-of-squares (SOS) layer that reproduces it by a dual storage-function
program. It corresponds to the book chapter **Linear-Cost Optimal Control** of
the companion monograph. The section below states the problem in full so that
the chapter is self-contained; no access to the book is assumed.

## Mathematical setting

**The system.** The object of study is a linear Hermitian matrix-valued system.
The concrete case is a controlled diffusion whose state `x(t)` in `C^n` and
control `u(t)` in `C^m` evolve as

$$
\mathrm{d}x = (A x + B u)\,\mathrm{d}t
  + \sum_{l} (A_l x + B_l u)\,\mathrm{d}W_l ,
$$

with independent scalar Brownian increments. The Riccati solvers
accept Poisson state resets $x^+=J_r x$ at rates $\lambda_r$ through
`Jf` and `lamf`. For these solvers $B_{J,r}=0$ in the expressions below.
A control acting at the jump requires a separate minimization.

**Why matrices.** All second-order information is carried by the joint
second-moment matrix

$$
X(t) = \mathbb{E}\begin{bmatrix} x \\ u \end{bmatrix}
                    \begin{bmatrix} x \\ u \end{bmatrix}^{*}
     = \begin{bmatrix} X_1 & X_2 \\ X_2^{*} & X_3 \end{bmatrix}
     \succeq 0 ,
\qquad
X_1 = \mathbb{E}[x x^{*}],  X_3 = \mathbb{E}[u u^{*}] .
$$

`X(t)` is a Hermitian positive-semidefinite matrix trajectory, and every cost
and constraint of the theory is **linear** in `X`.

**The linear cost.** With the augmented cost weight

$$
Z = \begin{bmatrix} Q & S \\ S^{*} & R \end{bmatrix} \succeq 0,
\qquad Q = Q^{*} \succeq 0,  R = R^{*} \succ 0,
$$

the running cost is the inner product `<Z,X> = tr(ZX)`, which unfolds to the
familiar LQ integrand

$$
\langle Z, X\rangle = \operatorname{tr}(Q X_1) + 2 \Re\operatorname{tr}(S^{*} X_2)
   + \operatorname{tr}(R X_3)
   = \mathbb{E}\left[ x^{*}Q x + 2 \Re(x^{*}S u) + u^{*}R u \right].
$$

The **finite-horizon** cost over `[0,T]`, with terminal weight `Z_T` on the
state block `X_1(T)`, is

$$
J_T = \int_{0}^{T} \langle Z, X(t)\rangle\,\mathrm{d}t
      + \langle Z_T, X_1(T)\rangle .
$$

The **infinite-horizon** cost and the **long-term average** cost rate are

$$
J_\infty = \int_{0}^{\infty} \langle Z, X(t)\rangle\,\mathrm{d}t ,
\qquad
\rho = \lim_{T\to\infty} \frac{1}{T} J_T
     = \sum_{i} \pi_i^{\mathrm{ss}} \langle P_i, W_i\rangle ,
$$

where $W_i$ is the additive noise covariance in mode $i$ and
$\pi^{\mathrm{ss}}$ is the limiting distribution for the specified
initial law. Each closed class contributes its stationary law weighted
by the probability of entering that class. For two absorbing modes the
limiting distribution is the initial distribution.

**The impulsive generalized Riccati equation (I-GRE).** Optimality is certified
by a dual variable `P = P^*` in `C^{n x n}`, using the Hermitian-part operator
`He(M) = M + M^*`, through the three flow blocks

$$
\begin{aligned}
(\mathcal{C}_Z)_1 &= \operatorname{He}(A^{*}P) + Q
   + \textstyle\sum_l A_l^{*} P A_l
   + \textstyle\sum_r \lambda_r (J_r^{*} P J_r - P) , \\
(\mathcal{C}_Z)_2 &= P B + S
   + \textstyle\sum_l A_l^{*} P B_l
   + \textstyle\sum_r \lambda_r J_r^{*} P B_{J,r} , \\
(\mathcal{C}_Z)_3 &= R
   + \textstyle\sum_l B_l^{*} P B_l
   + \textstyle\sum_r \lambda_r B_{J,r}^{*} P B_{J,r} ,
\end{aligned}
$$

In the nonsingular case `(C_Z)_3 > 0` the finite- and
infinite-horizon I-GRE are the backward differential and the algebraic Riccati
equations

$$
-\dot P = (\mathcal{C}_Z)_1 - (\mathcal{C}_Z)_2 (\mathcal{C}_Z)_3^{-1} (\mathcal{C}_Z)_2^{*},
\quad P(T) = Z_T
\qquad\text{and}\qquad
(\mathcal{C}_Z)_1 - (\mathcal{C}_Z)_2 (\mathcal{C}_Z)_3^{-1} (\mathcal{C}_Z)_2^{*} = 0 .
$$

The optimal state-feedback gain and the optimal cost are

$$
K^{\star} = -(\mathcal{C}_Z)_3^{-1} (\mathcal{C}_Z)_2^{*} ,
\qquad
J^{\star} = \langle P, X_0\rangle = \operatorname{tr}(P X_0) ,
$$

with `X_0 = X_1(0)` the initial second moment. The Riccati solvers require a positive definite input block at
each evaluation. They reject a singular or indefinite block. A stationary
point alone need not minimize the cost. The finite-horizon solver returns
a cost only after reaching the initial time.

For the infinite horizon the solver seeks a stabilizing solution. It
checks the algebraic equation and the spectrum of the closed-loop
second-moment generator, including mode transitions and Poisson resets.
Failure to verify a solution raises an error. This outcome alone does
not prove that the optimal cost is infinite. Without detectability the
unrestricted minimum can differ from the minimum over stabilizing
controls. For example, for $\dot x=x+u$ and running cost $u^2$, zero
control has zero cost, whereas the stabilizing Riccati solution is
$P=2$ and gives $u=-2x$.

**What the solver returns.** Each engine returns the dual `P` (the I-GRE
solution), the gain `K^star`, and the cost: `.cost = <P,X0>` for the finite and
infinite horizons, `.rho` for the average horizon.

## The three horizons

A system carries the quadratic-cost blocks `Q`, `R` (and optionally `S`, the
terminal weight `ZT`, the initial covariance `X0`, and the noise intensity `W`).
Three methods price the three horizons of the chapter:

- `S.ocfinite(T)`: the finite-horizon differential I-GRE on `[0,T]` integrated
  backward from `P(T) = Z_T`, via `mvst_solve_finite`;
- `S.ocinfinite()`: the algebraic I-GRE, via
  `mvst_solve_infinite`;
- `S.ocaverage()`: the long-term average cost rate `rho`, via
  `mvst_solve_average`.

### Finite and infinite horizon

The finite-horizon cost is `<P(0), X0>` for the built initial covariance; here
`X0 = I`, so the reported cost is `trace(P(0))`. As the horizon grows it
approaches the infinite-horizon cost:

```matlab
S = mvst.System.ct([-1 0;0 -2], [1;1], 'Q', eye(2), 'R', 1, 'X0', eye(2));
fprintf('finite cost(T=3) = %.6f\n', S.ocfinite(3).cost);
fprintf('infinite cost = %.6f\n', S.ocinfinite().cost);
```
```
finite cost(T=3) = 0.660876
infinite cost = 0.661064
```

The finite-horizon value (0.660876) sits just below the infinite-horizon value
(0.661064), as expected for a converging horizon: the finite horizon accrues
strictly less cost than the infinite one, and closes the gap as `T` grows.

### Average cost

The method `S.ocaverage` uses the additive noise covariance `W`.
The finite and infinite total costs refer to the system without this forcing.

```matlab
S = mvst.System.ct([-1 0;0 -2], [1;1], 'Q', eye(2), 'R', 1, 'W', eye(2));
fprintf('average rho = %.6f\n', S.ocaverage().rho);
```
```
average rho = 0.661064
```

The result contains the limiting probabilities `piss`, the expected
average cost rate `rho` and the mode-dependent matrices `P` and `K`.
If several closed classes are accessible, the rate along one trajectory
can depend on the class reached.

## Worked case study: horizon convergence and the closed loop

The following example compares the finite-horizon and infinite-horizon
costs and evaluates the eigenvalues of the closed-loop matrix.

```matlab
S = mvst.System.ct([-1 0.2; 0 -2], [1;0.5], ...
                   'Q', eye(2), 'R', 2, 'X0', eye(2), 'W', 0.3*eye(2));
for T = [0.5 1 2 5 10]
    fprintf('T=%5.1f  cost=%.6f\n', T, S.ocfinite(T).cost);
end
ri = S.ocinfinite();
fprintf('infinite cost = %.6f  (iters=%d, error=%.2e)\n', ...
        ri.cost, ri.iters, ri.residual);
fprintf('average rho    = %.6f\n', S.ocaverage().rho);
K = ri.K{1};
fprintf('optimal gain K = %s\n', mat2str(K,5));
Acl = [-1 0.2;0 -2] + [1;0.5]*K;
fprintf('eig(A)   = %s\n', mat2str(sort(eig([-1 0.2;0 -2])),5));
fprintf('eig(Acl) = %s\n', mat2str(sort(eig(Acl)),5));
[Pr,Kr] = mvst_care_ct(mvst_mode([-1 0.2;0 -2],[1;0.5],eye(2),2,'X0',eye(2)));
fprintf('||K-Kcare|| = %.1e   ||P-Pcare|| = %.1e\n', ...
        norm(K-Kr,'fro'), norm(ri.P{1}-Pr,'fro'));
```
```
T=  0.5  cost=0.523734
T=  1.0  cost=0.650952
T=  2.0  cost=0.693441
T=  5.0  cost=0.697055
T= 10.0  cost=0.697057
infinite cost = 0.697057  (iters=1, error=2.34e-12)
average rho    = 0.209117
optimal gain K = [-0.2286 -0.071784]
eig(A)   = [-2;-1]
eig(Acl) = [-2.0173;-1.2472]
||K-Kcare|| = 0.0e+00   ||P-Pcare|| = 0.0e+00
```

The finite-horizon cost increases from 0.523734 to 0.697057.
At ten time units the cost agrees with the infinite-horizon value to
six decimal places. The eigenvalues of the closed-loop matrix are
approximately $-1.25$ and $-2.02$. The last line compares the object
method with a direct call to the same algebraic solver.

## SOS layer: `mvst_oc_sos`

`mvst_oc_sos` solves the same infinite-horizon problem by the dual
(storage-function) SOS / LMI program of the chapter. Instead of integrating the
Riccati equation it maximizes `<P,X0>` over all `P` for which the augmented KYP
matrix

$$
\mathcal{C}_Z(P) =
\begin{bmatrix} (\mathcal{C}_Z)_1 & (\mathcal{C}_Z)_2 \\
                (\mathcal{C}_Z)_2^{*} & (\mathcal{C}_Z)_3 \end{bmatrix} \succeq 0
$$

is a matrix sum of squares in the indeterminates `[x;u]`. This is the
pre-Schur (bounded-real) form of the I-GRE, and the maximizer is exactly the
stabilizing solution `P^star`, from which the gain is recovered as
`K^star = -(C_Z)_3^{-1}(C_Z)_2^*`. The routine returns a primal cost, a dual
(moment) cost, and the recovered `P` and `K`. The multiplicative-noise and
Poisson terms enter `P` linearly, so the program stays affine. The example
below builds a thin mode, solves the algebraic Riccati equation with
`mvst_care_ct`, then the SOS dual, and compares:

```matlab
md = mvst_mode([-1 0;0 -2], [1;1], eye(2), 1, 'X0', eye(2));
[Pr,Kr] = mvst_care_ct(md);
r1 = mvst_oc_sos(md);
fprintf('SOS cost primal=%.6f  dual=%.6f\n', r1.cost.primal, r1.cost.dual);
fprintf('||P_sos-P_ric||=%.2e  ||K_sos-K_ric||=%.2e\n', ...
        norm(r1.P-Pr,'fro'), norm(r1.K-Kr,'fro'));
```
```
SOS cost primal=0.661064  dual=0.661064
||P_sos-P_ric||=4.80e-10  ||K_sos-K_ric||=5.33e-10
```

The SOS primal and dual costs coincide (0.661064) and match the
infinite-horizon value above, and the recovered `P` and `K` agree with the
Riccati solution to within $10^{-9}$ in Frobenius norm. The multi-mode / dwell-time
variant is `mvst_oc_sos_modes`, which handles the periodic, minimum, and range
dwell-time regimes by a timer-dependent certificate. The SOS layer requires
SOSTOOLS and an SDP backend; the Riccati horizons need only base MATLAB.

## Dwell-time optimal control

### `mvst_oc_dwell`: causal minimum and range dwell-time control

`res = mvst_oc_dwell(md, jump, opts)` computes a causal feedback and tests
sufficient conditions for a cost bound. The bound may exceed the optimal cost.
Use a mode from `mvst_mode` or a function `md(tau)` of elapsed time.
The constant jump data are `J`, `Bd`, `Qd` and `Rd`. Use positive definite
control pivots. Set `opts.X10` to the initial second moment.

For `opts.dwell = 'min'` the data must be constant from `opts.Tmin` onward.
The solver alternates the jump Riccati map and backward flow integration
over the minimum dwell-time. At each jump it evaluates the cost with
the computed gain to avoid cancellation in the Riccati update.
It checks the free-phase inequality and
keeps the flow gain constant from `opts.Tmin` onward. For `'range'` it
continues the integration forward to `opts.Tmax` and checks the relaxed
jump inequality at `max(opts.ngrid,25)` equally spaced times.
The default value of `opts.ngrid` is 200.

```matlab
md   = mvst_mode([-1 0.5;0 -0.8],[0;1],eye(2),1);
jump = struct('J',1.2*eye(2),'Bd',[0;1],'Qd',0.05*eye(2),'Rd',1);
r = mvst_oc_dwell(md,jump,struct('dwell','min','Tmin',1,'X10',eye(2)));
fprintf('Jbound=%.4f feas=%d Kd=%s\n',r.Jbound,r.feas,mat2str(r.Kd,4));
```
```
Jbound=1.0655 feas=1 Kd=[-0.0974 -0.4166]
```

`res.P0` is the matrix at the start of the interval and `res.Kc(tau)`
is the flow gain. The jump gain is `res.Kd` for minimum dwell-time
and `res.Kd(tau)` for range dwell-time. With the constant jump data
used here the latter function returns the same matrix at every jump.

Check `res.feas` before using the gains or the cost estimates.
A true value corresponds to `res.status = 'passed'`. The status
`'violated'` indicates a violation of the tested inequality for the
computed candidate. The status `'inconclusive'` indicates that the
numerical checks could not establish the bound. In either case
`res.feas` is false and both `res.Jbound` and `res.rho` are empty.
Neither outcome rules out another feasible solution.

The iteration stops when the relative change in the Frobenius norm
is at most `min(opts.tol,1e-9)`. A small change can occur far from a
fixed point. The solver therefore evaluates the returned gains over
repeated intervals of length `opts.Tmin`. In an orthonormal basis
of symmetric matrices, the backward map for these fixed gains is
`p -> M*p + b`. The solver requires the spectral radius of `M` to
be less than one. It also requires the smallest singular value of
the identity minus `M` to exceed `1e-7*max(1,norm(M))`. It compares
the cost matrix obtained from this linear system and the result
of another Riccati step with `res.P0`. In each direction the absolute
difference must be at most `1e-6` times the mean of the two quadratic
forms. These additional checks can reject a valid solution, for
instance when some states incur no cost.

The free-phase or relaxed jump inequality must also pass. The solver
rejects positive eigenvalues and treats nonzero eigenvalues within
`1e-8` times the sum of the norms of the terms as inconclusive
unless a larger positive eigenvalue already violates the inequality.
The free-phase test also evaluates the inequality with the returned
gain to check for cancellation. At equality with a nonzero terminal
matrix, the solver checks for exponential decay of the frozen system
unless the norm bound is zero. It requires a
decay rate greater than `1e-8` times an upper bound on the norm of
the generator before cancellation. On the finite timer interval, the
solver also checks that the product of this norm bound, the interval
length and machine precision does not exceed `1e-8` at the sampled
times. If a cross weight is present, the running cost under the computed
gain must be at least $10^{-8}$ times the sum of the state and
input costs in each direction at these times. Otherwise cancellation
can conceal a positive cost. These are conservative numerical safeguards.
For range dwell-time the inequality must hold between grid points
as well. The solver checks only the grid.

With zero additive forcing, `res.Jbound` estimates the bound obtained
by pairing `res.P0` with `opts.X10`.

For `opts.mode = 'average'`, `res.rho` estimates the average cost bound
by quadrature. Set `opts.W` and `opts.Wjp` to the flow and jump forcing.
For minimum dwell-time, specify the constant tail `opts.Winf` and the
limiting jump rate `opts.nu`. They default to the forcing at `opts.Tmin`
and `1/opts.Tmin`, respectively. For range dwell-time, `opts.mu` is the
limiting probability density of the interval lengths, uniform by default.
The rate is the reciprocal of the mean length. A supplied rate must agree
with this value. If the two limits coincide, every interval has that
length and the density is ignored.

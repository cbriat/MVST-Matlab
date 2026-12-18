# 6. Steering

[Manual index](index.md) | Prev: [Optimal control](05-optimal-control.md) | Next: [Dissipativity](07-dissipativity.md)

This chapter covers finite-time optimal covariance steering: driving the state
second-moment covariance to a prescribed target over a horizon. It corresponds
to the book chapter **Steering** of the companion monograph. The section below
states the problem in full so the chapter is self-contained.

## Mathematical setting

**The problem.** Take the controlled diffusion of the previous chapter,

$$
\mathrm{d}x = (A x + B u)\,\mathrm{d}t
  + \sum_l (A_l x + B_l u)\,\mathrm{d}W_l ,
\qquad x(0) \sim ( \cdot , \Sigma_0) ,
$$

and track only its state covariance

$$
\Sigma(t) = \mathbb{E}\big[x(t)x(t)^{*}\big] \in \mathbb{H}^{n}_{\succeq 0} .
$$

Covariance steering asks for a control policy that moves this Hermitian
positive-semidefinite matrix from a given start to a given end over a fixed
horizon:

$$
\text{find } u(\cdot) \text{ such that }
\Sigma(0) = \Sigma_0  \longrightarrow  \Sigma(T) = \Sigma_f ,
$$

with `Sigma_f = Sigma_f^* >= 0` the prescribed terminal covariance. Under a
linear state feedback `u = K(t) x` the closed-loop covariance obeys the matrix
Lyapunov (Riccati-type) flow

$$
\dot\Sigma = (A + B K)\Sigma + \Sigma (A + B K)^{*}
   + \sum_l (A_l + B_l K)\Sigma (A_l + B_l K)^{*} ,
\qquad \Sigma(0) = \Sigma_0 .
$$

**Reachability.** Controllability of the pair `(A,B)` alone does not imply
that every target covariance is reachable. For instance, in the absence
of additive forcing, the zero initial covariance remains zero under every
bounded linear state feedback.

**The feedback construction.** For zero state and cross weights, we minimize
the expected control energy subject to the two covariance constraints.
For a symmetric multiplier `M`, the backward Riccati equation is

$$
-\dot P = \operatorname{He}(A^{*}P) + \sum_l A_l^{*} P A_l
   - \big(P B + \textstyle\sum_l A_l^{*}P B_l\big) \Theta^{-1}
     \big(P B + \textstyle\sum_l A_l^{*}P B_l\big)^{*} ,
\qquad P(T) = M ,
$$

where the input block must be positive definite. The terminal multiplier
may be indefinite. Hence, positive definiteness of `R` alone does not
suffice. The corresponding gain is given by

$$
K(t) = -\Theta^{-1}\big(B^{*}P(t) + \textstyle\sum_l B_l^{*}P(t)A_l\big) ,
\qquad
\Theta = R + \textstyle\sum_l B_l^{*}P(t)B_l .
$$

For general weights, add $Q$ to the right-hand side of the Riccati
equation and $S$ to $PB+\sum_l A_l^*PB_l$. Add $S^*$ to the corresponding
factor in the gain.

The gain is then propagated **forward** through the closed-loop Lyapunov flow
above to obtain `Sigma(T; M)`. The steering law is the multiplier `M` at which
the terminal covariance hits the target:

$$
\Phi(M) := \Sigma(T; M) - \Sigma_f = 0 .
$$

The solver uses a damped Newton iteration. The gap is the Euclidean norm
of the upper triangular entries of the terminal covariance error, including
the diagonal. The initial and target covariances must be real, symmetric
and positive semidefinite. The equations exclude additive forcing.

## `S.steer`

`S.steer(Xf, T)` steers the state covariance from its initial value to the
target `Xf` over `[0,T]` by exactly this forward-backward algorithm: for a
symmetric terminal multiplier `M` it runs the backward I-GRE from `P(T) = M` to
obtain the time-varying gains, propagates the closed-loop covariance forward,
and solves `Sigma(T; M) = Xf` by the damped Newton core `mvst_steer_newton`.

The initial covariance defaults to the mode's `X0`. The example steers a
two-state diffusion from `Sigma(0) = I` to `Sigma(T) = 0.5 I` over one time
unit, with a full-rank input so the target is reachable:

```matlab
S = mvst.System.ct([-1 0;0 -1], eye(2), 'X0', eye(2));
r = S.steer(0.5*eye(2), 1);
fprintf('iters=%d  final gap=%.3e  class=%s\n', r.iters, r.res, r.class);
fprintf('Sigma(0) =\n'); disp(r.Sigma(:,:,1));
fprintf('Sigma(T) =\n'); disp(r.Sigma(:,:,end));
```
```
iters=7  final gap=1.975e-11  class=ct
Sigma(0) =
     1     0
     0     1
Sigma(T) =
    0.5000         0
         0    0.5000
```

Newton converges in 7 iterations to a terminal gap of about 2e-11, and the final
covariance is the requested `0.5 I`.

Result fields: `res.M` (optimal terminal multiplier), `res.t` and `res.Sigma`
(the covariance trajectory, an `n x n x nt` array), `res.K` (the optimal gain
object, shape depending on class), `res.res` (final gap norm), `res.iters`, and
`res.hist` (gap-norm history).

## Worked case study: an anisotropic target and the covariance trajectory

The isotropic example above hides the interesting behavior, because the two
axes move together. This case study steers a non-normal, weakly damped diffusion
to an **anisotropic, correlated** target and inspects the whole covariance path.
The target has off-diagonal correlation and eigenvalues `0.19` and `0.51`, so
the two principal axes must contract by different amounts.

Here we take the initial multiplier equal to `-0.5*eye(2)`.

```matlab
S  = mvst.System.ct([-0.5 1; 0 -0.5], eye(2), 'X0', eye(2));
Xf = [0.4 0.15; 0.15 0.3];
r  = S.steer(Xf, 2, struct('M0', -0.5*eye(2)));
fprintf('iters=%d  final gap=%.3e  class=%s\n', r.iters, r.res, r.class);
fprintf('Sigma(0) eig = %s\n', mat2str(sort(eig(r.Sigma(:,:,1)))',4));
fprintf('Sigma(T) eig = %s\n', mat2str(sort(eig(r.Sigma(:,:,end)))',4));
fprintf('Sigma(T) =\n'); disp(r.Sigma(:,:,end));
fprintf('||Sigma(T) - Xf|| = %.3e\n', norm(r.Sigma(:,:,end)-Xf,'fro'));
```
```
iters=13  final gap=5.802e-11  class=ct
Sigma(0) eig = [1 1]
Sigma(T) eig = [0.1919 0.5081]
Sigma(T) =
    0.4000    0.1500
    0.1500    0.3000
||Sigma(T) - Xf|| = 6.277e-11
```

The eigenvalues of the covariance change from 1 and 1 to approximately
0.19 and 0.51. The Frobenius norm counts both off-diagonal entries,
whereas the Newton iteration counts each symmetric pair once.

## Other classes and hard targets

`S.steer` dispatches on class: `ct`, `mjls`, `switched`, `sd` (sampled-data),
and `poisson` are supported, with time-varying variants detected automatically
when a drift is a function handle. Pass options through the fourth argument:

- `OPTS.X0`: initial covariance (required for `switched`, `sd`, `poisson`);
- `OPTS.M0` sets the initial Newton multiplier. The default is zero. For a
  difficult target, an initial estimate near the solution can improve convergence.
- `OPTS.tol` (default 1e-7) and `OPTS.maxit` (default 60).

The companion figure helpers `mvst_steer_ellipse` and `mvst_steer_components`
draw the book's steering figures from a `res` struct: the first plots the
covariance confidence ellipses at start, middle, and end, the second plots the
individual covariance entries against time. Steering uses only base MATLAB (no
SDP backend).

For switched systems, the modes occur in the specified order, cyclically,
with the same dwell-time `Td`. The solver restarts both integrations at
each interior switch. For a common reset matrix $J$, one has

$$
\Sigma(t_k^+) = J\Sigma(t_k^-)J^*, \qquad P(t_k^-) = J^*P(t_k^+)J.
$$

There is no reset at the terminal time. For Markov jump systems, the
initial covariance of mode $i$ is weighted by its probability `pi0(i)`.
The terminal constraint applies to the sum over all modes. For Poisson
jumps, each channel contributes its rate times the difference between
the covariance after and before the jump.

## Sampled-data steering

The input is zero until the first sample. The solver updates it at the
strictly interior sampling instants. The terminal constraint applies to the
state covariance, so the terminal matrix for the augmented state is
`blkdiag(M,zeros(m))`. The calculation excludes additive forcing.

For example, consider the scalar integrator with unit sampling period, unit
input weight and zero state weight. The only update occurs at time 1.

```matlab
S = mvst.System.sampled(0,1,1,1);
r = S.steer(0.25,2,struct('X0',1));
disp([r.M, r.K{1}, r.pivots(1)])
```

The result is approximately `[1, -0.5, 2]`. Both gains −0.5 and −1.5 give
the requested terminal covariance since $(1+K)^2=0.25$. Their costs are
0.25 and 2.25, respectively. The second gain corresponds to $M=-3$, for
which the coefficient $1+M$ of the squared input is negative.

In general, let $P_{uu}$ denote the input block of the backward Riccati
solution just after a sample. The solver requires this block to be positive
definite at every sample. It uses a Cholesky factorization to compute the
gain. The vector `r.pivots` gives the smallest eigenvalue of each block in
chronological order. Singular blocks are outside the scope of this solver.

The search rejects a trial multiplier if a block fails this test or an
integration stops early. If a nonzero initial multiplier fails, the solver
issues `mvst:steer:restart` and tries zero. If no admissible starting point
is found or the final gap fails the tolerance test, the call raises an error.
Failure of this numerical search does not establish that the target is
unreachable.

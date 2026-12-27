# 9. Dissipative synthesis

[Manual index](index.md) | Prev: [Games](08-games.md) | Next: [Positive systems](10-positive-systems.md)

This chapter presents dissipative state-feedback synthesis with
`mvst_dissyn_sos` (method `S.dissyn`) and a separate dynamic
output-feedback calculation with `mvst_dof_sos` for a scalar plant.

## Mathematical setting

Consider the system
$$
\begin{aligned}
\mathrm{d}x&=(Ax+B_u u+B_w w)\mathrm{d}t
 +\sum_{l=1}^q (A_l x+B_l u+B_{w,l}w)\mathrm{d}W_l,\\
z&=Cx+D_u u+D_w w.
\end{aligned}
$$
We seek a flow gain $K$ and, for systems with jumps, a jump gain $K_J$
such that the closed loop is dissipative for the prescribed supply.
The flow control is $u=Kx$. At a jump the controller uses the state
immediately before the jump. Both gains may depend on the elapsed time.

Let $S$ be the positive definite storage matrix and let the supply
on the flow be given by
$$
\begin{bmatrix}z\\w\end{bmatrix}^*
\begin{bmatrix}\Pi_1&\Pi_2\\\Pi_2^*&\Pi_3\end{bmatrix}
\begin{bmatrix}z\\w\end{bmatrix},
\qquad -\Pi_1=N^*N.
$$
Here $N$ has full row rank $\nu$. For the squared gain test,
$\Pi_1=-I_{p_z}$, $\Pi_2=0$ and $\Pi_3=\gamma^2 I_m$,
where $p_z$ and $m$ are the dimensions of $z$ and $w$.
For passivity with output index $\rho\ge0$ and zero input index,
$p_z=m$, $\Pi_1=-\rho I_m$, $\Pi_2=I_m$ and $\Pi_3=0$.

The product of the storage matrix and the gain in the dissipation
inequality is bilinear. Define
$$
W=S^{-1},\qquad Y=KW,\qquad Y_J=K_J W^-.
$$
A congruence and a Schur complement give the following flow inequality
for the default setting `alpha = 0`,
$$
\begin{bmatrix}
 \Phi_{11}&\Phi_{12}&\operatorname{row}_l[V_l^*]&(NG_0)^*\\
 *&\Phi_{22}&\operatorname{row}_l[B_{w,l}^*]&(ND_w)^*\\
 *&*&-I_q\otimes W&0\\
 *&*&*&-I_\nu
\end{bmatrix}\preceq0,
$$
where
$$
\begin{aligned}
 V_l&=A_l W+B_l Y,\qquad G_0=CW+D_uY,\\
 \Phi_{11}&=-\dot W+AW+B_uY+(AW+B_uY)^*,\\
 \Phi_{12}&=B_w-G_0^*\Pi_2,\\
 \Phi_{22}&=-\Pi_3-D_w^*\Pi_2-\Pi_2^*D_w.
\end{aligned}
$$
The block rows with zero dimension are omitted. At a jump the
inequality involves $W^-$ and $W^+$, the values before and after the
jump. Recover the gains from
$$
K=YW^{-1},\qquad K_J=Y_J(W^-)^{-1}.
$$

**The dwell-time scenarios.** The certificate `W(tau)` is allowed to depend on a
timer `tau` (the clock since the last jump), which is what makes causal
dwell-time synthesis possible. Four regimes are assembled:

- **arbitrary**: arbitrary jump times or no jumps, constant `W`;
- **periodic**: inter-jump time `= Tbar`, flow LMI on `[0, Tbar]` plus a jump LMI;
- **minimum**: inter-jump time `>= Tbar`, flow LMI on `[0, Tbar]` plus a
  frozen-tail LMI (`Wdot = 0`) plus a jump LMI;
- **range**: inter-jump time in `[Tmin, Tmax]`, flow LMI on `[0, Tmax]` plus a
  jump LMI parametrized over the range.

**Assumptions.** The change of variables requires $W(\tau)\succ0$
and a nonpositive output weight $\Pi_1\preceq0$.
Stabilizability of the drift pair $(A,B_u)$ alone does not ensure
feasibility in the presence of diffusion or resets.

## `S.dissyn`: dissipative state feedback

The call `S.dissyn(supply, dwell, mode)` searches for a flow gain
and, where applicable, a jump gain for the prescribed supply and
dwell-time condition. It uses SOSTOOLS and a compatible solver with
$W=S^{-1}$ and $Y=KW$. Use `'gamma'` for bisection and `'feas'`
for a numerical test at a fixed supply.

By default the routine estimates the `L2` gain under the arbitrary
dwell-time condition. In this example the infimum is zero and
no finite gain attains it. The value below is a numerical estimate.

```matlab
S = mvst.System.ct([0 1;-2 -1], [0;1], 'Bw', eye(2), 'C', [1 0;0 0]);
rs = S.dissyn();
fprintf('dissyn gammastar=%.6f  feas=%d\n', rs.gammastar, rs.feas);
```
```
dissyn gammastar=0.046472  feas=1
```

For a single mode with `A0` and `B0`, the call
`S = mvst.System.fromstruct(sys)` preserves the control feedthrough
`Du`, the jump disturbance matrix `Jw` and the jump feedthrough
matrices `DJu` and `DJw` for use by `S.dissyn`. The synthesis
routine rejects multiple modes and conflicting input data.

The fields `Bwc` and `Dwc` specify the same disturbance diffusion.
If both are nonempty, they must agree. The routine pairs `Ac`, `Bc`
and `Bwc` by Brownian channel and fills missing channels with zeros.

Check `res.feas` before using the result. For a successful L2-gain
test, `res.gamma` and `res.gammastar` give the accepted trial level.
The flow gain is `res.K(tau)`. For a range dwell-time, evaluate
`res.KJ(theta)` at the actual inter-jump time. In the other cases
`res.KJ` is a matrix, or empty when no jump condition is used.
The functions `res.W` and `res.S` give the inverse storage matrix
and the storage matrix. For a minimum dwell-time their arguments
and that of `res.K` are capped at `dwell.Tbar`.

When a trial fails in fixed-level mode, or no upper trial passes in
search mode, `res.feas` is false. Both level fields are `NaN` and
`res.K`, `res.KJ`, `res.W` and `res.S` are empty. The fields
`res.info.gate.gam` and `res.info.gate.reason` give the last trial
level and the reason for rejection. A rejected trial alone does not
prove infeasibility.

### The validation gate

Before extracting a solution, the routine checks the solver status
and the returned vector of decision variables. It then checks that
the computed slack exceeds `feastol`. Bisection starts only after
an upper trial passes. Each successful trial replaces the previous
upper level together with its gains and storage variables.

The following numerical checks are enabled by default.

1. The smallest eigenvalue of the inverse storage matrix must be at
   least half of `epsW`. In the timer programs the upper bound on this
   matrix is divided by `Rcap`, which must be positive and finite.
   Rescaling the associated sum-of-squares multiplier preserves the
   feasible set.
2. The routine evaluates the flow, frozen and jump inequalities where
   applicable. It compares the largest eigenvalue of each block with
   `restol` times the larger of one and its Frobenius norm. This tolerance
   does not bound the error in the gain. At each jump tested, the routine also checks
   strict dissipation in the original state coordinates with the
   recovered gain. Timer tests use `ngrid` samples, at least two
   and eleven by default. These checks do not prove the inequalities between
   successive samples.
3. In the absence of scheduled jumps, the arbitrary regime also checks
   that the spectral abscissa of the lifted closed-loop matrix does
   not exceed `stabtol` times the larger of one and its Frobenius norm.
4. For continuous-time L2 synthesis without scheduled jumps or
   multiplicative noise, the independent estimate from `mvst_l2gain_ct`
   must not exceed the trial level times `1 + gaptol`. The default
   relative tolerance for this comparison is 5 percent.

The returned level is a numerical estimate. Inspect `res.info.gate`
for the results of the checks and `res.info.solverinfo` for the solver
status. Setting `validate` to false disables the four checks above.
The solver status, decision variables and slack are still checked.

Use `'gamma'` only with `'l2gain'`. The fixed-supply test
`'feas'` also accepts `'passivity'` and `'qsr'`. For passivity,
the same indices apply to both active ports. Specify a nonnegative
output index `rho`. For `'qsr'` the output weights `Q` and, when
applicable, `Qk` must be negative semidefinite.

## Worked case study: synthesize, inspect the gate, close the loop, re-analyze

We now compute a state-feedback gain for an oscillator, inspect the
numerical checks and compare the estimated level with an independent
calculation for the resulting closed loop.

```matlab
A = [0 1; -2 -1]; Bu = [0;1]; Bw = eye(2); C = [1 0; 0 0]; Dw = [0 0; 0 1];
S  = mvst.System.ct(A, Bu, 'Bw', Bw, 'C', C, 'Dw', Dw);
rs = S.dissyn();
assert(rs.feas,rs.info.gate.reason);
g  = rs.info.gate;
fprintf('estimated gammastar = %.6f   feas=%d   slack=%.2e\n', ...
        rs.gammastar, rs.feas, rs.slack);
fprintf('gate.ok=%d (%s)\n', g.ok, g.reason);
fprintf('  (1) min eig W  = %.4f   cond(W) = %.1f\n', g.mineigW, g.condW);
fprintf('  (3) closed-loop spectral abscissa = %.4f\n', g.abscissa);
fprintf('  (4) achieved gain = %.6f  (<= trial %.6f)\n', g.achieved, rs.gammastar);
K   = rs.K(0);
Acl = A + Bu*K;
fprintf('gain K = %s\n', mat2str(K,5));
fprintf('eig(Acl) = %s\n', mat2str(sort(eig(Acl)),5));
reanalysis = mvst_l2gain_ct(Acl, Bw, C, Dw);
openloop   = mvst_l2gain_ct(A,   Bw, C, Dw);
fprintf('open-loop L2 gain    = %.6f\n', openloop);
fprintf('independent re-check = %.6f\n', reanalysis);
```
```
estimated gammastar = 1.000100   feas=1   slack=3.87e-05
gate.ok=1 (pass)
  (1) min eig W  = 4.8554   cond(W) = 835.2
  (3) closed-loop spectral abscissa = -10.9409
  (4) achieved gain = 1.000062  (<= trial 1.000100)
gain K = [-796.51 -9.9409]
eig(Acl) = [-5.4705-27.723i;-5.4705+27.723i]
open-loop L2 gain    = 1.565858
independent re-check = 1.000062
```

The open-loop gain is 1.565858. The routine accepts 1.000100 and the
independent closed-loop calculation gives 1.000062. The smallest
eigenvalue of the inverse storage matrix is approximately 4.86 and
its condition number is approximately 835. The spectral abscissa of
the second-moment dynamics is approximately $-10.94$. The first
component of the gain is approximately $-797$. The small difference
between the achieved gain and the feedthrough norm of one therefore
comes with a large feedback gain.

## `mvst_dof_sos`: dynamic output feedback

The call `mvst_dof_sos(sys, dwell, opts)` searches for a dynamic
output-feedback controller for a scalar plant with one multiplicative
noise channel and a reset. Its drift is $a_0+a_1\tau$ and `sys.mu`
fixes the parameter of the matrix inequality. The sum-of-squares
program imposes a sufficient stability condition on the timer
interval without inverting the polynomial matrices. It takes no
supply argument. The example uses a periodic reset.

```matlab
sys.a0 = 1.0; sys.a1 = 0.4; sys.sig = 0.5; sys.mu = 0.5;
sys.B0 = 1; sys.Cy = 1; sys.J0 = 0.5; sys.BJ = 1; sys.CJ = 1;
opts.alpha = 1e-3; opts.eps = 1e-3;
out = mvst_dof_sos(sys, struct('type','periodic','T',1.0,'deg',2), opts);
fprintf('periodic DOF solved=%d  max lam(M)=%+.3e  min lam(Om)=%+.3e\n', ...
        out.feas, out.maxM, out.minOm);
```
```
periodic DOF solved=1  max lam(M)=-3.416e-01  min lam(Om)=+5.925e-01
```

The program imposes the inequalities over the entire interval.
The values `out.maxM` and `out.minOm` give the largest eigenvalue of
the flow matrix and the smallest eigenvalue of the coupling matrix
over a grid of 150 points, respectively. Check `out.feas` before
using the controller. It accounts for the solver status, the
availability of a numerical solution and the signs of these two
quantities on the grid. This grid omits the reset and the frozen flow.
The functions `out.Xf`, `out.Yf` and `out.Mf` evaluate the polynomials
on the active timer interval.

For periodic sampling and minimum dwell-time, use `dwell.T` and
the jump coefficients `AcJ`, `BcJ`, `CcJ` and `DcJ` of `out.K`.
In the latter case the drift and controller freeze at `dwell.T`.
For range dwell-time, specify `dwell.Tmin` and `dwell.Tmax`.
Evaluate `out.K.AcJfun(tau)` and `out.K.CcJfun(tau)` at the
elapsed time of the reset. The fields `AcJ` and `CcJ` are then
empty. The coefficients `BcJ` and `DcJ` remain constant.

Both routines require SOSTOOLS and an SDP backend.

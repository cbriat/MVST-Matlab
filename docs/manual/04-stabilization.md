# 4. Stabilization

[Manual index](index.md) | Prev: [Stability](03-stability.md) | Next: [Optimal control](05-optimal-control.md)

This chapter covers state-feedback stabilization: the exact Riccati routes of
`mvst_stabilize` (method `S.stabilize`) and the sum-of-squares synthesis of
`mvst_stabz_sos`. It corresponds to the companion monograph chapter
**Stabilization**.

The example in Section 4.3 illustrates how multiplicative noise in the
input channel can prevent mean-square stabilization.

## Mathematical setting

### State-feedback structure

The controlled diffusion of [Systems](02-systems.md),

$$\mathrm{d}x=(A x+B u)\,\mathrm{d}t+\sum_{l=1}^{q}(A_l x+B_l u)\,\mathrm{d}W_l,$$

is closed with a **linear state feedback** $u=K x$. Substituting collapses drift
and channels into closed-loop coefficients

$$A_{\mathrm{cl}}=A+BK,\qquad A_{l,\mathrm{cl}}=A_l+B_l K,$$

so the closed-loop second moment $X=\mathbb{E}[x x^{*}]$ obeys the covariance ODE

$$\dot X=\operatorname{He}\big(A_{\mathrm{cl}}X\big)+\sum_{l=1}^{q}A_{l,\mathrm{cl}} X A_{l,\mathrm{cl}}^{*}=\mathcal{F}_{\mathrm{cl}}(X),$$

with $\operatorname{He}(M)=M+M^{*}$. **Mean-square stabilization** is the design
of $K$ making $\mathcal{F}_{\mathrm{cl}}$ mean-square exponentially stable, that
is (from [Stability](03-stability.md)) making the lifted generator
$\widetilde M_{\mathcal{F}_{\mathrm{cl}}}$ have negative spectral abscissa. Note
that the input channels $B_l$ make the noise itself feedback-dependent: a gain
that shrinks the drift can amplify the multiplicative noise, so a plant need not
be mean-square stabilizable even when its deterministic part is.

### The Riccati route

For real data, assume that

$$
\begin{bmatrix}Q&S_{\times}\\S_{\times}^{\top}&R\end{bmatrix}\succeq0,
\quad R\succ0.
$$

The stochastic algebraic Riccati equation (I-GRE) is given by

$$
\operatorname{He}(A^{\top}P)+\sum_{l=1}^{q}A_l^{\top}P A_l+Q-S^{\top}\Theta^{-1}S=0,
$$

where

$$
\begin{aligned}
\Theta&=R+\sum_{l=1}^{q}B_l^{\top}P B_l,\\
S&=B^{\top}P+S_{\times}^{\top}+\sum_{l=1}^{q}B_l^{\top}P A_l.
\end{aligned}
$$

If the equation admits a stabilizing solution $P\succeq0$, then the gain

$$
K=-\Theta^{-1}S
$$

minimizes the infinite-horizon cost among stabilizing state-feedback
gains. The solution may be singular. For $A=-1$,
$B=R=1$ and zero state and cross weights, in the absence of noise,
the stabilizing solution is $P=0$.

The routine `mvst_care_ct` integrates the differential Riccati
equation backward in time. It applies Newton iterations when the
current gain is stabilizing and increases the horizon if necessary.
The routine checks the Riccati equation and the spectral abscissa of
the closed-loop second-moment generator. It also checks the positive
definiteness of $\Theta$ at each evaluation. Failure of this last
test alone gives no conclusion on mean-square stabilizability.

The choice of terminal weight matters. Replacing $A=-1$ by $A=1$ in
the above example yields

$$
2P-P^2=0.
$$

With zero terminal weight the differential solution is identically
zero for every horizon. Only $P=2$ yields a stabilizing gain, namely
$K=-2$. When the iteration reaches an unstable stationary solution,
the routine retries with terminal weight $I_n$ if the horizon limit
has not been reached.

For a Markov jump system with generator $\Pi=(\pi_{ij})$ whose rows
sum to zero, the coupling terms in the forward second-moment equation
and the backward Riccati equation are, respectively,

$$
\sum_j\pi_{ji}X_j
\quad\text{and}\quad
\sum_j\pi_{ij}P_j.
$$

For Poisson state resets the additional term in the Riccati equation is

$$
\sum_r\lambda_r(J_r^{\top}P J_r-P).
$$

For periodic sampled-data systems the routine solves the periodic
I-GRE over one sampling interval.

### Convexified dwell-time synthesis

The Riccati route gives a single constant gain. Under a dwell-time constraint the
gain is allowed to depend on the timer $\tau=t-t_k$, and the synthesis is made
convex by a linearizing change of variables. The closed-loop timer-dependent
DLMI in a Lyapunov matrix $P(\tau)$ is bilinear in $(P,K)$, so one works with the
**dual** variables

$$Y(\tau)=P(\tau)^{-1}\succ0,\qquad U(\tau)=K(\tau) Y(\tau),$$

which turns the closed-loop condition into an LMI/SOS in $(Y,U)$: schematically,
for the flow part,

$$-\dot Y(\tau)+\operatorname{He}\big(A Y(\tau)+B U(\tau)\big)+\Xi\big(Y,U\big)\preceq0,$$

where $\Xi$ collects the diffusion channels via a Schur complement, together with
a jump condition linking $Y(0)$ and $Y(\bar T)$ through the reset. The gain is
recovered as $K(\tau)=U(\tau)Y(\tau)^{-1}$. Seeking polynomial $Y(\tau)$,
$U(\tau)$ and enforcing the inequalities as matrix sum-of-squares in $\tau$ (as
in [Stability](03-stability.md)) makes the search finite. This is what
`mvst_stabz_sos` solves, returning the timer-dependent gain as a function handle.

For deeper theory (existence, the maximal solution, dwell-time necessity) see the
companion monograph.

## Exact synthesis: `S.stabilize`

The method `S.stabilize` computes a state-feedback gain and tests
the stability of the closed-loop system. Check `res.check.stable`.
The method uses the following routines.

- `ct`: a single stochastic algebraic Riccati (`mvst_care_ct`);
- `mjls`: the coupled continuous-time MJLS Riccati (`mvst_solve_infinite`);
- `switched`: per-mode infinite-horizon gains (valid for a large-enough
  dwell-time);
- `sampled`: the periodic sampled-data impulsive Riccati
  (`mvst_igre_periodic_sd`);
- `poisson`: the Riccati equation with Poisson state resets (`mvst_care_ct`).

### Continuous-time with multiplicative noise

```matlab
S = mvst.System.ct([0 1;-1 0.2], [0;1], 'Q', eye(2), 'R', 1, ...
                   'Ac', 0.3*[0 0;1 0], 'Bc', [0;0.2]);
r = S.stabilize();
disp(r.K); fprintf('closed-loop stable=%d\n', r.check.stable);
```
```
   -0.5040   -1.5421
closed-loop stable=1
```

`res.K` is the gain (a matrix for single-mode classes, a cell of gains for the
multi-mode classes), `res.P` the Riccati solution $P$, `res.closedloop` the
autonomous closed-loop struct fed to the check, and `res.check` the stability
result. For sampled-data systems, the reset and the control update are

$$
x(t_k^+) = Jx(t_k^-),\qquad u(t_k^+) = Kx(t_k^-).
$$

Let $P$ denote the value matrix immediately after a sample, partitioned
according to the state and the held input. When $P_{uu}$ is positive
definite, the gain and the state block immediately before a sample are

$$
K=-P_{uu}^{-1}P_{ux}J,\qquad
P_{xx}^- = J^*(P_{xx}-P_{xu}P_{uu}^{-1}P_{ux})J.
$$

The direct call to `mvst_igre_periodic_sd` accepts `opts.J` and `opts.S`
for the state reset and the cross weight. Their defaults are the identity
and zero, respectively. With `S.stabilize()` the two matrices come from
the model. Check `res.info.converged` for convergence of the iteration.
The field `res.check.stable` reports the separate stability test on the
augmented system. Its margin is the logarithm of the spectral radius.

### Markov-jump system

```matlab
Pi = [-1 1; 2 -2];
S  = mvst.System.mjls({[0 1;-1 0.2],[0 1;-2 -0.1]}, {[0;1],[0;1.2]}, Pi, ...
                      'Q', eye(2), 'R', 1);
r = S.stabilize();
fprintf('closed-loop stable=%d\n', r.check.stable);
```
```
closed-loop stable=1
```

## Case study: the mean-square stabilizability limit

Consider the system

$$
\begin{aligned}
\mathrm{d}x_1&=x_2\mathrm{d}t,\\
\mathrm{d}x_2&=(x_1+0.5x_2+u)\mathrm{d}t+\sigma(x_1+u)\mathrm{d}W_1.
\end{aligned}
$$

The deterministic pair is controllable. We first compute the
stabilizing gains for four values of the noise intensity.

```matlab
Abase = [0 1; 1 0.5];  B = [0;1];
fprintf('open-loop deterministic eig: %s\n', mat2str(round(eig(Abase),4)'));
for sigma = [0.0 0.3 0.6 0.9]
    S = mvst.System.ct(Abase, B, 'Q', eye(2), 'R', 1, ...
                       'Ac', sigma*[0 0;1 0], 'Bc', sigma*[0;1]);
    r = S.stabilize();
    fprintf('  sigma=%.2f  K=[% .3f % .3f]  cl-margin=%+.4f  stable=%d\n', ...
            sigma, r.K(1), r.K(2), r.check.margin, r.check.stable);
end
```
```
open-loop deterministic eig: [-0.7808 1.2808]
  sigma=0.00  K=[-2.414 -2.965]  cl-margin=-1.8162  stable=1
  sigma=0.30  K=[-2.228 -2.729]  cl-margin=-1.5483  stable=1
  sigma=0.60  K=[-1.716 -2.066]  cl-margin=-0.7905  stable=1
  sigma=0.90  K=[-1.126 -1.225]  cl-margin=-0.0985  stable=1
```

The spectral abscissa of the second-moment generator is negative
in all four cases.

In fact, the system is exponentially mean-square stabilizable if and
only if $|\sigma|<1$. To prove necessity, let $v=x_1+u$. For nonzero
$\sigma$, Itô's formula yields

$$
\frac{\mathrm{d}}{\mathrm{d}t}\mathbb{E}[x_2^2]
=(1-\sigma^{-2})\mathbb{E}[x_2^2]
+\sigma^2\mathbb{E}[(v+\sigma^{-2}x_2)^2].
$$

For $|\sigma|\geq1$ the second moment of $x_2$ is nondecreasing for
every feedback. Hence, it cannot converge to zero for a nonzero
initial value of $x_2$.

Conversely, assume that $|\sigma|<1$ and choose

$$
a=\frac{1-\sigma^2}{4},\quad u=-(1+a)x_1-x_2.
$$

For the positive definite quadratic function

$$
V(x)=(x_2+a x_1)^2+a(1/2+3a)x_1^2,
$$

we obtain

$$
\frac{\mathrm{d}}{\mathrm{d}t}\mathbb{E}[V(x)]
=-(2-\sigma^2)a^2\mathbb{E}[x_1^2]-2a\mathbb{E}[x_2^2].
$$

This proves exponential mean-square stability of the closed-loop system.

## SOS synthesis: `mvst_stabz_sos`

For impulsive systems, the SOS program accounts for the specified
scheduled and spontaneous jumps. `mvst_stabz_sos` searches (SOSTOOLS + SeDuMi) for a stabilizing gain by the
bounded-real change of variables of the mathematical setting, covering every
dwell-time type of the chapter (`'arbitrary'`, `'discrete'`, `'periodic'`,
`'minimum'`, `'range'`). It returns `res.feas`, `res.slack`, `res.Kfun` (a
function handle `@(tau) -> K(tau)`, the recovered $U(\tau)Y(\tau)^{-1}$), and
`res.Kf` (the spontaneous-jump gain).

The example below stabilizes an unstable continuous-time drift with a
state-multiplicative Brownian channel under the arbitrary-dwell-time (constant
certificate) program, and certifies the design with the exact lifted-operator
abscissa:

```matlab
sysz = struct('A0',[0 1; 2 0.1], 'B0',[0;1], 'Ac', 0.3*eye(2));
rz = mvst_stabz_sos(sysz, struct('type','arbitrary'));
K  = rz.Kfun(0);
absOpen   = max(real(eig(mvst_liftsym([0 1;2 0.1], {0.3*eye(2)}))));
absClosed = max(real(eig(mvst_liftsym([0 1;2 0.1]+[0;1]*K, {0.3*eye(2)}))));
fprintf('feas=%d  K=[% .4f % .4f]\n', rz.feas, K(1), K(2));
fprintf('open-loop abscissa=%.4f  closed-loop abscissa=%.4f\n', absOpen, absClosed);
```
```
feas=1  K=[-3.5002 -1.4417]
open-loop abscissa=3.0202  closed-loop abscissa=-1.2517
```

The open-loop lifted abscissa is positive (mean-square unstable) and the
closed-loop one is negative (mean-square stable), so the synthesized gain is
certified. `mvst_liftsym` builds the reduced second-moment operator used for the
check.

This routine requires SOSTOOLS and an SDP backend; `S.stabilize` and the case
study above need only base MATLAB.

## Aperiodic sampled-data refresh gains

### `mvst_stabz_sd_range`: range sampling

`res = mvst_stabz_sd_range(plant, opts)` designs the refresh gain of a
held-input sampled-data plant whose sampling period is only known to lie in a
window `[Tmin, Tmax]`, as a matrix sum-of-squares program in the timer.
`opts.mode` is `'scheduled'` (a period-dependent gain `K_J(theta)`), `'constant'`
(a schedule-free gain), or `'slack'` (a constant gain with a period-dependent
certificate, less conservative than `'constant'`); `opts.deg` is the certificate
degree. The plant carries `A`, `Bu`, and optionally the Brownian channels `Ac`,
`Bc`. It requires SOSTOOLS and an SDP backend.

```matlab
plant = struct('A',[0 1;2 0.1],'Bu',[0;1],'Ac',0.2*eye(2),'Bc',0.1*[0;1]);
r = mvst_stabz_sd_range(plant,struct('Tmin',0.2,'Tmax',0.3,'mode','scheduled','deg',4));
fprintf('feas=%d slack=%.4g\n',r.feas,r.slack);
```
```
feas=1 slack=0.005661
```

`res.feas` and `res.slack` are the feasibility flag and certificate slack,
`res.KJfun` the gain as a function of the period, and `res.KJ` a representative
value of it (see `help mvst_stabz_sd_range` for the exact convention).

# 2. Systems

[Manual index](index.md) | Prev: [Getting started](01-getting-started.md) | Next: [Stability](03-stability.md)

This chapter explains how to build a model with `mvst.System`, set
solver options, and reuse existing MATLAB structures. We first derive
the second-moment dynamics. The final example compares the solution of
the covariance equation with a Monte Carlo simulation.

## Mathematical setting

### The state is a Hermitian matrix

We consider systems whose state is a Hermitian matrix

$$X(t)\in\mathbb{H}^{n},\qquad \mathbb{H}^{n}=\{X\in\mathbb{C}^{n\times n}:X=X^{*}\}.$$

When $X$ represents a second moment or covariance, it belongs to the
closed convex cone of positive semidefinite matrices

$$\mathbb{H}^{n}_{\succeq 0}=\{X\in\mathbb{H}^{n}:v^{*}Xv\ge 0 \text{ for all } v\in\mathbb{C}^{n}\}.$$

The natural pairing is the trace (Frobenius, Hilbert-Schmidt) inner product

$$\langle P,X\rangle=\operatorname{tr}(P^{*}X),$$

and we write the Hermitian-part operator as

$$\operatorname{He}(M)=M+M^{*}.$$

This convention gives twice the Hermitian part of $M$.

### Data scope: real-symmetric engines

In the general formulas, the star denotes the conjugate transpose.
For numerical calculations, use real system matrices and real symmetric
second moments. On these data the adjoint reduces to the ordinary transpose.
For example, `mvst_svecbasis` and `mvst_liftsym` use the
$n(n+1)/2$-dimensional space of real symmetric matrices.

### The flow operator and the jump operator

The flow generator $\mathcal{F}$ describes the continuous evolution.
The jump map $\mathcal{J}$ acts at isolated instants. For the autonomous
systems considered here these two linear operators have the form

$$\mathcal{F}(t,X)=\operatorname{He}\big(A_0(t) X\big)+\sum_{l=1}^{q}A_l(t) X A_l(t)^{*},$$

$$\mathcal{J}(k,X)=\sum_{r=0}^{p}J_r(k) X J_r(k)^{*}.$$

Here $A_0$ is the drift, the $A_l$ are the $q$ diffusion (multiplicative-noise)
channels, and the $J_r$ are the $p+1$ jump (reset) channels. Writing
$\operatorname{He}(A_0X)=A_0X+XA_0^{*}$ makes the flow explicit:

$$\mathcal{F}(t,X)=A_0X+XA_0^{*}+\sum_{l=1}^{q}A_lXA_l^{*}.$$

The flow and the jump map preserve positive semidefiniteness. The flow
generator itself need not be positive. For example, with $A_0=-I_n$
and no diffusion it sends $X$ to $-2X$.

The adjoints with respect to the trace pairing are

$$\mathcal{F}^{*}(t,P)=\operatorname{He}\big(A_0(t)^{*}P\big)+\sum_{l=1}^{q}A_l(t)^{*} P A_l(t),\qquad \mathcal{J}^{*}(k,P)=\sum_{r=0}^{p}J_r(k)^{*} P J_r(k).$$

### The impulsive system

The most general model flows according to $\mathcal{F}$ between an increasing
sequence of jump times $t_1<t_2<\cdots$ (with $t_k\to\infty$) and is reset by
$\mathcal{J}$ at each $t_k$:

$$\dot X(t)=\mathcal{F}(t,X(t)),\quad t\neq t_k,\qquad X(t_k^{+})=\mathcal{J}(k,X(t_k^{-})),$$

with $X(t_k^{-})$ and $X(t_k^{+})$ the left and right limits. Setting
$\mathcal{J}=\mathrm{id}$ gives a purely continuous-time system; setting
$\mathcal{F}=0$ and $t_k=k$ gives a purely discrete-time system

$$X(k+1)=\mathcal{J}(k,X(k)).$$

### Why the state is a matrix: the second-moment link

Consider the linear Itô stochastic differential equation

$$\mathrm{d}x=A(t) x\,\mathrm{d}t+\sum_{l=1}^{q}A_l(t) x\,\mathrm{d}W_l,$$

where the $W_l$ are independent standard Wiener processes. Assume that
the initial state is square-integrable, independent of the driving
processes, and has zero mean. The mean remains zero, so the second
moment is also the covariance

$$X(t)=\mathbb{E}\big[x(t) x(t)^{*}\big]\in\mathbb{H}^{n}_{\succeq 0}.$$

Applying the Ito product rule to $x x^{*}$ and taking expectations (the
martingale terms vanish, the quadratic covariation contributes
$\sum_l A_l x x^{*} A_l^{*}\,\mathrm{d}t$) gives the deterministic **covariance
ODE**

$$\dot X=A X+X A^{*}+\sum_{l=1}^{q}A_l X A_l^{*}=\mathcal{F}(X).$$

So the flow operator with drift $A_0=A$ and channels $A_l$ is precisely the
generator of the covariance. Mean-square questions about $x$ (does
$\mathbb{E}\|x\|^{2}=\operatorname{tr}X$ decay?) become linear-operator
questions about $X$, which is what the next chapters solve. Jumps arise the same
way from a reset $x(t_k^{+})=J x(t_k^{-})$, whose second moment is
$X^{+}=J X J^{*}$.

### The class taxonomy

The table gives the second-moment dynamics for several models.
The coefficients include the effect of any fixed state feedback.
The sum over $l$ runs from 1 to $q$.

| Tag | Vector model | Second-moment dynamics |
|---|---|---|
| `ct` | diffusion $\mathrm{d}x=Ax\,\mathrm{d}t+\sum_l A_l x\,\mathrm{d}W_l$ | $\dot X=\operatorname{He}(AX)+\sum_l A_l X A_l^{*}$ |
| `dt` | recursion $x(k{+}1)=\sum_i \nu_i A_i x(k)$ | $X(k{+}1)=\sum_i A_i X A_i^{*}$ |
| `mjls` | Markov modes $\sigma(t)$, generator $\Pi=(\pi_{ij})$ | $\dot X_i=\operatorname{He}(A_iX_i)+\sum_l A_{i,l}X_iA_{i,l}^{*}+\sum_j \pi_{ji}X_j$ |
| `poisson` | diffusion + Poisson resets $J_r$, rates $\lambda_r$ | $\dot X=\operatorname{He}(AX)+\sum_l A_l X A_l^{*}+\sum_r \lambda_r\big(J_r X J_r^{*}-X\big)$ |
| `levy` | Levy-driven $\mathrm{d}x=Ax\,\mathrm{d}t+\sum_l A_l x\,\mathrm{d}L_l$ | $\dot X=\operatorname{He}(AX)+\sum_l c_l A_l X A_l^{*}$ |
| `switched` | mode signal $\sigma(t)$, dwell-time schedule | $\dot X=\operatorname{He}(A_\sigma X)+\sum_l A_{\sigma,l}X A_{\sigma,l}^{*}$ |
| `impulsive` | flow $A$, scheduled reset $J$ at $t_k$ | $\dot X=\operatorname{He}(AX)+\sum_l A_l X A_l^{*}$, $X^{+}=J X J^{*}$ |
| `sampled` | plant + zero-order-hold on $u$, period $\bar T$ | augmented flow with hold, jump refreshes $u$ every $\bar T$ |

For a Markov jump system, the blocks
$X_i=\mathbb{E}[x x^{*}\mathbf{1}_{\sigma=i}]$ are coupled through
the generator $\Pi$ in continuous time or the transition matrix in
discrete time. Their sum is the unconditional second moment. It equals
the covariance when the unconditional mean is zero.

In the `dt` recursion the real coefficients $\nu_i$ at each step are
independent of the current state and of one another, with zero mean
and unit variance. The cross terms thus vanish in expectation.

In the `levy` row the $L_l$ are independent centered Lévy processes
with finite variance. For an uncentered driver, first include its
mean drift in $A$. With Gaussian coefficient $\sigma_l$ and Lévy
measure $\nu_l$, the variance rate is
$c_l=\sigma_l^2+\int z^2\nu_l(\mathrm{d}z)$. The channel
$\sqrt{c_l}A_l$ gives the corresponding second-moment term.
For a Poisson reset, the increment is $(J_r-I_n)x$ and the new state
is $J_r x$, which accounts for the subtraction in the table.

## The `mvst.System` factories

The six model factories of `mvst.System` are `ct`, `mjls`, `sampled`,
`poisson`, `switched`, and `impulsive`. For discrete-time and Lévy
models, see the input structure required by the chosen routine.

Use name-value arguments to specify costs, initial moments, and noise
channels. The arrays `Ac` and `Bc` contain the state and input
diffusion matrices, respectively. See the help for each factory for
the available arguments.

### Continuous-time diffusion: `ct`

The controlled diffusion
$\mathrm{d}x=(A x+B u)\,\mathrm{d}t+\sum_l (A_l x+B_l u)\,\mathrm{d}W_l$, whose
covariance obeys $\dot X=\operatorname{He}(AX)+\sum_l A_l X A_l^{*}$ once the
feedback is folded in.

```matlab
A = [-1 0.5; 0 -2];
S = mvst.System.ct(A, [1;1], 'Q', eye(2), 'R', 1);
S.n, S.m, S.tag
```
```
ans =
     2
ans =
     1
ans =
    'ct'
```

`S.n`, `S.m`, `S.M` are dependent properties: state dimension, input dimension,
and number of modes. `S.tag` is the resolved class.

### Markov-jump linear system: `mjls`

Modes switch under a continuous-time Markov generator `Pi` (Metzler,
with zero row sums). The mode-dependent second moments satisfy
$\dot X_i=\operatorname{He}(A_iX_i)+\sum_l A_{i,l}X_iA_{i,l}^{*}+\sum_j\pi_{ji}X_j$.
Pass the per-mode drift and input matrices as cells.

```matlab
Pi = [-1 1; 2 -2];
S = mvst.System.mjls({[-1 0;0 -2],[-3 1;0 -1]}, {[1;0],[0;1]}, Pi, 'Q', eye(2));
S.M, S.tag
```
```
ans =
     2
ans =
    'mjls'
```

The name/value cost and noise blocks are shared across modes. For
per-mode cost data, build the modes with `mvst_mode` and wrap the assembled
`mvst_system` with `mvst.System.fromstruct`.

### Sampled-data (zero-order hold): `sampled`

The sampling period is `T` and `J` is the state reset matrix. In the
augmented state $(x,u)$, the control is held constant between samples
and refreshed at the sampling instants.

```matlab
S = mvst.System.sampled([-1 1; 0 -1], [0;1], eye(2), 0.2);
S.tag
```
```
ans =
    'sampled'
```

### Poissonian-jump diffusion: `poisson`

A diffusion with spontaneous (Poisson) jump maps `J` (n x n x pf) at rates
`lambda` (1 x pf), whose covariance carries the generator term
$\sum_r\lambda_r(J_r X J_r^{*}-X)$.

```matlab
S = mvst.System.poisson([-1 0;0 -1], [1;0], 0.5*eye(2), 2);
S.tag
```
```
ans =
    'poisson'
```

### Dwell-time switched system: `switched`

Modes with no stochastic coupling (zero generator), governed by a dwell-time
schedule, with flow generator $\operatorname{He}(A_\sigma X)+\sum_l A_{\sigma,l}X A_{\sigma,l}^{*}$
in the active mode. `'Td'` carries the dwell-time for the dwell-time backends.

```matlab
S = mvst.System.switched({[-1 0;0 -2],[-2 1;0 -1]}, {[1;0],[0;1]}, 'Td', 0.5);
S.M, S.tag
```
```
ans =
     2
ans =
    'switched'
```

### Impulsive system with a scheduled reset: `impulsive`

A continuous-time flow with a scheduled (dwell-time) reset map `J`: flow
$\dot X=\operatorname{He}(AX)+\sum_l A_l X A_l^{*}$ between jumps, reset
$X^{+}=J X J^{*}$ at each $t_k$.

```matlab
S = mvst.System.impulsive([0 1; -1 0], [0;1], 0.5*eye(2));
S.tag
```
```
ans =
    'impulsive'
```

## Adopting legacy structs: `fromstruct`

Two struct conventions coexist in the engine layer: **thin** (the OC / Riccati
/ steering layer, drift `A`, input `B`) and **rich** (the SOS layer, drift
`A0`, input `B0`). `mvst.System.fromstruct` adopts any of a thin bare mode
(`mvst_mode` output), a thin system (`mvst_system` output), or a rich struct.
For a thin input the round trip is exact:

```matlab
md = mvst_mode([-1 0;0 -2], [1;1], eye(2), 1);
S  = mvst.System.fromstruct(md);
isequal(S.thin(), md)
```
```
ans =
  logical
   1
```

The two bridge methods `S.thin()` and `S.rich()` emit the struct each engine
family consumes; you rarely call them directly, since the analysis methods do
it for you.

## Solver options

`mvst.Options` validates the options `solver`, `reltol`, and `verbosity`.

```matlab
o = mvst.Options('solver','sedumi','verbosity',0);
o.solver, o.reltol
```
```
ans =
    'sedumi'
ans =
   1.0000e-08
```

The SDP solvers are `'sedumi'` (default), `'sdpt3'`, and `'mosek'`.
For SOSTOOLS programs, `'nosdp'` selects SOSNOSDP. The function
`mvst_opts` accepts an options object or a structure with a `solver` field.

## Error-identifier conventions

MVST error identifiers usually give the function or class and the
reason for the error. For example, the following call supplies a
nonsquare drift matrix.

```matlab
S = mvst.System.ct([1 2 3], [1;1]);
```
```
mvst:System:notSquare : A must be square; got 1 x 3.
```

Use the `identifier` property of the exception to distinguish errors
such as `mvst:System:notSquare` and `mvst:opts:solverMissing`.
MATLAB validation functions can also raise their own errors.

## Method sugar

The analysis and synthesis methods include `stability`, `stabilize`,
`l2gain`, `hinfnorm`, `passivity`, `kyp`, `dissipativity`, `dissyn`,
`steer`, `gamegamma`, `ocfinite`, `ocinfinite`, `ocaverage`, `pos`,
and `perf`. The available calculations depend on the model class.
Some routines, such as `mvst_oc_sos`, are called directly.

## Worked example: a covariance model is the second moment

This example closes the loop on the second-moment link above. It builds the
continuous-time covariance generator of a scalar-noise diffusion, propagates it,
and checks the result against a direct Monte-Carlo simulation of the underlying
vector SDE. Take

$$\mathrm{d}x=A x\,\mathrm{d}t+A_c x\,\mathrm{d}W,\qquad A=\begin{bmatrix}-1&0.5\\0&-2\end{bmatrix},\quad A_c=0.3\begin{bmatrix}0&0\\1&0\end{bmatrix},$$

started from $x(0)\sim\mathcal{N}(0,I_2)$, so $X(0)=I_2$. The covariance obeys
$\dot X=A X+X A^{*}+A_c X A_c^{*}$, which in vectorized form is the linear ODE
$\dot{\operatorname{vec}}(X)=\big(I\otimes A+A\otimes I+A_c\otimes A_c\big)\operatorname{vec}(X)$.

```matlab
A = [-1 0.5; 0 -2]; Ac = 0.3*[0 0;1 0]; X0 = eye(2); n = 2; tf = 2;
Kfull = kron(eye(n),A) + kron(A,eye(n)) + kron(Ac,Ac);   % covariance operator
Xode  = reshape(expm(tf*Kfull)*X0(:), n, n);             % covariance at t = 2

rng(0); N = 20000; dt = 1e-3; tt = 0:dt:tf;              % Monte-Carlo of the SDE
X = chol(X0,'lower')*randn(2,N);
for k = 1:numel(tt)-1
    X = X + (A*X)*dt + (Ac*X).*(sqrt(dt)*randn(1,N));
end
Xmc = (X*X')/N;
fprintf('covariance-ODE trace = %.4f\n', trace(Xode));
fprintf('Monte-Carlo   trace = %.4f\n', trace(Xmc));
```
```
covariance-ODE trace = 0.0233
Monte-Carlo   trace = 0.0233
```

The traces agree to four decimal places. Compare the entries of the matrices.

```matlab
disp(Xode); disp(Xmc);
```
```
    0.0221    0.0014
    0.0014    0.0013

    0.0220    0.0014
    0.0014    0.0013
```

The covariance equation gives the exact second moment. At a fixed time
step, increasing the number of paths estimates the second moment of
the Euler-Maruyama approximation more accurately. Convergence to the
continuous-time value also requires the time step to tend to zero.

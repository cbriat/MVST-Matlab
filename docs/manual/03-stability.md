# 3. Stability

[Manual index](index.md) | Prev: [Systems](02-systems.md) | Next: [Stabilization](04-stabilization.md)

We use `S.stability` to test mean-square stability by computing
eigenvalues and `mvst_stab_sos` to obtain Lyapunov certificates under
dwell-time constraints. In the first example with periodic resets
we compare the computed critical dwell-time with its exact value.

## Mathematical setting

### What is being stabilized

Recall from [Systems](02-systems.md) that the state is a Hermitian matrix
$X(t)$, almost always the second moment $X=\mathbb{E}[x x^{*}]$ of an underlying
vector system. Because $\operatorname{tr}X=\mathbb{E}\|x\|^{2}$, decay of $X$ is
exactly **mean-square** decay of $x$.

### Mean-square exponential stability

The system is (uniformly) exponentially stable when the matrix state contracts
at a geometric rate. For an impulsive system with flow rate $\alpha>0$ and
per-jump contraction $\rho\in(0,1)$ the definition is the hybrid bound

$$\|X(t)\|\le\beta e^{-\alpha(t-s)} \rho^{ \kappa(t,s)} \|X(s)\|,\qquad t\ge s\ge t_0,$$

with $\beta\ge1$, $\kappa(t,s)$ the number of jumps in $(s,t]$, and
$\|X\|=\operatorname{tr}X$. Here we use the trace norm on positive semidefinite matrices. Persistent
flowing ($\rho=1$) gives $\|X(t)\|\le\beta e^{-\alpha(t-s)}\|X(s)\|$, and
persistent jumping ($\alpha=0$) gives
$\|X(t)\|\le\beta\rho^{\kappa(t,s)}\|X(s)\|$.

Since $\|X\|=\operatorname{tr}X=\mathbb{E}\|x\|^{2}$, this is mean-square
exponential stability of the vector system. For the pure continuous-time
diffusion $\mathrm{d}x=A_0x\,\mathrm{d}t+\sum_l A_l x\,\mathrm{d}W_l$ it is
equivalent to the existence of $P\succ0$ with

$$A_0^{*}P+PA_0+\sum_{l=1}^{q}A_l^{*}P A_l\prec0.$$

For the discrete recursion

$$x(k+1)=\sum_i\nu_i(k) A_i x(k),$$

assume that the scalars are independent across channels and times,
independent of the initial state, centered and of unit variance.
The corresponding Lyapunov inequality is

$$\sum_i A_i^{*}P A_i-P\prec0,\qquad P\succ0.$$

### The lift, and why a spectrum decides stability

The flow and jump operators are linear on the space of Hermitian matrices, so
they have a **matrix representation**. For the **real data** the engines handle
(see the data-scope note in [Systems](02-systems.md)), the identity
$\operatorname{vec}(A X B^{\top})=(B\otimes A)\operatorname{vec}(X)$ turns the
operators $\mathcal{F}(X)=A_0X+XA_0^{\top}+\sum_l A_l X A_l^{\top}$ and
$\mathcal{J}(X)=\sum_l J_l X J_l^{\top}$ into the $n^{2}\times n^{2}$ matrices

$$M_{\mathcal{F}}=I_n\otimes A_0+A_0\otimes I_n+\sum_{l}A_l\otimes A_l,\qquad M_{\mathcal{J}}=\sum_{l}J_l\otimes J_l,$$

with **no conjugation** (the general Hermitian form carries $\overline{A_0}$,
$\overline{A_l}$, $\overline{J_l}$, which coincide with these on real data). The operators preserve the subspace of real symmetric
matrices. We represent their restrictions using an isometry $U$ (the scaled half-vectorization of
`mvst_svecbasis`, dimension $n(n+1)/2$), giving the **reduced** real
representations

$$\widetilde M_{\mathcal{F}}=U^{\top}M_{\mathcal{F}}U,\qquad \widetilde M_{\mathcal{J}}=U^{\top}M_{\mathcal{J}}U.$$

This is exactly what `mvst_liftsym` builds. Its eigenvalues give the spectrum on
the symmetric subspace. This suffices for real second moments.
For Markov jump systems we use the coupled operator on all modes.
For a periodic schedule we use the transition over a full period.

- **Continuous-flow classes** (`ct`, `mjls`, `poisson`, `levy`): the coordinate vector of the solution of
  $\dot X=\mathcal{F}(X)$ is $e^{\widetilde M_{\mathcal{F}}t}\operatorname{svec}(X_0)$,
  so it decays iff the **spectral abscissa** is negative,

$$\mu(\mathcal{F})=\max\{\operatorname{Re}\lambda:\lambda\in\lambda(\widetilde M_{\mathcal{F}})\}<0.$$

- **Discrete / monodromy classes** (`dt`, `dtmjls`, `sampled`, `impulsive`,
  `switched`): the coordinate vector of the solution of $X(k{+}1)=\mathcal{J}(X(k))$ is
  $\widetilde M_{\mathcal{J}}^{ k}\operatorname{svec}(X_0)$, so it decays iff the
  **spectral radius** is below one, equivalently the log spectral radius is
  negative,

$$\varrho(\mathcal{J})=\max\{|\lambda|:\lambda\in\lambda(\widetilde M_{\mathcal{J}})\}<1\iff\log\varrho(\mathcal{J})<0.$$

### Monodromy operators for dwell-time classes

Let $\mathcal{U}(\theta,0)$ denote the flow between two scheduled resets.
For post-jump samples, the transition over an interval of length $\theta$ is

$$
X(t_{k+1}^+) = \mathcal{J}(\mathcal{U}(\theta,0)X(t_k^+)),
\qquad \mathcal{J}(X) = \sum_l J_l X J_l^* .
$$

Each slice of `J` contributes one term. For a spontaneous jump
with matrix $J_f$ and rate $\lambda$, add the following term to the flow generator.

$$
\lambda(J_f X J_f^* - X).
$$

For constant data and a fixed period, `mvst_stability` tests the spectral
radius of the product of the reset matrix in the lifted coordinates and
the exponential of the lifted flow generator. For pre-jump samples the
two factors occur in reverse order. The products have the same spectrum.
The order matters when testing an inequality with a fixed vector.

### Dwell-time notions

The admissible jump sequences are constrained through the spacings
$\Delta_k=t_{k+1}-t_k$:

- **Arbitrary**: no constraint (certified by a single constant $P$).
- **Constant (periodic)**, $\Delta_k\equiv\bar T$: one periodic sequence.
- **Minimum**, $\Delta_k\ge\bar T$: jumps never closer than $\bar T$.
- **Range**, $\Delta_k\in[T_{\min},T_{\max}]$.

The four cases above are available in `mvst_stab_sos`.
A maximum dwell-time imposes $\Delta_k\le\bar T$ and an average
dwell-time imposes $\kappa(t,s)\le N_0+(t-s)/\tau^*$.
These two constraints require separate tests.

### Margin conventions

The margin returned by `mvst_stability` concerns the second moment.
For the scalar diffusion

$$\mathrm{d}x=ax\mathrm{d}t+b x\mathrm{d}W,$$

the mean has exponent $a$ and the second moment has exponent $2a+b^2$.
Hence, halving the latter gives the mean exponent only when $b=0$.
A negative margin gives mean-square exponential stability.

- continuous-flow classes: margin $=\mu(\mathcal{F})$, the spectral abscissa;
- discrete / monodromy classes: margin $=\log\varrho$, the log spectral radius.

The `res.kind` field names the criterion used. A log radius is measured
per step or per cycle. Divide it by the cycle duration to obtain
the exponent per unit time. The decision tests `res.margin < opts.tol`
with default threshold zero. On a grid `res.spectrum` is empty.

### Timer-dependent certificates

For a fixed period $T_p$ and constant data, exponential stability
is equivalent to the existence of a continuously differentiable
positive definite Lyapunov matrix $P(\tau)$ on $[0,T_p]$ and
constants $\alpha_3,\alpha_4>0$ satisfying

$$\dot P(\tau)+\mathcal{F}^{*}(\tau,P(\tau))\preceq-\alpha_3 I_n \text{ on } (0,T_p),\qquad \mathcal{J}^{*}(P(0))-P(T_p)\preceq-\alpha_4 I_n.$$

For a numerical test we restrict $P$ to polynomials of degree at most
`dwell.deg`. With $\theta=\tau/T_p$ the multiplier
$\theta(1-\theta)$ restricts the matrix sum-of-squares conditions
to the unit interval. Feasibility at a given degree is sufficient.

## Exact analysis: `S.stability`

`S.stability` decides mean-square (exponential) stability from an exact
spectral test on the relevant lifted second-moment operator (the reduced
representation on the symmetric subspace). No sum-of-squares and no
optimization are used. The system is treated as autonomous: the drift is the
flow or closed-loop generator, and any input matrix is ignored.

`res.stable` is the decision, `res.margin` the margin (abscissa or log-radius as
above), `res.spectrum` the lifted eigenvalues, and `res.kind` the criterion.

### Continuous-time with state-multiplicative noise

The lifted generator here is
$\widetilde M_{\mathcal{F}}$ of $\dot X=\operatorname{He}(AX)+A_c X A_c^{*}$, and
its abscissa is the margin.

```matlab
S = mvst.System.ct([0 1;-2 -1], zeros(2,0), 'Ac', 0.15*eye(2));
r = S.stability();
fprintf('stable=%d  margin=%.6f  kind=%s\n', r.stable, r.margin, r.kind);
```
```
stable=1  margin=-0.977500  kind=ct:spectral-abscissa
```

The deterministic drift has spectral abscissa $-0.5$.
The diffusion adds $0.15^2$ to the second-moment exponent $-1$,
which gives $-0.9775$.

### Switched system on a dwell-time grid

For a switched system the decision is for the **single periodic schedule** that
visits the modes in index order (1, 2, ..., M) with the same dwell-time `T` in
each mode (the monodromy over one such cycle), not a certificate for arbitrary
or worst-case switching. Pass the dwell-time through `OPTS.T`; a vector produces
a stability-vs-dwell-time curve in `res.curve`.

```matlab
S = mvst.System.switched({[-1 1;0 -2],[-2 0;1 -1]}, {zeros(2,0),zeros(2,0)});
r = S.stability(struct('T',0.5));
fprintf('stable=%d  margin=%.6f  kind=%s\n', r.stable, r.margin, r.kind);
```
```
stable=1  margin=-2.000000  kind=switched:monodromy-log-radius
```

### Impulsive system

The margin is the log spectral radius of the one-cycle monodromy
$\widetilde M_{\mathcal{J}}e^{\widetilde M_{\mathcal{F}}T}$.

```matlab
S = mvst.System.impulsive([0 1;-1 0], zeros(2,0), 0.5*eye(2));
r = S.stability(struct('T',0.5));
fprintf('stable=%d  margin=%.6f  kind=%s\n', r.stable, r.margin, r.kind);
```
```
stable=1  margin=-1.386294  kind=impulsive:monodromy-log-radius
```

A pure discrete-time single-mode system has no dedicated factory; request it
with `OPTS.class = 'dt'`.

## Case study: stability versus dwell-time

This end-to-end study builds a system with a flow/jump trade-off, sweeps
the dwell-time to trace the stability curve, locates the critical dwell-time
where the monodromy radius crosses one, and confirms it against a closed-form
prediction.

Take an **unstable** flow damped only by a **contractive periodic
reset**:

$$A=\begin{bmatrix}0&1\\2&0.1\end{bmatrix}\quad(\text{unstable}),\qquad J=0.4 I_2\quad(\text{contractive}).$$

Over one dwell-time interval of length $T$ the second-moment monodromy grows through
the flow (lifted abscissa $a=\mu(\mathcal{F})>0$) and contracts through the reset
(lifted radius $\rho=\varrho(\mathcal{J})<1$), and the lifted reset is a scalar multiple of the identity. Hence the radius is exactly
$\rho e^{aT}$ and the log radius crosses zero at the critical dwell-time
$T^{*}=\log(1/\rho)/a$: stable for $T<T^{*}$, unstable for $T>T^{*}$.

```matlab
A0 = [0 1; 2 0.1];  J = 0.4*eye(2);
S  = mvst.System.impulsive(A0, zeros(2,0), J);

a   = max(real(eig(mvst_liftsym(A0,{}))));       % lifted flow abscissa
rho = max(abs(eig(mvst_liftsym(zeros(2),{J}))));  % lifted reset radius
fprintf('lifted flow abscissa a   = %.6f\n', a);
fprintf('lifted reset radius  rho = %.6f\n', rho);

Tgrid = linspace(0.05, 1.2, 240);
r = S.stability(struct('T', Tgrid));       % stability-vs-dwell-time curve
idx = find(r.curve.margin < 0, 1, 'last');
Tstar = interp1(r.curve.margin(idx:idx+1), Tgrid(idx:idx+1), 0);
fprintf('critical dwell-time  T* (from curve)      = %.6f\n', Tstar);
fprintf('critical dwell-time  T* = log(1/rho)/a    = %.6f\n', log(1/rho)/a);
```
```
lifted flow abscissa a   = 2.930194
lifted reset radius  rho = 0.160000
critical dwell-time  T* (from curve)      = 0.625413
critical dwell-time  T* = log(1/rho)/a    = 0.625413
```

The critical dwell-time obtained from the swept curve matches the closed-form
$\log(1/\rho)/a$ to all printed digits. Sampling a few points across $T^{*}$
shows the sign change of the log radius:

```matlab
for T = [0.2 0.5 0.6244 0.8 1.0]
    rr = S.stability(struct('T', T));
    fprintf('  T=%.4f  logradius=%+.4f  stable=%d\n', T, rr.margin, rr.stable);
end
```
```
  T=0.2000  logradius=-1.2465  stable=1
  T=0.5000  logradius=-0.3675  stable=1
  T=0.6244  logradius=-0.0030  stable=1
  T=0.8000  logradius=+0.5116  stable=0
  T=1.0000  logradius=+1.0976  stable=0
```

The unstable mode grows for $T>T^*$ and decays for $T<T^*$.
At equality its magnitude is preserved from one sample to the next.

Now consider an oscillator with a periodic velocity reset,

$$
A=\begin{bmatrix}0&1\\-1&0\end{bmatrix},
\qquad J=\operatorname{diag}(1,0.3).
$$

The state transition has determinant $0.3$ and trace $1.3\cos T$.
For $|1.3\cos T|\le 2\sqrt{0.3}$ both eigenvalues have modulus
$\sqrt{0.3}$, giving the minimum second-moment margin $\log(0.3)$.
All five periods below yield stability. At $T=\pi$ the position
changes sign without decreasing in magnitude.

```matlab
Ss = mvst.System.impulsive([0 1;-1 0], zeros(2,0), [1 0;0 0.3]);
for T = [0.2 0.5 1.0 2.0 3.0]
    rr = Ss.stability(struct('T', T));
    fprintf('  T=%.3f  logradius=%+.4f  stable=%d\n', T, rr.margin, rr.stable);
end
```
```
  T=0.200  logradius=-0.0768  stable=1
  T=0.500  logradius=-0.6301  stable=1
  T=1.000  logradius=-1.2040  stable=1
  T=2.000  logradius=-1.2040  stable=1
  T=3.000  logradius=-0.0378  stable=1
```

## Dwell-time SOS analysis: `mvst_stab_sos`

The sum-of-squares stability test certifies stability of an impulsive system
under a dwell-time regime by a matrix-SOS program in the timer (SOSTOOLS +
SeDuMi). It is the computational form of the timer-dependent DLMI certificate
above: it searches for a polynomial $P(\tau)=\sum_i P_i\tau^{i}$ making the flow
and jump inequalities hold as SOS matrices on the dwell-time interval. The dwell-time
struct selects the regime: `'arbitrary'`, `'discrete'`, `'periodic'` (fixed
`Tbar`), `'minimum'` (`Tbar`), or `'range'` (`[Tmin,Tmax]`), and `.deg` sets the
timer polynomial degree of the certificate.

The following certifies a fixed periodic dwell-time for a marginally stable flow
with a contractive reset:

```matlab
sys = struct('A0',[0 1;-1 0], 'J', 0.5*eye(2));
res = mvst_stab_sos(sys, struct('type','periodic','Tbar',0.5,'deg',4));
fprintf('feas=%d  slack=%.3e\n', res.feas, res.slack);
```
```
feas=1  slack=5.000e-01
```

Here `res.feas` tests whether the computed slack exceeds
$10^{-7}$. Check the recovered inequalities before using the result.
For a minimum dwell-time $\bar T$, the flow inequality at $\bar T$
also holds with zero timer derivative. Use
`res.Pfun(min(tau,Tbar))` in the single-mode case.
For switched systems `mvst_stab_sos_modes` returns a cell array
`res.Pfun` with one function per mode, with the timer already limited to $\bar T$.
The resulting bound need not equal a critical period.

This routine requires SOSTOOLS and an SDP backend (see
[Getting started](01-getting-started.md)). The exact `S.stability` needs only
base MATLAB, and the case study above uses only the exact engine.

## Further stability engines

These two engines are called directly as `mvst_*` functions (there is no
`mvst.System` method for them).

### `mvst_stab_critical`: critical parameter on the stability margin

`res = mvst_stab_critical(sys, param, range, opts)` finds, by bisection, the
value of a scalar parameter in `range = [lo hi]` at which the exact
mean-square stability margin of `sys` (from `mvst_stability`) crosses zero. By
default `param` is forwarded as an `opts` field to `mvst_stability`, so the
natural use is the dwell-time or sampling period `'T'`; for an arbitrary
parameter (a noise scale, a coupling rate) supply `opts.setter = @(sys,x)
sys_rebuilt_at_x`, and `param` is then only a label.

```matlab
sys = struct('A',[0.3 1;0 0.3],'J',0.5*eye(2));   % unstable flow, contracting reset
res = mvst_stab_critical(sys,'T',[0.01 5],struct('class','impulsive'));
fprintf('crit=%.4f margin_at=%.1e\n',res.crit,res.margin_at);
```
```
crit=2.3105 margin_at=2.1e-09
```

The system is stable for dwell-time periods below `res.crit = 2.3105` and unstable
above; `res.margin_at` is the margin at the returned value (zero up to the
bisection tolerance). Choose an interval containing a single crossing.
The routine rejects an interval if the two boundary values of
the margin lie strictly on the same side of the threshold.

### `mvst_stab_delay`: delay-independent stability

`res = mvst_stab_delay(sys, opts)` tests delay-independent stability.
For `opts.domain = 'ct'` (default), supply `A0`, a cell `Al` of
instantaneous channels and a cell `Ad` of delayed channels.
For `'dt'` use `Jl` and `Hd`, respectively, and integer delays.
The matrix inequalities use SOSTOOLS by default or YALMIP with
`opts.engine = 'yalmip'`. For `'positive'` supply a Metzler matrix
`A0` and a nonnegative delayed matrix `A1`. This case uses a linear
program for the sum of the two matrices.

```matlab
C = struct('A0',diag([-2 -3]),'Ad',{{diag([0.5 0.5])}});
r = mvst_stab_delay(C,struct('domain','ct'));
fprintf('stable=%d margin=%.4f\n',r.stable,r.margin);
```
```
stable=1 margin=-3.7500
```

`res.margin` is the spectral abscissa of the zero-delay operator; it is
negative here, so the system is stable for every delay.

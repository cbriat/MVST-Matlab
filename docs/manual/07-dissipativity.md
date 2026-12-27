# 7. Dissipativity

[Manual index](index.md) | Prev: [Steering](06-steering.md) | Next: [Games](08-games.md)

This chapter presents the L2-gain and passivity tests and the
sum-of-squares program for a general quadratic supply.

## Mathematical setting

**The system with a port.** Consider the stochastic system with disturbance
$w$ and performance output $z$ given on flows by

$$
\mathrm{d}x = (A x + B_w w)\mathrm{d}t
   + \sum_l (A_l x + D_{w,l} w)\mathrm{d}W_l ,
\qquad
z = C x + D_w w .
$$

As in [Systems](02-systems.md), the $W_l$ are independent standard Wiener
processes. The toolbox fields are `A0`, `Bw`, `Ac`, `Dwc`, `C` and `Dw`.
Let $\zeta=\operatorname{col}(x,w)$, $X=\mathbb{E}[\zeta\zeta^*]$ and
$X_1=\mathbb{E}[xx^*]$. At a scheduled jump, $X(t_k^-)$ is formed with
the pre-jump state and the discrete disturbance at $t_k$.

**The supply rate.** For a Hermitian matrix $M$ of arbitrary sign, the flow
supply rate is

$$
\sigma_f=\langle M,X\rangle=\mathbb{E}[\zeta^*M\zeta],
\qquad M=\begin{bmatrix}Q_s&S_s\\ S_s^*&R_s\end{bmatrix}.
$$

The supply at a scheduled jump is $\sigma_k=\langle M_k,X(t_k^-)\rangle$.
For the matrix-valued system, the same pairings apply to every admissible
$X\succeq0$ with state block $X_1$.

**The storage and the dissipation inequality.** Along every admissible
trajectory, a linear storage function satisfies

$$
V(t)=\langle -P(t),X_1(t)\rangle,
\qquad \dot V(t)\le\sigma_f(t),
\qquad V(t_k^+)-V(t_k^-)\le\sigma_k,
$$

where the inequalities hold almost everywhere on flows and at every jump,
respectively. The Hermitian matrix $P$ has no prescribed sign. It is
Lipschitz on each flow interval and right-continuous with left limits
at jumps. Hence, for $t\ge s$,

$$
V(t)-V(s)\le\int_s^t\sigma_f(u)\mathrm{d}u+\sum_{s<t_k\le t}\sigma_k.
$$

With zero terminal supply, the **available storage** $V_a(s,Y)$ is the
supremum of the extracted supply (the negative of the right-hand side)
over all finite horizons and admissible trajectories with $X_1(s)=Y$.
Infinite-horizon dissipativity means that $V_a(s,Y)$ is finite for every
$Y\succeq0$. Any linear storage with $S=-P\succeq0$ gives the bound
$V_a(s,Y)\le\langle S(s),Y\rangle$. Equality need not hold.

**The mean-square hybrid gain.** The gain is the smallest $\gamma\ge0$
such that

$$
\lVert z\rVert_{L_2\times\ell_2}\le\gamma\lVert w\rVert_{L_2\times\ell_2}
$$

for every admissible trajectory with $X_1(0)=0$ and finite input energy.
For the gain and (S), start at time zero after any initial jump and
number only subsequent jumps. If no such bound exists, the gain is $+\infty$. For the stochastic system,

$$
\lVert z\rVert^2_{L_2\times\ell_2}
   =\mathbb{E}\left[\int_0^\infty z_c^*z_c\mathrm{d}t
     +\sum_{k\ge1}z_{d,k}^*z_{d,k}\right],
$$

and similarly for $w$. Absent channels contribute zero. For general
matrix trajectories the energies are evaluated using the corresponding
pairings with $X$ on flows and $X(t_k^-)$ at jumps. For a stable
deterministic continuous-time LTI system, the induced $L_2$-gain of
the vector system equals the
$H_\infty$ norm of the transfer matrix. When internal stability is required
for the stochastic system, we impose mean-square stability. A Hurwitz
drift matrix alone does not ensure this property.

**The two supplies.** Let $m$ be the dimension of $w$,
$\widetilde C=\begin{bmatrix}C&D_w\end{bmatrix}$ and
$\operatorname{He}(N)=N+N^*$. For the bounded-real supply,

$$
\sigma_f=\mathbb{E}[\gamma^2\lVert w\rVert^2-\lVert z\rVert^2],
\qquad
M=\begin{bmatrix}0&0\\0&\gamma^2 I_m\end{bmatrix}-\widetilde C^*\widetilde C.
$$

The jump supply uses the corresponding discrete signals. If there is no
discrete disturbance, it reduces to $-\mathbb{E}[\lVert z_{d,k}\rVert^2]$.
A nonnegative linear storage gives the gain bound from rest.

For the converse at time zero, assume the following decomposition (S).
Every admissible trajectory on a finite horizon is the sum of two
admissible trajectories $X_0$ and $X_r$. The latter starts from rest.
The supply extracted along $X_0$ is at most $c\lVert X_1(0)\rVert$,
uniformly over all such trajectories and horizons. Assume also that
$X_r$ can be continued with zero input after the horizon. Its total
output energy then bounds its output energy on the finite interval.
Hence, the gain bound makes the supply extracted along $X_r$
nonpositive. By linearity, $V_a(0,Y)\le c\lVert Y\rVert$.
For other starting times the argument requires the corresponding
gain bound and decomposition at each such time.

For passivity, $z$ and $w$ have the same dimension and

$$
\sigma_f=2\operatorname{Re}\mathbb{E}[z^*w],
\qquad
M=\begin{bmatrix}0&C^*\\C&\operatorname{He}(D_w)\end{bmatrix}.
$$

The same formula applies at a jump port. On flows, input and output strictness
subtract $\nu I_m$ from the disturbance block and
$\rho\widetilde C^*\widetilde C$ from $M$, respectively.

**The KYP certificate.** For the flow model above and a constant
$P\preceq0$, the flow inequality is certified by

$$
\mathcal{C}_M(P) =
\begin{bmatrix}
  \operatorname{He}(A^{*}P) + \sum_l A_l^{*}P A_l + Q_s &
  P B_w + \sum_l A_l^{*}P D_{w,l} + S_s \\
  \ast & \sum_l D_{w,l}^{*}P D_{w,l} + R_s
\end{bmatrix} \succeq 0 .
$$

For a time-varying $P\preceq0$, add $\dot P$ to the state block, as in
`flow_cM` in `mvst_diss_sos`. For a scheduled reset
$x^+=Jx^-+B_d w_d$, the corresponding jump condition is

$$
\begin{bmatrix} J & B_d \end{bmatrix}^* P(t_k^+)
\begin{bmatrix} J & B_d \end{bmatrix}
-\begin{bmatrix} P(t_k^-)&0\\0&0\end{bmatrix}+M_k\succeq0.
$$

In the absence of a discrete disturbance, only the state block is needed.

## Supply-rate convention in the toolbox

In `mvst_diss_sos`, set `supply.type` to `'l2gain'`, `'passivity'` or `'qsr'`.
For `'passivity'`, `nu` and `rho` apply to the flow port. For strictness
at scheduled jumps as well, specify the quadratic supply with `'qsr'`
and the jump weights `Qk`, `Sk` and `Rk`.

## L2-gain: `S.l2gain`

`S.l2gain` selects the gain calculation according to the system class.
Supply the disturbance input `Bw` and output `C` through the factory:

```matlab
S = mvst.System.ct([-1 0.5; 0 -2], zeros(2,0), 'Bw', [1;0], 'C', [1 0]);
fprintf('L2 gain = %.6f  method=%s\n', S.l2gain().gamma, S.l2gain().method);
```
```
L2 gain = 1.000001  method=ct
```

The field `res.gamma` gives the numerical level and `res.method` the
system class inferred from the data or specified in `opts.class`.
In the Poisson case, `Ac` and `Dwc` use the same Brownian channel
order. Missing trailing matrices are zero. In particular, `Dwc` may
be specified alone. The Poisson routine uses a finite horizon of
length `res.info.Thoriz` (default 60). The resulting estimate can
underestimate the infinite-horizon gain.

For a sampled output, `mvst_l2gain_sd_hybrid` checks the pivot after
each backward jump and on the polynomial interpolant of each integration
step. The bisection tolerance does not bound the integration error.
Failure to find a feasible upper bound raises an error.

## Passivity by frequency sweep: `mvst_passivity_ct`

For a square continuous-time LTI system with $A$ Hurwitz, define
$$
G(s)=C(sI_n-A)^{-1}B_w+D_w.
$$
The routine `mvst_passivity_ct` evaluates the smallest eigenvalue of
$G(j\omega)+G(j\omega)^*$ at zero, at 4,000 logarithmically spaced
frequencies from $10^{-3}$ to $10^3$, and at $10^6$. The minimum
over this grid estimates the input passivity index for the supply
$2\operatorname{Re}(w^*z)-\nu\lVert w\rVert^2$. The routines
`mvst_passivity` and `mvst_isp_margin_ct` use the same convention.

```matlab
[passive,nu] = mvst_passivity_ct([-1 0;0 -2], [1;1], [1 1], 0.5);
fprintf('passive=%d  nu=%.6f\n', passive, nu);
```
```
passive=1  nu=1.000000
```

The signature is `mvst_passivity_ct(A, Bw, C, Dw)`. Check stability
before calling the routine and use `size(C,1) == size(Bw,2)`.
The flag `passive` is true when `nu` is at least $-10^{-7}$.
The sampled minimum is an upper bound on the infimum over all
frequencies. A positive estimate can miss a violation between samples.
Use `mvst_passivity` for the Hamiltonian test when applicable.

## Dissipativity SOS: `mvst_diss_sos`

`mvst_diss_sos(sys, supply, dwell, mode)` tests dissipativity for one mode
by a sum-of-squares program. Pass a structure with `A0`, a mode from
`mvst_mode`, or a system from `mvst_system` containing one mode.
Specify the disturbance, output, noise and reset matrices on the mode or
on the system. If both specify a nonempty value for a field, the values
must agree. Zero counts as a supplied value. Use `Bw` for the disturbance
and `B` for the control. For several modes, pass mode-indexed `A0`, a common `Bw` and
common or mode-dependent `C` directly to `mvst_diss_sos_modes`.

For the L2-gain, `'gamma'` uses bisection. At a fixed supply, `'feas'`
requires positive common slack and checks the storage `S = -P` and the
original inequalities numerically. A passive system with zero feedthrough
can fail this stricter test.

### L2-gain supply, compared to the exact gain

Compare the estimates from constant storage and Riccati integration with the exact gain.

```matlab
A = [-3 0;0 -3]; Bw=[0;1]; C=[0.5 1]; Dw=0.5;
r = mvst_diss_sos(struct('A0',A,'Bw',Bw,'C',C,'Dw',Dw), ...
                  struct('type','l2gain'), struct('type','arbitrary'), 'gamma');
gR = mvst_l2gain_ct_mjls({A},Bw,{C},Dw,0);
fprintf('SOS-dual gamma=%.6f  Riccati gamma=%.6f  |diff|=%.2e\n', ...
        r.gamma, gR, abs(r.gamma-gR));
```
```
SOS-dual gamma=0.833334  Riccati gamma=0.833986  |diff|=6.52e-04
```

The transfer function is $1/2+1/(s+3)$, so the exact gain is $5/6$.
The SOS value is 0.833334. The one-mode Riccati calculation gives
0.833986. It uses a finite integration horizon and a numerical bisection.
The difference between the computed values does not measure the
conservatism of the SOS condition.

### Passivity supply

```matlab
rp = mvst_diss_sos(struct('A0',[-2 1;0 -3],'Bw',[1;0],'C',[1 0],'Dw',1), ...
                   struct('type','passivity'), struct('type','arbitrary'), 'feas');
fprintf('passivity feasible=%d\n', rp.feas);
```
```
passivity feasible=1
```

Use `Tbar` for `'periodic'` or `'minimum'` and `Tmin` and `Tmax` for `'range'`.
The `'discrete'` case needs no timer. Pair `Ac` and `Dwc` by channel.
Missing trailing matrices are zero. Use `Jf`, `lamf` and `Bdf` for Poisson
resets and `J`, `Bd`, `CJ` and `DJ` for scheduled jumps. The routine
requires SOSTOOLS and a compatible solver.

## Worked case study: compare three L2-gain calculations

For a deterministic continuous-time system with a Hurwitz drift matrix,
`S.l2gain` uses bisection and a Hamiltonian eigenvalue test. The frequency
and the input and output matrices are scaled before the test. The solver
returns an accepted upper endpoint. It raises an error if none of the
60 trials for an initial upper endpoint succeeds. Bisection stops at an
absolute width of $10^{-4}$ or when no further subdivision is possible.
The example compares this calculation with a sum-of-squares program
and a frequency sweep.

```matlab
A = [-2 1; 0 -3]; Bw = [1;1]; C = [1 0]; Dw = 0;
S  = mvst.System.ct(A, zeros(2,0), 'Bw', Bw, 'C', C, 'Dw', Dw);
ex = S.l2gain();
sos = mvst_diss_sos(struct('A0',A,'Bw',Bw,'C',C,'Dw',Dw), ...
                    struct('type','l2gain'), struct('type','arbitrary'), 'gamma');
w = logspace(-2,2,20000); G = zeros(size(w));
for k = 1:numel(w); G(k) = abs(C*((1i*w(k)*eye(2)-A)\Bw) + Dw); end
fprintf('Hamiltonian gamma = %.6f  (method=%s)\n', ex.gamma, ex.method);
fprintf('SOS-dual     gamma = %.6f  (|diff|=%.2e)\n', sos.gamma, abs(ex.gamma-sos.gamma));
fprintf('freq-sweep  Hinf   = %.6f\n', max(G));
```
```
Hamiltonian gamma = 0.666687  (method=ct)
SOS-dual     gamma = 0.666667  (|diff|=2.05e-05)
freq-sweep  Hinf   = 0.666657
```

The transfer function is $(s+4)/((s+2)(s+3))$. Its impulse response
is nonnegative, so its gain is the value $2/3$ at zero frequency.
The Hamiltonian calculation gives 0.666687 and the SOS program gives
0.666667. The frequency grid starts at 0.01 and omits zero. This
explains the slightly smaller value of 0.666657.

For linear positive systems, dissipativity with a general linear supply is
handled by the copositive-LP routine `mvst_pos_supply` (see
[Positive systems](10-positive-systems.md)).

## Further dissipativity engines

### `mvst_kyp`: operator-domain KYP

Use `mvst_kyp(sys, opts)` with `opts.domain` set to `'ct'` (default),
`'dt'` or `'hybrid'`. Choose `opts.supply` as `'boundedreal'` or
`'passivity'`, or supply a symmetric matrix `opts.M` of arbitrary sign.
In continuous and discrete time, the routine tests both the storage LMI
and the dual condition on stationary second moments. A negative dual
value can give a witness in `res.witness`. Check `res.certifies` and
`res.info.fdiStatus`, since a solver failure can leave the result
undetermined. The default formulation uses SOSTOOLS. For these two
domains, `opts.engine = 'yalmip'` selects the optional YALMIP formulation.

For the periodic case specify `opts.Tp` and the reset `opts.J`.
With `opts.collapsed = true` (default), the routine applies the
discrete-time test to the pair
$$
\left(Je^{AT_p},\int_0^{T_p} e^{At}B_w\mathrm{d}t\right)
$$
and a supply for one step. With `opts.collapsed = false`, it tests
a polynomial storage on the flow interval and the jump inequality
using SOSTOOLS. Specify the jump input matrix in `opts.F` and the
jump supply in `opts.Mk`. In this case `res.fdi` is empty.

```matlab
A = [-1 0.5;0 -2]; Bw = [1;0.5]; C = [1 1]; Dw = 0.2;
r = mvst_kyp(struct('A',A,'Bw',Bw,'C',C,'Dw',Dw),struct('domain','ct','supply','boundedreal'));
fprintf('regular=%d gamma=%.4f certifies=%s\n',r.regular,r.gamma,r.certifies);
```
```
regular=1 gamma=1.5750 certifies=both
```

The impulse response apart from the feedthrough is nonnegative,
so the gain equals the value at zero frequency, $1.575$.
If the stability or reachability check fails, `res.regular` is
false and `res.certifies` is `'refused'`.

### `mvst_isp_margin_ct`: input-strict-passivity index

`[nu, P] = mvst_isp_margin_ct(A, Bw, C, Dw, Cc, Dwc, opts)` returns a
numerical lower bound on the largest input passivity index for a square
port. The routine checks the original inequality for the storage `S = -P`
and the supply $2w^Tz-\nu w^Tw$.
The state and output equations are
$$
  dx=(Ax+B_w w)dt+\sum_l(C_{c,l}x+D_{wc,l}w)dW_l,
  \qquad z=Cx+D_w w.
$$
The cells `Cc` and `Dwc` use the same channel order. Either cell array may be empty.

If the numerical solve fails and the state diffusion is zero, the routine
also tests the lossless equations for the drift. With disturbance diffusion
this additional test requires controllability of `(A,Bw)` and includes
the diffusion contribution in the input block. Rounding can prevent
verification of an equality. An error with identifier
`mvst:isp_margin_ct:unverified` leaves feasibility undecided.

```matlab
nu = mvst_isp_margin_ct([-1 0.5;0 -2],[1;0.5],[1 1],2,{},{});
fprintf('nu=%.4f\n',nu);
```
```
nu=4.0000
```

A positive `nu` certifies input strict passivity. A nonpositive lower
bound alone does not exclude it.

### `mvst_qsr_supply`: quadratic supply contract

`[Q,S,R] = mvst_qsr_supply(supply, p, m)` validates and unpacks the general
quadratic supply `s(z,w) = [z;w]'[Q S;S' R][z;w]` for an output of dimension `p`
and a disturbance of dimension `m`. Pass `'jump'` as a fourth argument to select
the jump weights (`supply.Qk, Sk, Rk`). It is the single validation point used
by the SOS dissipativity engines and `mvst.System.dissipativity`.

```matlab
sup = struct('type','qsr','Q',-1,'S',0,'R',4);   % L2-gain supply, gamma = 2
[Q,S,R] = mvst_qsr_supply(sup,1,1);              % -> Q = -1, S = 0, R = 4
```

The storage $\langle -P,X_1\rangle$ must have flow derivative
bounded above by the supply. For output dimension $p$ and input
dimension $m$, the bounded-real supply has
$$
Q=-I_p,\qquad S=0,\qquad R=\gamma^2 I_m.
$$
For passivity with indices $\nu,\rho$ and $p=m$, use
$$
Q=-\rho I_m,\qquad S=I_m,\qquad R=-\nu I_m.
$$

### `mvst_hinfnorm`: H-infinity norm with a uniform result

The call `res = mvst_hinfnorm(sys, opts)` uses `mvst_l2gain`.
The fields `res.gamma`, `res.class` and `res.method` give the numerical
level, class and routine used. Where available, `res.certificate`
contains a candidate storage `S`, the level `gamma` used to compute it
and a field `residual` for the Riccati equation. The certificate level
can exceed `res.gamma`. Otherwise `res.certificate` is empty.
The flag `res.diagnostics.exact` is false for finite-horizon shooting.
For sampled outputs it indicates numerical convergence of the iteration.
The object method is `S.hinfnorm()`.

```matlab
r = mvst_hinfnorm(struct('A0',[-1 1;0 -2],'Bw',[1;0],'C',[1 0]));
fprintf('gamma=%.4f class=%s method=%s\n',r.gamma,r.class,r.method);
```
```
gamma=1.0000 class=ct method=mvst_l2gain_ct
```

### `mvst_passivity`: routed passivity analysis with indices

For a square port, `res = mvst_passivity(sys, opts)` returns a
numerical passivity flag `res.passive`, the input index `res.nu_isp`
and the method `res.method`. The output index `res.rho_osp` can be
`NaN` and the storage `res.certificate` can be empty.
For a stable deterministic continuous-time LTI system, the input
index is the infimum over frequency of the smallest eigenvalue of
$G(j\omega)+G(j\omega)^*$. The default method uses Hamiltonian
bisection when the smallest eigenvalue of $D_w+D_w^*$ is sufficiently
far from zero. Otherwise it uses the input passivity program if
SOSTOOLS is available and a frequency grid if it is unavailable.
The object method is `S.passivity()`.

In discrete time, the Hamiltonian and SOS methods both convert the
storage to the original coordinates. When `res.certificate` is nonempty,
the matrix `res.certificate.S` has been checked numerically in the
discrete-time dissipation inequality at `res.certificate.nu`.

```matlab
r = mvst_passivity(struct('A0',[0 1;-1 -1],'Bw',[0;1],'C',[1 0],'Dw',0.5));
fprintf('passive=%d nu=%.4f rho=%.4f method=%s\n',r.passive,r.nu_isp,r.rho_osp,r.method);
```
```
passive=1 nu=0.3333 rho=0.7534 method=hamiltonian
```

### `mvst_l2gain_dt` and `mvst_l2gain_dt_mjls`: discrete-time gains

For a Schur stable matrix $A$, `mvst_l2gain_dt(A, Bw, C, Dw)`
estimates the induced gain of
$$
x(k+1)=Ax(k)+B_w w(k),\qquad z(k)=Cx(k)+D_w w(k)
$$
by a bilinear transformation and continuous-time Hamiltonian
bisection. No Control System Toolbox is required.
For a discrete-time Markov jump system, use
`[gam, S] = mvst_l2gain_dt_mjls(Ac, Bw, Cc, Dw, Ptr)` with cells
`Ac` and `Cc` of mode matrices and a row-stochastic transition
matrix `Ptr`. Both routines are available through `mvst_l2gain`
and `mvst_hinfnorm`.

```matlab
g  = mvst_l2gain_dt(0.5,1,1,0);                              % 1/(1-0.5)
gm = mvst_l2gain_dt_mjls({0.5,0.4},1,{1,1},0,[0.9 0.1;0.2 0.8]);
fprintf('dt=%.4f  dt-mjls=%.4f\n',g,gm);
```
```
dt=2.0000  dt-mjls=1.9417
```

The Markov jump calculation tests at most 5,000 Riccati iterations
per level by default. Early termination and bisection tolerances
preclude interpreting `gam` as a rigorous lower bound. If requested,
`S` contains the last mode matrices from a separate test at
$1.001$ times `gam`, or is empty if that test fails. Check the
storage inequalities before using these matrices as a certificate.
A warning that no feasible level was found invalidates the estimate.


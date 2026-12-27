# 11. Further performance measures

[Manual index](index.md) | Prev: [Positive systems](10-positive-systems.md) | Next: [API reference](13-api-reference.md)

The function `mvst_perf` (method `S.perf`) computes induced gains
and measures based on the controllability Gramian. The routine
`mvst_perf_dwell` computes bounds under dwell-time conditions.

## The performance measures

### Signal norms

For a measurable deterministic signal $s$, the squared energy norm
and the peak norm are
$$
\|s\|_{L_2}^2=\int_0^\infty\|s(t)\|^2\mathrm{d}t,
\qquad
\|s\|_{L_\infty}=\operatorname*{\text{ess sup}}_{t\ge0}\|s(t)\|.
$$
For discrete signals use the sum and the supremum over the jump
indices. For a hybrid signal add the two squared energy norms
and take the larger of the two peak norms. For a stochastic signal
the squared mean-square energy norm is the expectation of the
squared energy norm.

### The Gramian

For a Hurwitz matrix $A$ and in the absence of jumps, the
controllability Gramian $\Pi$ satisfies
$$
A\Pi+\Pi A^\top+B_wB_w^\top=0.
$$
For a constant dwell-time $\bar T$, assume that $Je^{A\bar T}$ is Schur stable.
The periodic Gramian satisfies
$$
\begin{aligned}
\Pi(\tau)&=e^{A\tau}\Pi_0e^{A^\top\tau}
+\int_0^\tau e^{As}B_wB_w^\top e^{A^\top s}ds,\qquad 0\le\tau<\bar T,\\
\Pi_0&=J\Pi(\bar T^-)J^\top .
\end{aligned}
$$
The output covariances on flows and immediately before a jump are given by
$$
S(\tau)=C\Pi(\tau)C^\top,\qquad S_d=C_d\Pi(\bar T^-)C_d^\top .
$$
For the named measures `peak`, `e2p` and `h2`, specify the jump output
matrix as `Cd` or `CJ` in the system or the options. With
`mvst.System.impulsive`, use `CJ`. Omitting the matrix amounts to taking
$C_d=0$. The older call with a structure as second argument requires
a zero jump output.

### The measures, defined

The field `res.gamma` gives the numerical level. The next two
formulas use continuous-time signals with zero initial state
and finite nonzero input energy. For stochastic inputs and outputs
use the mean-square norms defined above.

The **mean-square L2 gain** `'l2'` is the worst-case energy amplification (the
$H_\infty$-type gain), delegated to `mvst_l2gain`:

$$
\gamma_{L_2} = \sup_{w \ne 0} \frac{\|z\|_{L_2}}{\|w\|_{L_2}} .
$$

The **trace gain** `'tracegain'` is its square,

$$
\gamma_{\mathrm{tr}} = \gamma_{L_2}^2
= \sup_{w \ne 0} \frac{\|z\|_{L_2}^2}{\|w\|_{L_2}^2} .
$$

The **energy-to-peak gain** `e2p` of the deterministic system is the
supremum of the output magnitudes on flows and at jumps for inputs of unit energy
and zero initial state. Its square is the **peak gain** `peak`.
For the periodic system, we have
$$
\gamma_{\mathrm{e2p}}^2=\gamma_{\mathrm{peak}}=
\max\left\{\sup_{0\le\tau<\bar T}\lambda_{\max}(S(\tau)),
\lambda_{\max}(S_d)\right\}.
$$
The **$H_2$ cost** `h2` is the square root of the mean output power
under a unit-intensity input on flows. Hence,
$$
\gamma_{H_2}^2=\frac{1}{\bar T}\left(
\int_0^{\bar T}\mathrm{tr}(S(\tau))d\tau+\mathrm{tr}(S_d)\right).
$$
In the absence of jumps, the squared energy-to-peak gain and squared $H_2$ cost reduce to the
largest eigenvalue and the trace of $C\Pi C^\top$, respectively.


```matlab
S = mvst.System.ct([-1 0.5; 0 -2], zeros(2,0), 'Bw', [1;0], 'C', [1 0]);
fprintf('h2 = %.6f\n', S.perf('h2').gamma);
fprintf('e2p = %.6f\n', S.perf('e2p').gamma);
fprintf('peak = %.6f\n', S.perf('peak').gamma);
```
```
h2 = 0.707107
e2p = 0.707107
peak = 0.500000
```

For a jump-free system, `h2` and `e2p` coincide if and only if
the output covariance has rank at most one, as in this example.
For periodic systems, even a scalar output can have different
mean and peak powers.

### Coverage matrix

In the impulsive/sd column, `l2` and `tracegain` refer to a flow input
and sampled output without resets. The other entries refer to the
periodic system above. For `l2` and `tracegain` the switched case
uses the dwell-time bound and the Markov jump and Poisson calculations
use finite-horizon shooting. Squaring a numerical estimate gives
an estimate of the trace gain.

| measure | ct | mjls | switched | impulsive/sd | poisson |
|---|---|---|---|---|---|
| `l2` | yes | yes | yes | yes | yes |
| `tracegain` | yes | yes | yes | yes | yes |
| `e2p` | yes | no | no | yes | no |
| `peak` | yes | no | no | yes | no |
| `h2` | yes | no | no | yes | no |

For a fixed period, `H2sq` includes the flow integral computed by
matrix exponentiation and the pre-jump contribution. The fields
`e2psq` and `p2psq` bound the peak eigenvalue and peak trace,
respectively. The computation bounds the interpolation error between
flow samples. The lower bounds `e2psqLower` and `p2psqLower` use
the sampled values. Both bounds include the jump output.
The flag `peakConverged` indicates whether both relative gaps
are at most $10^{-8}$, up to roundoff. The arrays `tau`, `power`
and `lambda` describe the flow alone.

The Gramian and dwell-time calculations for `peak`, `e2p`, `h2`,
`p2p` and `peakfull` require a single deterministic mode, no Poisson
jumps, no jump inputs and no direct feedthrough. Nonzero `Ac`,
`Dwc`, `Dw`, `F`, `Bd` and `DJ` are unsupported.

## Dwell-time and peak-to-peak measures

### `mvst_perf_dwell`

For `peak`, `e2p` and `h2`, set `opts.dwell` to `'min'` or `'range'`,
specify `Tmin` and, in the range case, `Tmax`. The field `deg` sets
the degree of the polynomial certificate. The jump output is tested
at the minimum dwell-time with a frozen certificate thereafter, or
at every admissible length in the range case. The $H_2$ calculation
integrates the polynomial coefficients and imposes the budget for
each such length.

The following calculations use SOSTOOLS with SeDuMi. The results are
numerical estimates rounded to four decimal places. The recovered timer inequalities are checked
on the interval with an absolute tolerance of $10^{-6}$ after normalizing
the input and output matrices.

```matlab
s = struct('A',[-0.2 1;-1 -0.2],'Bw',[0.5;0.3],'C',[1 0],'J',0.6*eye(2));
r = mvst_perf(s,'h2',struct('dwell','min','Tmin',1,'deg',4));
fprintf('h2 = %.4f\n',r.gamma);
```
```
h2 = 0.7105
```

The same system under the deterministic peak-to-peak measure:

```matlab
r = mvst_perf(s,'p2p',struct('dwell','min','Tmin',1,'deg',4));
fprintf('p2p = %.4f\n',r.gamma);
```
```
p2p = 2.1523
```

The measure `p2p` bounds the deterministic output peak for inputs
of peak norm at most one, starting from rest. The full-block
calculation `peakfull` uses the squared output level. For a
certificate matrix $P$, the respective flow output tests are
$$
C^\top C\preceq\gamma^2 P,\qquad C^\top C\preceq\gamma P.
$$
Both searches use a grid of decay parameters and refine the flow
rate locally. The fields `lambda` and `nu` give the selected values.
For `p2p`, set `opts.timer = true` to try a timer-dependent
certificate starting from a constant one. An infinite result
means that the search found no finite bound.

In this example `gammaLB` is empty because the system has resets.
For a stable continuous-time system without jumps, the lower bounds
returned in `gammaLB` for `p2p` and `peakfull` are, respectively,
$$
\sigma_{\max}(CA^{-1}B_w)\quad\text{and}\quad
\sigma_{\max}(CA^{-1}B_w)^2,
$$
where $\sigma_{\max}$ denotes the largest singular value.

## Worked case study: a performance sweep

We take a lightly damped second-order mode (a resonant flexible mode) with
natural frequency $\omega_0 = 1$ and damping ratio $\zeta = 0.15$,

$$
A = \begin{bmatrix} 0 & 1 \\ -\omega_0^2 & -2\zeta\omega_0 \end{bmatrix},
\qquad B_w = \begin{bmatrix} 0 \\ 1 \end{bmatrix},
\qquad C = \begin{bmatrix} 1 & 0 \end{bmatrix},
$$

with the disturbance entering the velocity channel, measure its performance, and
sweep the damping.

**Step 1. Measure the performance.**

```matlab
w0 = 1.0; zeta = 0.15;
A = [0 1; -w0^2 -2*zeta*w0]; Bw = [0;1]; C = [1 0];
S = mvst.System.ct(A, zeros(2,0), 'Bw', Bw, 'C', C);
fprintf('h2   = %.6f\n', S.perf('h2').gamma);
fprintf('e2p  = %.6f\n', S.perf('e2p').gamma);
fprintf('peak = %.6f\n', S.perf('peak').gamma);
fprintf('l2   = %.6f\n', S.perf('l2').gamma);
```
```
h2   = 1.290994
e2p  = 1.290994
peak = 1.666667
l2   = 3.371521
```

**Step 2. Sweep the damping ratio.** Reducing $\zeta$ sharpens
the resonance. We compare the energy gain with the $H_2$ cost
and the energy-to-peak gain.

```matlab
fprintf('%6s %10s %10s %10s\n','zeta','h2','e2p','l2');
for z = [0.10 0.15 0.25 0.40 0.70]
    Az = [0 1; -w0^2 -2*z*w0];
    Sz = mvst.System.ct(Az, zeros(2,0), 'Bw', Bw, 'C', C);
    fprintf('%6.2f %10.6f %10.6f %10.6f\n', z, ...
            Sz.perf('h2').gamma, Sz.perf('e2p').gamma, Sz.perf('l2').gamma);
end
```
```
  zeta         h2        e2p         l2
  0.10   1.581139   1.581139   5.025208
  0.15   1.290994   1.290994   3.371521
  0.25   1.000000   1.000000   2.065613
  0.40   0.790569   0.790569   1.363892
  0.70   0.597614   0.597614   1.000245
```

The $H_2$ cost and energy-to-peak gain coincide because the system
has a scalar output and no jumps. As $\zeta$ decreases from $0.7$
to $0.1$, the induced $L_2$-gain increases by a factor of about
five, compared with about $2.65$ for the other two measures.

The calculations in this case study use base MATLAB. The timer
inequalities use SOSTOOLS with a supported solver. The optional
YALMIP formulation applies to the constant peak bounds.

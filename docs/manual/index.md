# Matrix-Valued Systems Toolbox (MVST) user manual

Version 1.0.0-rc2

The Matrix-Valued Systems Toolbox (MVST) provides MATLAB routines for
the analysis and control of linear matrix-valued dynamical systems.
This manual describes the model conventions and numerical methods.
The examples illustrate the construction of a system, the choice of a
solver and the interpretation of the results.

The examples use MATLAB R2025a. See the README for the limitations of
this release candidate, in particular for games, gains and optimal control.

## What the toolbox is

The toolbox covers continuous-time and discrete-time systems,
diffusions, Markov jump systems, impulsive and sampled-data systems,
Poisson resets and switched systems. The available methods depend on the class.

- Closed-form, Riccati and spectral methods: stability,
  stabilization, L2-gain, games, optimal control over three horizons,
  covariance steering, and further performance measures;
- **sum-of-squares (SOS)** relaxations for the dwell-time-constrained problems
  (stability, stabilization, dissipativity analysis and synthesis, games,
  optimal control, output feedback), which need an SDP backend (or the `nosdp` option, see [Getting started](01-getting-started.md));
- **copositive linear programs** for linear positive systems, which need the
  Optimization Toolbox.

The main interface is the `+mvst` package (`mvst.System`,
`mvst.Options`, `mvst.solvercheck`). Additional routines are available as
`mvst_*` functions in `lib/`.

## Mathematical foundation in one page

Consider the linear stochastic differential equation
$$
\mathrm{d}x=A_0x\mathrm{d}t+\sum_{l=1}^q A_l x\mathrm{d}W_l
$$
with constant matrices, independent standard Brownian motions and a
square-integrable initial state independent of the driving processes.
The second moment $X=\mathbb{E}[xx^*]$ is positive semidefinite and satisfies
$$
\dot X=A_0X+XA_0^*+\sum_{l=1}^q A_l X A_l^*.
$$
It equals the covariance when the mean is zero. In either case,
$\mathbb{E}\|x\|^2=\operatorname{tr}(X)$. An instantaneous change
$x^+=Jx^-$ gives $X^+=JX^-J^*$. Hence both the flow and the reset are
linear in $X$. This observation allows one to study mean-square
stability using the spectrum of a linear operator on matrices.
The real-valued examples use the space of symmetric matrices.

## Manual map

| Chapter | Title | Topic |
|---|---|--- |
| 01 | [Getting started](01-getting-started.md) | installation and solver requirements, `mvst_setup`, solver checks, the `nosdp` option, tests |
| 02 | [Systems](02-systems.md) | building models: the `mvst.System` factories, options, error identifiers |
| 03 | [Stability](03-stability.md) | exact analysis and dwell-time SOS |
| 04 | [Stabilization](04-stabilization.md) | Riccati and SOS synthesis |
| 05 | [Optimal control](05-optimal-control.md) | finite / infinite / average horizons and the SOS layer |
| 06 | [Steering](06-steering.md) | finite-time covariance steering |
| 07 | [Dissipativity](07-dissipativity.md) | L2-gain, passivity, dissipativity SOS |
| 08 | [Games](08-games.md) | H-infinity game level, game SOS |
| 09 | [Dissipative synthesis](09-dissipative-synthesis.md) | dissipative state-feedback SOS |
| 10 | [Positive systems](10-positive-systems.md) | the copositive-LP family |
| 11 | [Further performance measures](11-performance.md) | H2, energy-to-peak, peak, peak-to-peak, dwell-time tubes |
| 12 | [API reference](13-api-reference.md) | functions, outputs and diagnostics |

## Conventions used in this manual

- **Object first.** Examples build models with `mvst.System.<factory>(...)` and
  call the one-line methods (`S.stability()`, `S.l2gain()`, and so on). The
  underlying `mvst_*` engines are described in
  the [API reference](13-api-reference.md).
- The SOS routines require SOSTOOLS and a solver. See the installation
  instructions for the available solvers and the `nosdp` option.
- The examples omit most solver diagnostics. Inspect the solver status
  before using a gain or a certificate.

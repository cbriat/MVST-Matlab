# Matrix-Valued Systems Toolbox (MVST): companion solver library

The Matrix-Valued Systems Toolbox (MVST) is the companion MATLAB toolbox for the monograph **_Linear Hermitian
Matrix-Valued Dynamical Systems_** by Corentin Briat. It is a reusable solver
library for the analysis and synthesis of linear matrix-valued (impulsive and
stochastic) dynamical systems, with routines for the following problems.

- **stability and stabilization** (exact mean-square analysis, state-feedback
  synthesis, dwell-time-constrained design),
- **linear-cost optimal control** over the three horizons (finite, infinite,
  long-term average),
- **finite-time optimal steering** of the state covariance,
- **dissipativity** (supply rates, KYP, L2 gain) and **dissipativity-based
  synthesis**,
- **zero-sum differential games** (H-infinity level),
- **further performance measures** (H2, energy-to-peak, peak-to-peak),
- **linear positive systems** (copositive-LP analysis and synthesis),
- **higher-order systems**.

- **routed H-infinity norm and passivity** (`S.hinfnorm()`, `S.passivity()`):
  result structures with certificates and indices, imaginary-axis
  Hamiltonian tests for CT and DT LTI systems, the DT and DT-MJLS classes, a
  converged (adaptive) sampled-data gain, and the book's single input-strict
  passivity index convention (supply `He(w'z) - nu|w|^2`),
- **no SDP solver required for the SOS engines**: `mvst.Options('solver','nosdp')`
  solves the SOS programs through SOSNOSDP (see Requirements; only the legacy
  `opts.engine = 'yalmip'` paths still need an SDP solver).

The system classes handled are the continuous-time diffusion, the Markov-jump
linear system (MJLS), the sampled-data / impulsive system, the Poissonian-jump
diffusion, and the dwell-time switched system.

The main interface is the `+mvst` package (`mvst.System`,
`mvst.Options`, `mvst.solvercheck`); every legacy engine remains available as a
`mvst_*` function in `lib/`.

## Scope of the current release candidate

The stability test for switched systems uses a prescribed periodic sequence.
For a minimum dwell-time, use `mvst_stab_sos_modes` with `type` set to
`switched`. An infeasible polynomial test does not prove instability.

For constant continuous-time games, `mvst_game_gamma` checks the
algebraic Riccati equation and stability. For sampled-data games, supply
`Tbar` or `Tp`. The control is held between samples. The manual gives
the assumptions and numerical checks for each case. A finite-horizon
shooting calculation alone cannot certify an infinite-horizon gain.

For the periodic measures `peak`, `e2p` and `h2`, `mvst_perf` includes
the output `Cd` (or `CJ`) immediately before the reset. The squared
`h2` cost is the mean power including the jump contribution. For peak
values, check `peakConverged` and the lower and upper bounds.
These calculations require a single deterministic mode with no jump
input or direct feedthrough. See [Further performance measures](docs/manual/11-performance.md).

The continuous-time Riccati solvers include Poisson state resets.
They require a positive definite input block. An incomplete integration
or an unverified stabilizing solution raises an error. With several
closed Markov classes, `ocaverage` uses the initial mode probabilities
to compute the expected average rate.

For deterministic continuous-time gains, the Hamiltonian test requires
a Hurwitz drift. For positive systems with timer-dependent feedback,
check `res.feas` and `res.info.certified`. The gain inequalities alone
need not imply exponential stability.

For static continuous-time gain synthesis, `mvst_pos_stabilize` requires
zero control feedthrough (`Dc`). For the disturbance feedthrough, the
routine uses the first nonempty field in the list `Fc`, `F`, `Dw` for
L-infinity state feedback and in the list `Fz`, `Dw` for L1 output
injection. The default is the zero matrix.

For [dissipative state-feedback synthesis](docs/manual/09-dissipative-synthesis.md),
pass a single mode to `mvst_dissyn_sos` or use `S.dissyn`.
Check `res.feas` before using the gains. A failed trial gives no
controller. The timer checks are numerical and use a finite grid.
The fields `Bwc` and `Dwc` specify the same disturbance diffusion
and must agree if both are supplied.

## Documentation

The [user manual](docs/manual/index.md) contains worked examples. A PDF of
the same manual is at [`docs/latex/mvst_manual.pdf`](docs/latex/mvst_manual.pdf).

## Quick start

Start MATLAB in the folder containing `mvst_setup.m`. Run the following
command once per session to add the toolbox and check the available solvers.

```matlab
mvst_setup
```

The example below uses base MATLAB. Before using SeDuMi for the first time, run `install_sedumi` in `thirdparty/sedumi/`
and return to the toolbox folder. A compiler is required if MATLAB
binaries for the current platform are absent.

`mvst_setup` accepts `'examples', true` to also add `examples/`, and
`'quiet', true` to skip the doctor report. The toolbox version is available as
`mvst.version`.

Then build a continuous-time system and compute its L2 gain and stability:

```matlab
A = [-1 0.5; 0 -2];
S = mvst.System.ct(A, zeros(2,0), 'Bw', [1;0], 'C', [1 0]);  % dx = A x + Bw w, z = C x
gain = S.l2gain();
g = gain.gamma;
stability = S.stability();
ok = stability.stable;
fprintf('L2 gain = %.4f, stable = %d\n', g, ok);   % -> L2 gain = 1.0000, stable = 1

h = S.hinfnorm();           % uniform struct: gamma, certificate, class, method, diagnostics
P = mvst.System.ct([0 1;-1 -1], zeros(2,0), 'Bw', [0;1], 'C', [1 0], 'Dw', 0.5);
p = P.passivity();          % exact test: p.passive, p.nu_isp, p.rho_osp, p.method
```

The main analysis and synthesis routines are exposed as one-line methods of
`mvst.System` (`l2gain`, `steer`, `gamegamma`, `ocfinite`, `ocinfinite`,
`ocaverage`, `stability`, `stabilize`, `dissyn`, `pos`, `perf`, `hinfnorm`,
`passivity`, `kyp`, `dissipativity`), each delegating to the matching backend
of the resolved system class; every `opts` argument takes a plain struct or an
`mvst.Options`. `S.dissipativity(supply)` takes `'l2gain'`, `'passivity'` or the
quadratic supply `struct('type','qsr','Q',Q,'S',S,'R',R)`, meaning
`[z;w]'*[Q S;S' R]*[z;w]`. The remaining engines (the SOS programs `mvst_*_sos`, the game variants,
dwell-time and positive-systems backends, ...) are called directly as `mvst_*`
functions; `Contents.m` (`help` on the toolbox folder) lists all of them.

## Requirements

- **MATLAB R2020a or later.** The code uses `arguments` validation blocks
  (R2019b) and `exportgraphics` (R2020a, figure export in `mvst_savepdf`). It is
  developed and tested on **R2025a**; older releases are not tested. GNU Octave
  is **not** supported (the `arguments` blocks and the `+mvst` classes are
  MATLAB-only).
- **Base MATLAB** suffices for the Riccati-based core: stability, optimal
  control, covariance steering, games, and the L2 gain.
- **Optimization Toolbox**: the positive-systems copositive linear programs
  (`mvst_pos_*`, via `linprog`).
- **SOSTOOLS and an SDP solver**: the sum-of-squares engines (`mvst_*_sos`,
  dissipativity, games, stabilization, and optimal control by SOS). SeDuMi is
  the default backend; SDPT3 and MOSEK are alternatives, selected through
  `mvst.Options('solver', ...)`.
- **YALMIP** (optional, not bundled): needed only by the legacy `opts.engine = 'yalmip'`
  paths. The LMIs of `mvst_kyp`, `mvst_pos_ms`, `mvst_stab_delay` and the decay-rate
  branch of `mvst_perf_dwell` are SOSTOOLS programs by default (`opts.engine = 'sostools'`,
  every backend including `'nosdp'`); their former YALMIP formulation remains available
  for one release as `opts.engine = 'yalmip'` and fails with `mvst:opts:yalmipMissing` when
  YALMIP is not installed. Install it yourself (https://yalmip.github.io/); `mvst_setup`
  and `mvst.solvercheck` detect an installation already on the path and report it as optional.
- **sosnosdp** (optional): required for `mvst.Options('solver','nosdp')`, which
  solves the SOS programs (the `mvst_*_sos` engines, `mvst_stabz_sd_range`, `mvst_kyp`,
  `mvst_isp_margin_ct`, `mvst_stab_delay`, `mvst_pos_ms`, and the timer-varying and decay-rate
  branches of `mvst_perf_dwell`) without any SDP solver, see https://github.com/cbriat/sosnosdp. SOSTOOLS is
  still needed; the legacy YALMIP engines reject `'nosdp'`
  (`mvst:opts:nosdpYalmip`).

  Limits of `'nosdp'` (a different algorithm, not an interior-point SDP solver):
  accuracy is lower (bisected gains agree with SeDuMi to about 1e-3 to 1e-2 relative),
  quantities recovered from a non-unique optimum (for example the synthesis gains of
  `mvst_stabz_sd_range`) can differ from the SeDuMi ones by a few percent, programs with
  large Gram blocks are much slower (the SDP-range synthesis suite takes minutes instead
  of seconds), and SOSNOSDP's certification step may print benign
  `Matrix is close to singular or badly scaled` warnings near the feasibility boundary
  (the certificate is verified by explicit Gram-matrix residual and eigenvalue tests, so
  the warning does not affect soundness). If SOSNOSDP reports `uncertified_optimal`,
  `mvst_pos_stabilize_sos` sets `info.certified = false` and issues
  the warning `mvst:uncertified`. In `mvst_dissyn_sos`, a solver
  status of `numerr = 2` causes the routine to reject the trial.

The Lyapunov equations in `mvst_perf` and `mvst_kyp` use base MATLAB
(`sylvester` or a Kronecker solve).

The following examples require additional MATLAB toolboxes.

- Control System Toolbox supplies `place` for `ex_stab_sd_sos`,
  `ex_stab_rates_combined` and `ex_stabz_sd_sos`. The example
  `ex_high_lift` uses `dlyap` and `ex_high_transient` uses both
  `lyap` and `dlyap`.
- Statistics and Machine Learning Toolbox supplies `poissrnd` for
  `ex_stabz_levy`.
- Optimization Toolbox supplies `linprog` for `ex_cones_invariance`.

### Bundled third-party solvers

SOSTOOLS, SeDuMi, SDPT3, and sosnosdp are shipped in `thirdparty/`,
each in its own subfolder `thirdparty/<solver>/`, together with its own license file. `mvst_setup` adds
the available components to the path. To use a newer version
or your own installation, replace or delete the subfolder: `mvst_setup` and
`mvst.solvercheck` discover what is available. The component list, versions,
and licenses are in [`THIRD-PARTY.md`](THIRD-PARTY.md) and
[`thirdparty/VERSIONS.md`](thirdparty/VERSIONS.md). SDPT3 ships without compiled
MEX files: run `install_sdpt3` once (from `thirdparty/sdpt3/`) before selecting it.
SeDuMi requires platform-specific MEX files. Run `install_sedumi` once in
`thirdparty/sedumi/` before using SeDuMi. Git excludes these binaries.
`mvst.solvercheck` prints this hint when a solver is found but does not solve.

YALMIP is not bundled. If you use it (legacy engine paths), please cite it (J. Löfberg, "YALMIP: A toolbox for modeling
and optimization in MATLAB", CACSD 2004), as its license requests.

- **Solver doctor.** Run `mvst.solvercheck` at any time to see which backends
  resolve and actually solve a trivial SDP:

  ```matlab
  mvst.solvercheck
  ```

## Layout

| Path              | Contents                                                        |
|-------------------|-----------------------------------------------------------------|
| `+mvst/`          | Release package: `System`, `Options`, `solvercheck`.            |
| `lib/`            | Reusable engine layer, the `mvst_*` functions (Riccati, SOS, positive-systems, simulation). |
| `bookutil/`       | Figure style, PDF export, and table helpers used by the examples. |
| `thirdparty/`     | Bundled upstream solver snapshots (see `THIRD-PARTY.md`).       |
| `docs/`           | User manual (Markdown and typeset PDF).                         |
| `examples/`       | Example systems and figure scripts (one per book example).      |
| `tests/`          | Unit-test suites (the release battery). |
| `mvst_setup.m`    | Path setup + solver doctor (top level).                         |

## Figure output

When an example script is run, vector PDFs (white background, black text, so exports are correct even in dark
mode) are written to `figures/` under the current folder (or to the folder named
by the environment variable `MVST_FIGDIR`, see `mvst_figdir`), and the LaTeX data
macros the book `\input`s are written to its `data/` subfolder. The requirements for the optimization examples are listed above.

## Testing

Run the tests from the folder containing `mvst_setup.m` after installing
the required solvers.

```matlab
mvst_setup('examples',true)
run_all_tests
```

The equivalent shell command is

```
matlab -batch "mvst_setup('examples',true); run_all_tests"
```

The runner discovers all `matlab.unittest` suites. A failed test gives a
nonzero exit code. The summary lists skipped tests separately. Four
comparisons require YALMIP. Two require reference data from the book.
To check synthesis and single-mode imports after setup, use
`runtests({'tdissynfailure','tsystem'})`.
For the tests on resets and dwell-time conditions, use
`runtests('tstabilityresets')` after setup.

## License

MIT (see [`LICENSE`](LICENSE)). The bundled solvers in `thirdparty/` carry
their own licenses (SOSTOOLS GPLv3, SeDuMi GPLv2, SDPT3
GPLv2, sosnosdp MIT); the distribution is an aggregate of separately licensed
components, listed in [`THIRD-PARTY.md`](THIRD-PARTY.md).

## Citation

See [`CITATION.cff`](CITATION.cff). Release history: [`CHANGELOG.md`](CHANGELOG.md).

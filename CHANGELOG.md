# Changelog

All notable changes to the Matrix-Valued Systems Toolbox (MVST) are documented
here. The project follows [Semantic Versioning](https://semver.org/).

## Unreleased

- The `peak`, `e2p` and `h2` calculations include the pre-jump output.
  The dwell-time routines check recovered inequalities and impose the
  integral budget for each admissible length. The static lower bounds for
  `p2p` and `peakfull` require a stable jump-free system. These five measures
  reject unsupported jump inputs. The tests in `tperfverification`
  cover the periodic and dwell-time calculations and system conversions.

- The continuous-time optimal control solvers include Poisson state
  resets, test the input block and check the integration endpoint.
  Infinite-horizon calculations verify closed-loop second-moment stability.
- `mvst_solve_average` uses absorption probabilities when the Markov
  chain has several closed classes.
- The deterministic continuous-time gain search scales the Hamiltonian
  and requires a successful upper-bound test before bisection.
- Static continuous-time gain synthesis for positive systems accepts
  `Dw` for disturbance feedthrough and rejects nonzero `Dc`.
- Timer-dependent positive synthesis enforces entrywise output positivity,
  distinguishes disturbance and control dimensions and checks solver status.
- Switched positive systems use the switch inequality appropriate to
  each norm. The gain routines include direct feedthrough in every mode.
- The Poisson gain calculation includes disturbance diffusion even when
  there is no state diffusion.
- Sampled-data games use held controls. Constant continuous-time games
  use the stabilizing algebraic Riccati solution. Time-varying continuous-time
  results refer to the specified finite horizon.
- Periodic covariance calculations check stability, integrate the output
  variance and bound the peak between samples.
- Both discrete-time passivity methods check the storage in the original
  discrete-time inequality after the bilinear transformation.
- `mvst_stability` includes every scheduled reset channel and retains
  spontaneous jumps in the flow between resets.
- Sampled-data stabilization uses the state reset and the cross weight.
  Check `res.info.converged` for the Riccati iteration and
  `res.check.stable` for the closed loop.
- The switched minimum dwell-time test imposes the flow inequality with
  zero timer derivative after the minimum dwell-time. The positive-system
  test for a maximum dwell-time uses the transition between pre-jump states.
- Added `tstabilityresets` and updated the installation and testing instructions.

- The continuous-time, Markov jump, switched and Poisson steering solvers
  check the input block and recompute the final gap. Both integrations
  restart at each switch. The object interface uses the specified resets
  and Poisson rates. Steering excludes additive forcing. The examples use
  zero additive forcing independently of the average-cost examples.
- For minimum dwell-time, `mvst_dissyn_sos` evaluates the storage matrix
  and the feedback gain at the minimum dwell-time for all later times.

- Sampled-data covariance steering now checks positive definiteness of the
  input block at every sample for constant and time-varying drifts. It
  rejects incomplete integrations and reports failure if the final
  covariance misses the requested tolerance. The result includes the
  smallest eigenvalue at each sample in `res.pivots`.
- `mvst.System.sampled(...).steer(...)` now uses the sampled-data equations.
  The Newton solver can use a one-sided difference near the boundary of
  the admissible multipliers.

## 1.0.0-rc1 (2026-10-27)

First release candidate. Companion toolbox of the monograph *Linear Hermitian
Matrix-Valued Dynamical Systems* by Corentin Briat.

- Library of `mvst_*` engines in `lib/` for the analysis and synthesis of linear
  matrix-valued (impulsive and stochastic) dynamical systems: exact
  mean-square stability and stabilization, linear-cost optimal control (finite,
  infinite, and long-term average horizons), finite-time covariance steering,
  dissipativity (supply rates, KYP, L2 gain) and dissipativity-based
  synthesis, zero-sum and Nash games, further performance measures (H2,
  energy-to-peak, peak-to-peak), and linear positive systems.
- Object interface in the `+mvst` package: `mvst.System` (factories `ct`,
  `mjls`, `sampled`, `poisson`, `switched`, `impulsive`), `mvst.Options`,
  `mvst.solvercheck`, and `mvst.version`.
- Sum-of-squares engines built on SOSTOOLS, solved through the single dispatcher
  `mvst_sossolve` by an SDP solver (SeDuMi by default, SDPT3, MOSEK) or without
  one by SOSNOSDP (`solver = 'nosdp'`). The constant-certificate LMIs of
  `mvst_pos_ms`, `mvst_stab_delay`, and `mvst_perf_dwell` are SOSTOOLS programs
  by default (`opts.engine = 'sostools'`; legacy `'yalmip'` kept for one release).
  `mvst_kyp` is ported the same way (primal SDPs, witness as the primal variable). YALMIP is no longer
  bundled: it is an optional external dependency of the legacy `engine = 'yalmip'` paths only.
  The SOS slack programs of `mvst_pos_ms` (dwell-time diagonal), `mvst_perf_dwell` (peak-to-peak timer
  feasibility) and `mvst_pos_stabilize` (pure stabilization) cap the maximized slack at 1 (by a monotonicity
  argument: scaling a feasible point by c>1 stays feasible, so the slack is unbounded without the cap), and `mvst_pos_stabilize` no longer reports a program the
  solver flagged infeasible as feasible.
- Routed H-infinity norm and passivity (`mvst_hinfnorm`, `mvst_passivity`, and
  the `mvst.System` methods `hinfnorm`, `passivity`, `kyp`, `dissipativity`),
  exact discrete-time gains (`mvst_l2gain_dt`, `mvst_l2gain_dt_mjls`), and the
  general quadratic supply `struct('type','qsr','Q',Q,'S',S,'R',R)`
  (`mvst_qsr_supply`). The passivity index follows the book's convention
  (supply `He(w'z) - nu|w|^2`) in every routine; `mvst_passivity_ct` formerly
  returned `nu/2`.
- Test battery in `tests/` (26 suites). The development tree also carries a
  golden-data regression harness tied to the book's figure data; it is not part
  of the release battery.
- Chaptered user manual in `docs/`.
- Estimation and data-driven routines are not part of this release.

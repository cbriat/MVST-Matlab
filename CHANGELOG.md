# Changelog

All notable changes to the Matrix-Valued Systems Toolbox (MVST) are documented
here. The project follows [Semantic Versioning](https://semver.org/).

## 1.0.0-rc2 (release candidate)

- Make installation instructions, examples and the user manual independent of the monograph.
- Distinguish an unsuccessful numerical test from a proof of infeasibility.
  Specify which routines return structures, scalar values or several outputs.
- Distinguish estimates of critical sampling periods from admissible periods.
  Report the spectral radius at the rounded values in the sampling examples.

- Correct the discrete optimal-control inequalities and the costs of
  the recovered controllers for single-mode and Markov systems.
  Pair a missing state diffusion with the supplied input diffusion.
  Reject inconsistent reset and noise channel counts.
  Use the transition matrix P for discrete-time coupling. On solver
  failure return empty gains and NaN costs. Compute cost.riccati
  from the optional coupled Riccati solution when requested and
  return NaN otherwise.
- Correct the discrete game inequalities. Check the original matrix
  inequalities before returning a gain. Use KJfun and Kffun when the
  reset gains depend on the timer.
- Evaluate the positive-system costate in physical time. Allow singular
  drift matrices in the finite and periodic calculations.
- Recover the dynamic output-feedback controller at the actual reset
  time for range dwell-time. Use AcJfun and CcJfun in this case.
  Freeze the controller after the minimum dwell-time.

- Preserve Bwc, Du, Jw, DJu and DJw when importing a single mode
  with mvst.System.fromstruct. Pass the object directly from S.dissyn
  to the solver. Reject conflicting data and multiple modes in
  mvst_dissyn_sos.
- Distinguish an inconclusive frequency test from a failed inequality
  in mvst_kyp. Update the examples and the synthesis, dissipativity
  and game chapters of the manual.

- Check solver status and solution availability before extracting a
  dissipative controller. Require an accepted upper trial for bisection.
  On failure return false feasibility, NaN levels and empty gains and
  certificates. Rescale the upper matrix bound in the timer programs.
  Check feasibility before using the example results.
- Check jump dissipation in the original state coordinates. Preserve
  disturbance diffusion specified by Bwc or Dwc, including channels
  with no state diffusion. Reject inconsistent aliases.

- Check both jump signs and require integration over the requested
  horizon in the Poisson game routines. Scale the state weights and
  report failure if no upper trial passes the numerical tests.
  The search returns the last rejected level and the convergence flag.

- Scale the held-input game Riccati iteration and check the periodic
  equation and the joint second moment before accepting a level.
  The result includes jointRadius and correction. A small state weight
  could previously cause false convergence and an underestimated gain.

- Preserve disturbance and output data in direct calls to mvst_diss_sos
  with one mode from mvst_system. Reject conflicting data and multiple
  modes. Keep unpaired Brownian channels and check reset dimensions.
- Check the sampled-output pivot within each numerical integration step
  in mvst_l2gain_sd_hybrid. Raise an error if the upper bound search fails.
- Check lossless drift equations in mvst_isp_margin_ct when the numerical
  solve fails and state diffusion is zero. For controllable systems the
  additional test also allows disturbance diffusion.

- Check the recovered stabilization inequalities in mvst_stabz_sos
  without allowing a negative eigenvalue in a nonstrict inequality.
  The discrete-time Markov jump design accounts for all modes.
- Evaluate scheduled and spontaneous jump gains at the elapsed time
  using res.KJfun and res.Kffun. The corresponding matrix is empty
  when the gain may vary. This also applies to the scheduled design
  in mvst_stabz_sd_range, which checks the recovered inequalities
  over the sampling interval. Both SOS routines require nonnegative
  flow rates and jump factors in (0,1].
- Evaluate the jump cost in mvst_oc_dwell with the returned gain
  to avoid subtracting two large quadratic forms.

- The `peak`, `e2p` and `h2` calculations include the pre-jump output.
  The dwell-time routines check recovered inequalities and impose the
  integral budget for each admissible length. The static lower bounds for
  `p2p` and `peakfull` require a stable jump-free system. These five measures
  reject unsupported jump inputs. The tests in `tperfverification`
  cover the periodic and dwell-time calculations and system conversions.

- `mvst_oc_dwell` checks the sensitivity of the fixed point and
  evaluates the returned gains over repeated intervals of minimum
  length. Check `res.feas` before using the result. The new field
  `res.status` distinguishes a numerical violation from an
  inconclusive test. In both cases the two cost estimates are empty.

- `mvst_oc_dwell` evaluates timer-dependent data during integration and
  gain recovery. Range dwell-time averages use the mean interval under
  the specified density and allow a single fixed period.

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

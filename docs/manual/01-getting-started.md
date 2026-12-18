# 1. Getting started

[Manual index](index.md) | Next: [Systems](02-systems.md)

## Installation

Start MATLAB in the folder containing `mvst_setup.m`. The toolbox
includes SOSTOOLS, SeDuMi, SDPT3 and SOSNOSDP in `thirdparty/`.
Run the following command once per session.

```matlab
mvst_setup
```

`mvst_setup` puts the following on the path:

- the folder containing `+mvst`;
- the engine layer `lib/`;
- the plotting and export helpers `bookutil/` (figure style, PDF export);
- the test battery `tests/`;
- every bundled solver folder found under `thirdparty/`
  (`sostools`, `sedumi`, `sdpt3`, `sosnosdp`).

It then runs the solver doctor (next section). The setup prints one line per
solver, for example:

```
MVST companion library added to the path.
  root : .../MVST-Matlab
  lib  : .../MVST-Matlab/lib
  sostools : added from .../MVST-Matlab/thirdparty/sostools
  sedumi   : added from .../MVST-Matlab/thirdparty/sedumi
  sdpt3    : added from .../MVST-Matlab/thirdparty/sdpt3
  sosnosdp : added from .../MVST-Matlab/thirdparty/sosnosdp
```

Options:

- `mvst_setup('examples', true)` also adds `examples/` to the path;
- `mvst_setup('quiet', true)` skips the doctor report (path only);
- `mvst_setup('thirdparty', false)` does not add the bundled solvers, so that
  your own installations are used.

### Using your own solver installation

The bundled folders are independent and replaceable:

- A solver that is already on the MATLAB path (found through its entry point,
  for instance `sosprogram` or `sedumi`) is respected: `mvst_setup` prints
  `already on the path, bundled copy not added` and leaves the bundled copy out.
- A subfolder of `thirdparty/` can be deleted or replaced by a newer upstream
  snapshot; a missing subfolder is skipped silently.
- See the versions and licenses in `THIRD-PARTY.md` and
  `thirdparty/VERSIONS.md`.

### Compiling the SDP solvers once

SeDuMi and SDPT3 require platform-specific MEX files. The repository
excludes these files. Run each installation command once in the
solver's own folder:

```matlab
cd thirdparty/sedumi; install_sedumi
cd ../sdpt3;          install_sdpt3
cd ../..
```

The doctor prints a hint (`SDPT3 found but does not solve: run install_sdpt3
once`) whenever a solver is found but fails its probe. The exact engines never
need either solver.

### MATLAB version

The toolbox requires MATLAB R2020a or later. The examples were
tested under R2025a. Earlier releases have not been tested. GNU
Octave is unsupported. The Riccati-based routines for stability,
optimal control, steering, games and L2 gain use base MATLAB.
The Lyapunov equations in `mvst_perf` and `mvst_kyp` use
`sylvester` or a Kronecker solve.

The following examples require additional MATLAB toolboxes.

- Control System Toolbox supplies `place` for `ex_stab_sd_sos`,
  `ex_stab_rates_combined` and `ex_stabz_sd_sos`. The example
  `ex_high_lift` uses `dlyap` and `ex_high_transient` uses both
  `lyap` and `dlyap`.
- Statistics and Machine Learning Toolbox supplies `poissrnd` for
  `ex_stabz_levy`.
- Optimization Toolbox supplies `linprog` for `ex_cones_invariance`.

## The solver doctor

`mvst.solvercheck` detects and probes the SDP / SOS toolchain. It has six rows:
SeDuMi, SDPT3, MOSEK, SOSTOOLS, SOSNOSDP, and YALMIP (optional, not bundled). After `mvst_setup` on a
machine with the bundled solvers (SDPT3 not yet compiled) it reports:

```
MVST solver / SOS toolchain check
------------------------------------------------------------------------
  tool       found   solves   version      location
------------------------------------------------------------------------
  SeDuMi     yes     yes      1.3.7        .../thirdparty/sedumi/sedumi.m
  SDPT3      yes     no       4.0          .../thirdparty/sdpt3/sdpt3.m
  MOSEK      no      ?        -            (not on path)
  SOSTOOLS   yes     -        4.00         .../thirdparty/sostools/sosprogram.m
  SOSNOSDP   yes     -        0.1.0        .../thirdparty/sosnosdp/bridge/sossolve_nosdp.m
  YALMIP     no      -        -            (not on path; optional, legacy engines only)
------------------------------------------------------------------------
  4 of 6 tools detected; 1 SDP solver(s) verified to solve.
  hint: SDPT3 found but does not solve: run install_sdpt3 once (compiles its MEX files).
  solves column:  yes = trivial 2x2 SDP solved,  no = failed,
                  ? = not probed (no SOSTOOLS),  - = not an SDP solver.
```

The columns:

- **found**: whether the tool resolves on the MATLAB path.
- **solves**: whether a trivial 2x2 SDP was actually solved by that backend.
  The probe is a trivial SOSTOOLS program solved by that backend (YALMIP is not used). It is `?` when SOSTOOLS is absent, `yes`/`no` once probed,
  and `-` for the tools that are not themselves SDP solvers (SOSTOOLS, YALMIP,
  SOSNOSDP).
- **version** / **location**: what was found and where.

With `mvst_setup('thirdparty', false)` and nothing else on the path, all six
rows read `no`; the exact engines still work, only the SOS layer of the
Stability, Stabilization, Optimal Control, Dissipativity, and Game chapters
needs a backend.

## External solvers

The SOS layer requires **SOSTOOLS** (the SOS front end) and one backend,
selected through `mvst.Options('solver', ...)` or the `solver` field of a plain
options struct:

| `solver` | Backend | Needs |
|---|---|---|
| `'sedumi'` (default) | SeDuMi | bundled; run `install_sedumi` before first use |
| `'sdpt3'` | SDPT3 | bundled; run `install_sdpt3` once |
| `'mosek'` | MOSEK | your own MOSEK installation |
| `'nosdp'` | SOSNOSDP | bundled; no SDP solver at all |

The `'nosdp'` option solves the SOS programs with SOSNOSDP (no semidefinite
programming). It applies to the SOSTOOLS-based engines (`mvst_*_sos` and the
engines built on them), which reach the backend through the single dispatcher
`mvst_sossolve`. The constant-certificate LMIs of `mvst_pos_ms`,
`mvst_stab_delay`, and the decay-rate branch of `mvst_perf_dwell` are also
SOSTOOLS programs by default (`opts.engine = 'sostools'`), so they accept
`'nosdp'` too; their former **YALMIP** formulation is kept for one release as
`opts.engine = 'yalmip'` (cross-checks only; YALMIP is an optional external
dependency, not bundled, and the call fails with `mvst:opts:yalmipMissing` when it is
absent). `mvst_kyp` is a SOSTOOLS program by default as well. The
**Optimization Toolbox** (`linprog`) is required for the positive-systems
copositive LPs.

```matlab
sys   = struct('A0',[0 1;-1 0], 'J', 0.5*eye(2));     % example of the Stability chapter
dwell = struct('type','periodic','Tbar',0.5,'deg',4);
o = mvst.Options('solver', 'nosdp');       % no SDP solver involved
r = mvst_stab_sos(sys, dwell, o);          % same call, other backend
fprintf('feas=%d  slack=%.3e\n', r.feas, r.slack);
```
```
feas=1  slack=5.000e-01
```

If you request a backend that is not installed, the options normalizer refuses
with no silent fallback:

```matlab
mvst_opts(struct('solver','sdpt3'));       % with SDPT3 absent
```
```
mvst:opts:solverMissing : Requested solver 'sdpt3' is not on the MATLAB path
(probe 'sdpt3' failed).  Install it or choose another solver; no silent
fallback is performed.
```

YALMIP is not bundled. If you use it in published work (legacy engine paths), please cite it (J. Lofberg, "YALMIP: A
toolbox for modeling and optimization in MATLAB", CACSD 2004), as its license
requests.

## Running the test battery

One entry point runs every unit-test suite and prints a PASS / FAIL / SKIPPED
summary:

```matlab
mvst_setup('examples',true); run_all_tests
```

or from the shell:

```
matlab -batch "mvst_setup('examples',true); run_all_tests"
```

A failed test gives a nonzero exit code. Check the list of skipped tests.
Some comparisons require YALMIP or reference data from the book. A solver
that is on the path but lacks its MEX files can cause a failure. Run
`mvst.solvercheck` before the full suite.

The suites are auto-discovered `matlab.unittest` classes, so a new `t*.m`
`TestCase` is picked up without editing the harness. Individual suites run with
`runtests('tpos')` and so on.

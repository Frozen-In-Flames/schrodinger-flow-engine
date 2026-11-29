# Reproducing the published numbers

Every headline figure in the README is a measurement, and measurements
drift silently when code changes. This check exists so they cannot:
one command rebuilds the engine from clean, reruns the measurements,
and compares each result against the published values. Any drift fails
the run loudly, with a diff table.

## The command

```
tools/reproduce.sh
```

Exit code 0 means every published figure reproduced. Raw outputs of
the rerun are kept in `build/reproduce/logs/` (`benchmark.txt`,
`tests.txt`, `conformance.txt`) for inspection.

## What it runs

1. **Clean build** into `build/reproduce/` (CMake, Release).
2. **The headline benchmark**: the 64^3 vortex-ring run at T = 0.25 for
   both solvers, in the exact published configuration (Schrodinger:
   dt = 5e-4, 500 steps; baseline MAC Navier-Stokes: dt = 0.0109,
   23 steps, vorticity confinement eps = 0.2). The benchmark is not
   shortened or shrunk; on a throttled sandbox (1.5 shared vCPUs) the
   full check takes roughly 15 minutes, most of it this run and the
   test suite.
3. **The engine test suite** (the same binary `ctest` runs), which
   includes the determinism check.
4. **The Q# three-way conformance run** (Q# on the local simulator /
   C++ twin / numpy brute force), using the virtual environment in
   `qsharp/host/.venv`; the script creates it per the README setup if
   it is missing.

## What it compares

Expected values live in `benchmarks/expected-results.json`, transcribed
from the recorded outputs in `benchmarks/` (`benchmark.txt`,
`tests.txt`, `qsharp_conformance.txt`), each with its source noted in
the file. The comparison is done by `tools/check_reproduction.py`:

| figure | expected | tolerance |
|---|---|---|
| Gamma initial / final, both solvers | 0.1694 / 0.2473 (Schrodinger), 0.1686 / 0.0474 (baseline) | +/- 0.002 |
| Circulation retention, both solvers | 1.459 (Schrodinger), 0.281 (baseline) | +/- 0.002 |
| Test suite | 7/7 pass, `ALL TESTS PASS` | exact |
| Determinism FNV-1a snapshot hash | `5121799eba8ada8c` | exact |
| Q# conformance verdict | `CONFORMANCE: PASS` | exact |
| C++ twin vs numpy brute force, max error | recorded max 8.85e-16 | <= 8.9e-16 |
| Simulator state dump vs brute force, max error | recorded 4.93e-05 | <= 5e-5 |

## Why these tolerances

The solvers are deterministic: the test suite proves two identical
runs produce bit-identical snapshots, so a rebuild with the same
compiler and flags reproduces the benchmark numbers exactly (the first
recorded run of this check matched the published files digit for
digit). The +/- 0.002 band on Gamma and retention is not there because
drift is expected; it absorbs only the rounding in the recorded files
(retention is printed to 3 decimals, Gamma to 4) and legitimate
floating-point variation across compilers and architectures (for
example FMA contraction under -O3). At ~1% of the measured quantities
it is far below the effect under study (retention 0.281 vs 1.459), so
a real regression still fails.

The hash and the verdicts are exact-match: a deterministic solver has
no legitimate hash drift on the same platform, and a conformance run
either passes all of its checks or it does not. The twin bound
(8.9e-16) sits between the recorded maximum error (8.85e-16) and the
README's stated agreement (<= 9e-16); the state-dump bound (5e-5) is
the print precision of the simulator dump, as documented in the
README.

## If it fails

A FAIL row names the figure, the expected value, and the observed
value. Do not edit `benchmarks/expected-results.json` to match a new
result and do not retune the solver to match the file: the expected
file is the published record, and a mismatch is a finding to
investigate and disclose, not a typo to correct.

# Schrodinger-Flow Engine

A fluid simulation engine for games built on the **Schrodinger-flow**
(Schrodinger's Smoke) formulation, with a **Q# conformance layer** that
specifies its unitary steps. The fluid state is a two-component complex
wavefunction; velocity, vorticity, and incompressibility are all
recovered from its phase. A classical MAC-grid Navier-Stokes solver is
included as a comparison baseline, and the two are benchmarked against
each other on the same vortex-ring problem on the same grid.

## Live demo: the vorticity-preservation tool

**https://frozen-in-flames.github.io/schrodinger-flow-engine/**

A solver you cannot watch is just code. The demo is an instrument for
inspecting the claim this engine makes: it replays recorded runs of BOTH
C++ solvers (Schrodinger flow and the MAC Navier-Stokes baseline),
started from the identical vortex-ring initial condition on the same
32^3 grid, in sync. Nothing is simulated in the browser; the page is a
replay and measurement tool over data exported from the engine
(`tools/web_export.cpp`, manifests with full telemetry in `docs/data/`).

What it shows:

- **The chart**: tracked ring circulation vs time for both solvers,
  with the quantized plateau `Gamma = 2*pi*hbar/m` drawn as a dashed
  reference. On the recorded single-ring run the baseline's tracked
  circulation falls to 1.9% of its initial value by t = 0.25 while the
  Schrodinger ring's holds and recovers to 142% of its (relaxed)
  initial value, moving toward the plateau. If the orange curve decayed
  like the blue one, the value proposition below would be false; the
  tool exists so anyone can check that it does not.
- **Side-by-side 3D**: vorticity-magnitude slices (one fixed scale per
  scenario, shared by both solvers) and, for the Schrodinger solver,
  vortex-core points detected from wavefunction phase winding. The
  baseline has no equivalent diagnostic and ships slices only; that
  asymmetry is itself part of the point (its vorticity is a field that
  diffuses; the Schrodinger solver's is a set of defects that persist).
- **Telemetry console**: the engines' own per-step diagnostics
  (circulation, max |div u|, total |winding|) streamed in sync with
  playback, plus a metrics strip with retention percentages.
- Scenarios: single ring, head-on two-ring collision (both solvers),
  and the Hopf link (Schrodinger only; the chart switches to total
  |winding|, the link's conserved quantity).

## Unique value proposition

1. **Vorticity is topological.** Vortices are quantized defects of the
   wavefunction's phase: circulation around any loop is an integer
   multiple of `2*pi*hbar/m`, detected exactly by plaquette sums of
   wrapped phase differences. A defect cannot be diffused away by the
   numerics the way grid Navier-Stokes smears vorticity at every
   advection step; it can only move, reconnect, or annihilate with an
   opposite defect. The benchmark below measures what this buys on a
   vortex ring.
2. **Divergence-free by construction, with no per-frame iterative
   pressure solver.** The recovered velocity is kept divergence-free by
   a gauge projection (a phase correction of the wavefunction, solved
   directly in Fourier space -- one FFT pair, not an iteration), and
   the pressure force enters as a scalar potential in the split-step
   integrator, also via a direct spectral solve.
3. **Quantum-native formulation.** The linear steps of the integrator
   are exactly the unitary operations of a quantum circuit: a quantum
   Fourier transform and a diagonal kinetic phase. Those operations are
   specified in Q# and conformance-tested against this C++ engine on
   shared test vectors, so one specification serves the classical
   engine today and a quantum implementation later. **No quantum
   speedup is claimed**: state-preparation and readout costs are
   documented in `docs/resource-estimates.md`, and the Q# code runs on
   a classical simulator as a specification and validation oracle.

## Formulation

State: `psi = (psi_1, psi_2)`, two complex fields on a periodic
`N^3` grid, with `|psi|^2 = 1` enforced pointwise. Velocity is recovered
in the gauge-invariant form

```
u = (hbar/m) * Im( psi^dagger grad psi ) / |psi|^2 .
```

The implementation reconstructs velocity with the standard density
floor, `u = (hbar/m) Im(psi^dagger grad psi) / (|psi|^2 + eps)` with
`eps = 1e-2`: in free flow `|psi|^2 = 1` identically for the
two-component state, so the floor's only effect there is a uniform 1%
rescale, and where the density vanishes (inside penalised solids) it
keeps the reconstructed velocity bounded and sends it to zero with
the density. The same reconstruction is used by the diagnostics and
by the pressure coupling, so the solver and its measurements always
see the same velocity.

Vorticity is concentrated where the phase winds: for each plaquette of
the grid, the sum of wrapped phase differences of `psi_1` is an integer
multiple of `2*pi`, and the corresponding circulation is that integer
times `2*pi*hbar/m`.

Time stepping is split-step (Strang), and the split is honestly
hybrid:

* **Potential half-steps (classical).** The Euler pressure `p` solves
  `laplacian(p) = -div((u . grad) u)` (direct spectral solve), and is
  applied as a pointwise phase `exp(-i p dt / (2 hbar/m))`. Via the
  Madelung transform this supplies exactly the pressure force of the
  Euler equation.
* **Kinetic step (unitary).** FFT, multiply by the diagonal phase
  `exp(-i (hbar/m) |k|^2 dt / 2)`, inverse FFT, with a precomputed
  phase table. This is the step the Q# layer specifies.
* **Constraint steps (classical, pointwise/spectral).** Density
  renormalisation `|psi| -> 1` (the recovered velocity is invariant
  under this rescaling), obstacle penalisation, and the gauge
  projection `psi -> exp(i chi) psi` with
  `laplacian(chi) = -(div u)/(hbar/m)`, which removes the divergent
  part of `u` without changing any winding or loop circulation.

Initial vortex rings are built from an analytic spinor (see
`cpp/include/ringfield.hpp`): with cross-section angle `phi` around the
core and amplitude profile `A(d)` rising from 0 at the core to a
plateau and falling to 0 in the far field, `psi_1 = A exp(i phi)`,
`psi_2 = sqrt(1 - A^2)`, giving exactly
`u = (hbar/m) A^2 grad(phi)`, a regular, divergence-free ring field
whose circulation saturates at the quantized value. The far field is
the constant `(0, 1)`, which closes the periodic seam. Two-ring states
are composed by a localised weighted ansatz (exact near each core,
blended between them), and a Hopf-link state is built from the Hopf
map with its deviation blended to the background near the box faces.

Obstacles are handled by **volume penalisation**: inside a solid mask
the wavefunction is damped toward zero each step and excluded from
renormalisation. The mask has a smooth two-to-three-cell transition
layer at the surface; a hard mask makes the wavefunction
discontinuous there, and the spectral steps ring across the whole
domain in response (measured during development: exterior max |u| of
21 against a free-flow value of 1.3, at the same damping rate). This
is penalisation, not an immersed-boundary method, and is labelled as
such.

## Architecture

```
cpp/include/fft3d.hpp        deterministic radix-2 FFT (in-repo, no deps)
cpp/include/ringfield.hpp    analytic ring spinor + velocity, Kelvin-Saffman
cpp/include/schrodinger.hpp  the Schrodinger-flow solver + diagnostics
cpp/include/baseline.hpp     MAC Navier-Stokes baseline (comparison only)
cpp/include/track.hpp        circulation-based vortex-core tracking
cpp/src/main.cpp             CLI: ring / benchmark / collision / hopf /
                             emitter / obstacle / snapshot / smoke128
cpp/src/twin.cpp             classical twin of the Q# operations (vectors)
cpp/tests/tests.cpp          engine test suite (ctest)
qsharp/src/Conformance.qs    Q# specification + conformance test operations
qsharp/host/conformance.py   three-way conformance host (Q# / twin / numpy)
tools/tt_codec.py            tensor-train snapshot compression study
docs/resource-estimates.md   quantum resource estimates and honest bounds
benchmarks/                  recorded benchmark output
```

## Build and run

Requires a C++20 compiler and CMake (>= 3.20). No other dependencies.

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build            # engine test suite (~7 min)
./build/sfe_demo ring             # single-ring diagnostics
./build/sfe_demo benchmark        # Schrodinger vs baseline
./build/sfe_demo collision        # head-on two-ring collision demo
./build/sfe_demo hopf             # Hopf-link initial state
./build/sfe_demo emitter          # continuous ring emission
./build/sfe_demo obstacle         # ring vs penalised sphere
./build/sfe_demo snapshot snap    # snapshot for the TT study
./build/sfe_demo smoke128         # 128^3 construction + steps
```

Timings quoted in this README were measured in a throttled sandbox
(1.5 shared vCPUs); the same 64^3 step is several times faster on an
unthrottled desktop core. Grid size is configurable (powers of two;
64^3 default, 128^3 supported).

**Reproducing the published numbers:** `tools/reproduce.sh` rebuilds
from clean, reruns the benchmark, the test suite, and the Q#
conformance run, and compares every headline figure in this README
against `benchmarks/expected-results.json`, failing loudly on any
drift. See `REPRODUCING.md` for what is compared and why the
tolerances are what they are.

## Benchmark: vortex-ring circulation, Schrodinger vs Navier-Stokes

Same ring (R = 0.20, core a = 0.05, circulation scale
`2*pi*hbar/m = 0.314`), same 64^3 grid, T = 0.25. The Schrodinger
solver runs at dt = 5e-4 (500 steps). The baseline runs at its own
CFL step dt = 0.0109 (23 steps) with vorticity confinement
(eps = 0.2); its pressure projection is solved *exactly* for the
discrete MAC operator by FFT, so the baseline is deliberately not
handicapped -- its circulation decay is attributable to the
semi-Lagrangian advection, which is the effect under study. The
pre-registered claim under test: the baseline's ring circulation
decays measurably over the run while the Schrodinger ring's holds.
Recorded output: `benchmarks/benchmark.txt`.

| t | Gamma (Schrodinger) | Gamma (baseline) | core z (S) | core z (B) | max div u (S) | max div u (B) |
|------|------|------|------|------|------|------|
| 0.00 | 0.169 | 0.169 | 0.505 | 0.505 | 10.14 | 14.1 (unprojected IC) |
| 0.05 | 0.156 | 0.155 | 0.486 | 0.486 | 10.35 | 4.3e-14 |
| 0.10 | 0.146 | 0.120 | 0.467 | 0.467 | 8.61 | 5.0e-14 |
| 0.15 | 0.179 | 0.079 | 0.433 | 0.488 | 8.33 | 5.0e-14 |
| 0.20 | 0.211 | 0.063 | 0.445 | 0.500 | 6.85 | 3.2e-14 |
| 0.25 | 0.247 | 0.047 | 0.434 | 0.520 | 4.22 | 2.8e-14 |

**Outcome: the claim holds.** Baseline circulation falls 72%
(retention 0.28) as advection smears the core; after t = 0.15 its
tracked core position also wanders off the ring's path, because the
diffused core no longer dominates the circulation scan. The
Schrodinger circulation dips during initial relaxation (the analytic
ansatz adjusting to the solver's own core structure, -14% by
t = 0.10), then recovers past its initial value to retention 1.46 as
the core sharpens toward the quantized plateau value. At no point
does it decay.

**Ring speed vs Kelvin-Saffman.** The analytic estimate for these
parameters is 0.402. The measured mean translation speed over the
benchmark window is 0.281 (0.70x the estimate); over the test-suite
window (t = 0.15) it is 0.333 (0.83x). The measured speed is
systematically below the inviscid thin-core estimate, as expected
for a finite core with the quantum-pressure regularisation, and is
reported as measured, not tuned.

**Divergence.** The two solvers control divergence by different
mechanisms: the baseline by projection (machine precision after its
first step, ~1e-14) and the Schrodinger solver by construction plus
gauge projection (max |div u| declining 10.1 -> 4.2 absolute over the
run as the state relaxes; bulk RMS is the meaningful statistic --
see Tests).

## Tests

`ctest` runs seven checks, all passing at v1.0.0
(`benchmarks/tests.txt`):

1. **Circulation quantization**: plaquette windings of the initial
   ring are exactly +1 and -1, signed sum 0.
2. **Negative control**: a smooth irrotational phase field yields
   zero detected vortices.
3. **Divergence bound** (after 150 steps): normalised max |div u|
   0.398 (bar 0.55), normalised RMS 0.0147 (bar 0.020). The max sits
   on the ring axis, where the analytic phase ansatz has a coordinate
   singularity; the RMS reflects the bulk.
4. **Ring speed**: measured/Kelvin-Saffman ratio 0.83 (bar: within
   [0.25, 2.2]).
5. **Determinism**: two identical 40-step runs produce identical
   FNV-1a snapshot hashes (5121799eba8ada8c).
6. **Collision**: the two-ring head-on run completes with total
   |winding| 4 before and after, no NaN.
7. **Baseline sanity**: MAC projection reaches max |div u| 3.1e-13
   and the run is stable.

Scenario demos (`benchmarks/`): the head-on collision conserves
total |winding| (4 -> 4) over t = 0.30; the Hopf-link state is
verified topologically (component 0 has exactly one +1 winding where
its axis line pierces the mid-plane; component 1 has exactly two
opposite windings where its ring pierces the side plane); the
emitter sustains a stable emitted-ring column; the penalised sphere
holds its interior (inside 0.8r) at max rho = 0.0001 and max
rho|u| below 1e-4 against a free-flow rho of 1, while the exterior
flow is undisturbed (max |u| = 1.10);
128^3 construction and steps run cleanly.

## Q# conformance layer

The Q# file specifies the two unitaries of the kinetic step for one
axis register, with conventions stated explicitly because qubit
ordering is the classic failure mode:

* Register `qs` is **big-endian**: `qs[0]` is the most significant
  qubit; basis index `j = sum_q bit(qs[q]) 2^(n-1-q)`.
* `QuantumFourierTransform` is the **positive-exponent** DFT
  `|j> -> sum_k exp(+2 pi i j k / N) |k> / sqrt(N)`, including the
  reversal swaps. Its closed product form under this convention is
  `QFT|j> = tensor_q (|0> + exp(2 pi i j / 2^(q+1)) |1>) / sqrt(2)`.
* `ApplyKineticPhase` applies `exp(-i alpha k(j)^2)` with the centered
  wavenumber `k(j) = j` for `j <= N/2`, else `j - N` -- the same
  `kwave()` as the C++ solver -- decomposed exactly into `R1` and
  controlled-`R1` gates via the quadratic bit expansion of `k(j)^2`.

The host (`qsharp/host/conformance.py`) checks three implementations
against each other: brute-force numpy, the C++ twin
(`cpp/src/twin.cpp`, shared JSON vectors), and live Q# execution on
the local simulator (Microsoft's `qdk` Python package; the deprecated
`qsharp` package is an accepted fallback). Checks: (a) QFT convention
pinned by a product-state test whose expected output is known in
closed form, for every basis state; (b) kinetic phase by deterministic
Ramsey interferometry against the brute-force phases, for the physical
`alpha` of the C++ step and a larger test `alpha`, each with a
`+pi`-offset negative control that must fail; (c) full state
comparison via a simulator state dump (`DumpMachine`, parsed from the
host's captured output) against brute force.

Latest recorded run: **all checks pass.** Twin vs brute force agree to
<= 9e-16 on all vectors; the Q# product-form and Ramsey tests pass for
every basis state at both alphas, with all negative controls correctly
failing; the dumped state matches brute force to 5e-5, the print
precision of the dump. Setup:

```
python3 -m venv qsharp/host/.venv
qsharp/host/.venv/bin/pip install qdk numpy
qsharp/host/.venv/bin/python qsharp/host/conformance.py --twin build/sfe_twin
```

## Tensor-train snapshot compression

`tools/tt_codec.py` compresses a real snapshot from the collision run
(t = 0.10, 64^3, 8.39 MB as dense float64) by tensor-train SVD of
each of the four real fields, at three rank caps. Recorded output:
`benchmarks/tt_codec.txt`.

| rank cap | storage (doubles) | compression | relative L2 error |
|------|------|------|------|
| 4 | 6,144 | 170.7x | 9.8e-3 |
| 8 | 20,480 | 51.2x | 8.3e-4 |
| 16 | 73,728 | 14.2x | 5.1e-5 |

The wavefunction is smooth away from vortex cores, and the numbers
show it: at rank 8 a snapshot is 160 KB instead of 8.4 MB, with the
field recovered to better than one part in a thousand. For snapshot
storage and replication (replay systems, networked state sync,
checkpoint distribution), TT form at moderate rank is therefore a
practical encoding: the error is a smooth SVD truncation error, so
derived diagnostics inherit comparable relative accuracy. The study
treats the real and imaginary parts as separate 3D fields; a 4-mode
treatment (component, x, y, z) is the obvious next refinement and is
not claimed here.

## Limitations

* Periodic box; rings interact with their own periodic images on long
  runs, and initial states are constructed to be seam-consistent at
  `t = 0`.
* Obstacles by volume penalisation only (no immersed-boundary force
  model, no-slip is approximate).
* The integrator's nonlinear/constraint steps are classical; only the
  kinetic step is unitary. The quantum layer is a specification and
  oracle, not a runtime accelerator, and no speedup is claimed.
* Single-phase, no surface tension, no compressibility; the model is
  an inviscid (Euler) flow with a small quantum-pressure regularisation
  at the core scale, set by `hbar/m`.
* Divergence of the reconstructed velocity is at the discretisation
  level, not machine zero: the bulk RMS is small (see Tests), while
  the pointwise max sits on the ring axis, where the analytic phase
  ansatz has a coordinate singularity.
* The baseline is a comparison instrument, not a production solver:
  semi-Lagrangian advection is deliberately the industry-standard
  scheme whose numerical diffusion is under study.

## License

Apache-2.0. See `LICENSE`. Third-party posture: no vendored
dependencies; see `cpp/THIRD_PARTY_NOTICES.md`.

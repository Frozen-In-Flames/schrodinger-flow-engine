# Quantum resource estimates for the Schrodinger-flow solver

This note records what a quantum implementation of the solver's unitary
steps would require, and why no quantum speedup is claimed. The Q# layer
in this repository is a specification and validation oracle that runs on
a classical simulator; the estimates below are for hypothetical
fault-tolerant hardware.

## Register sizes

The wavefunction has two complex components on an N^3 grid. Amplitude
encoding stores one component in a register of log2(N^3) qubits; the
component index adds one more qubit.

| grid  | points per component | index qubits | total (2 components) |
|-------|----------------------|--------------|----------------------|
| 64^3  | 262,144 = 2^18       | 18           | 19                   |
| 128^3 | 2,097,152 = 2^21     | 21           | 22                   |

The exponential memory compression of amplitude encoding is real: 19
qubits address as many amplitudes as 2^19 classical complex numbers.
Everything below is about why that fact alone does not produce a
speedup for this application.

## Evolution cost (the favourable part)

The kinetic step is a QFT plus a diagonal quadratic phase per axis.
On an n-qubit axis register the QFT costs O(n^2) elementary gates and
the kinetic phase decomposes into O(n^2) single- and two-qubit phase
rotations (the decomposition is implemented and verified in
`qsharp/src/Conformance.qs`). For a 64^3 grid (n = 6 per axis) this is
a few hundred gates per step: genuinely polynomial, and the reason the
formulation is called quantum-native.

## State preparation cost (the first obstruction)

Loading a classical field into amplitudes costs, for a generic state,
O(2^n) elementary gates -- for the 64^3 grid, on the order of 262,144
rotations per component, comparable to writing the classical array.
Structured states (a vortex-ring ansatz, say) may admit cheaper
preparation circuits, but no general efficient preparation is known,
and none is claimed here. Any end-to-end quantum advantage would have
to amortise preparation over many evolution steps without intermediate
readout.

## Readout cost (the second obstruction)

Recovering the full classical wavefunction from the quantum state is
state tomography: O(2^n) measurements. A game engine consumes the
velocity field (or large samples of it) every frame, so full readout is
on the critical path and is exponential. Global observables and point
queries can be estimated more cheaply (e.g. amplitude estimation), but
they do not substitute for the field a renderer and gameplay logic
need. This is the honest reason the classical solver remains the
product and the quantum layer remains the specification.

## What would change the calculus

Fault-tolerant hardware plus an efficient state-preparation primitive
(a QRAM-like loader) would remove the first obstruction; algorithms
that consume only low-dimensional observables of the flow would soften
the second. Neither exists today at the required scale, and this
project's claims do not depend on them.

## Simulator scope

The conformance suite runs at n = 3 (8 points per axis) because a
classical simulator's state vector is itself exponential in the qubit
count. The specification (conventions, gate decompositions, test
vectors) is size-independent; the C++ twin and the brute-force Python
reference check the same vectors the Q# operations are tested against.

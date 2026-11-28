# Recorded run proofs

Video evidence of the engine running, rendered from the solver's own
snapshots. The MP4 files are attached as assets to the
[v1.0.0 release](https://github.com/Frozen-In-Flames/schrodinger-flow-engine/releases/tag/v1.0.0);
contact sheets and the per-frame diagnostics the overlays were drawn from
are in this directory.

## What is rendered

Every frame shows |ω|, the vorticity magnitude on the y = mid-plane slice
(the x–z plane the rings travel in), computed as the spectral curl of the
Madelung-reconstructed velocity u (ℏ/m = 0.05, density floor 1e-2, the
solver's own reconstruction formulas). Inferno colormap, one fixed linear
scale per scenario, set by that scenario's peak frame. Each frame is
overlaid with simulation time and the engine's own diagnostics: tracked
core circulation Γ and position, and total plaquette |winding|.

## The runs

All runs are 64³. Each video contains 26 real solver frames, each held
for 6 output frames (24 fps, 6.5 s). Step counts were set by the capture
environment (a throttled sandbox at roughly 1 s of wall time per step),
not by the physics.

| Scenario | Steps | dt | t range | Wall time | Color scale |
|---|---|---|---|---|---|
| Single ring | 500 | 5e-4 | 0 → 0.25 | 11.9 min | 0–97.4 |
| Head-on collision | 500 | 1e-3 | 0 → 0.50 | 12.0 min | 0–51.3 |
| Hopf link | 400 | 5e-4 | 0 → 0.20 | 9.4 min | 0–25.5 |

- **Single ring** (`ring.mp4`, `ring_contact.png`, `ring_diagnostics.csv`):
  the two core cross-sections translate cleanly (core z 0.505 → 0.434)
  while Γ dips to 0.146 during the initial relaxation and recovers to
  0.247, toward the quantized plateau 2πℏ/m = 0.314.
- **Head-on collision** (`collision.mp4`, `collision_contact.png`,
  `collision_diagnostics.csv`): the rings approach, mutually expand, and
  stall. The tracked fixed-loop Γ at the original cores decays
  (0.156 → ~0.010) as the cores fatten and move off the tracker windows;
  mid-plane |winding| holds at 4 until reconnection products raise it
  to 12 by t = 0.50.
- **Hopf link** (`hopf.mp4`, `hopf_contact.png`, `hopf_diagnostics.csv`):
  the link's mid-plane structure persists and develops filamentary
  detail; the x-mid-plane |winding| reads 2 on every frame, i.e. the
  link survives the run.

## Capture method

The stock CLI exports a single snapshot, not a time series. The frame
series therefore came from a throwaway driver built against this repo's
public headers, replicating `main.cpp`'s canonical scenario setups
parameter-for-parameter and calling the solver's own `saveSnapshot()` at
intervals. No solver or repository code was modified for the capture.

Consistency check: the ring run reproduces the published benchmark
values exactly (Γ = 0.247 at t = 0.25, mean translation speed 0.281),
which is the evidence that the driver ran the same configuration as the
benchmarks in this directory.

## Known warts, as measured

- In the collision video, the winding overlay flickers to 0 on a few
  isolated frames (the amplitude mask inside `plaquetteWindings`); the
  raw diagnostic is shown as measured, not cleaned.
- Late collision frames are dimmer because peak |ω| genuinely falls as
  the cores expand under the fixed color scale.

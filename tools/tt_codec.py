#!/usr/bin/env python3
"""Tensor-train (MPS) compression study for solver snapshots.

Loads a snapshot written by the C++ engine (sfe_demo snapshot) and
compresses each of its four real fields (Re/Im of the two wavefunction
components, each an N x N x N array) with a tensor-train SVD at several
rank caps. Reports achieved storage ratio vs relative L2 error.

TT-SVD for a 3-way array X[d1, d2, d3] with rank cap r:
  core1: (d1, r1), core2: (r1, d2, r2), core3: (r2, d3),
  storage = d1*r1 + r1*d2*r2 + r2*d3   vs   d1*d2*d3 dense.

Usage: tt_codec.py SNAPSHOT_BASE [--ranks 4 8 16]
"""

import argparse
import json

import numpy as np


def tt_svd_3d(x, rmax):
    d1, d2, d3 = x.shape
    m1 = x.reshape(d1, d2 * d3)
    u1, s1, vt1 = np.linalg.svd(m1, full_matrices=False)
    r1 = min(rmax, u1.shape[1])
    core1 = u1[:, :r1]
    rest = (s1[:r1, None] * vt1[:r1, :]).reshape(r1 * d2, d3)
    u2, s2, vt2 = np.linalg.svd(rest, full_matrices=False)
    r2 = min(rmax, u2.shape[1])
    core2 = u2[:, :r2].reshape(r1, d2, r2)
    core3 = s2[:r2, None] * vt2[:r2, :]
    storage = core1.size + core2.size + core3.size
    rec = np.einsum("ir,rjs,sk->ijk", core1, core2, core3)
    return rec, storage


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("snapshot")
    ap.add_argument("--ranks", type=int, nargs="+", default=[4, 8, 16])
    args = ap.parse_args()

    with open(args.snapshot + ".json") as fh:
        meta = json.load(fh)
    n = meta["N"]
    raw = np.fromfile(args.snapshot + ".bin", dtype=np.complex128)
    assert raw.size == 2 * n**3, f"snapshot size mismatch: {raw.size}"
    psi = raw.reshape(2, n, n, n)
    fields = [psi[0].real, psi[0].imag, psi[1].real, psi[1].imag]
    dense = sum(f.size for f in fields)
    total_norm = math_norm = float(np.sqrt(sum(np.sum(f * f) for f in fields)))
    print(f"snapshot: N={n}, components=2, dense doubles = {dense} "
          f"({dense * 8 / 1e6:.2f} MB as float64)")
    print(f"{'rank cap':>8} {'storage':>10} {'ratio':>8} {'rel L2 err':>12}")
    for r in args.ranks:
        storage = 0
        err2 = 0.0
        for f in fields:
            rec, st = tt_svd_3d(f, r)
            storage += st
            err2 += float(np.sum((rec - f) ** 2))
        rel = float(np.sqrt(err2)) / total_norm
        print(f"{r:>8} {storage:>10} {dense / storage:>7.1f}x {rel:>12.2e}")


if __name__ == "__main__":
    main()

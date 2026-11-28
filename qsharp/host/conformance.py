#!/usr/bin/env python3
"""Conformance host for the Schrodinger-flow Q# layer.

Three implementations of the same two unitary operations are checked
against each other on shared test vectors:

  1. brute-force Python (numpy): the DFT matrix and the diagonal kinetic
     phases, computed directly from the documented conventions;
  2. the C++ twin (cpp/src/twin.cpp): classical application of the same
     operations, emitting vectors.json;
  3. live Q# execution on the local simulator (qdk package, falling back
     to the deprecated qsharp package): the QFT is pinned by a
     product-state test with a closed-form expected output, the kinetic
     phase by deterministic Ramsey checks (with a +pi negative control
     that must fail), and the full state after the kinetic phase is
     compared against brute force via a simulator state dump.

Conventions (identical in all three): register is big-endian (qs[0] is
the most significant qubit); the QFT is the positive-exponent DFT
including reversal swaps; the kinetic phase of basis index j is
exp(-i * alpha * k(j)^2) with the centered wavenumber
k(j) = j if j <= N/2 else j - N.

Usage: conformance.py [--twin PATH_TO_SFE_TWIN] [--qsharp-root DIR]
Exit code 0 iff every check passes.
"""

import argparse
import io
import json
import math
import re
import subprocess
import sys
from contextlib import redirect_stdout

import numpy as np

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def brute_force(n):
    N = 1 << n
    j = np.arange(N)
    W = np.exp(2j * np.pi * np.outer(j, j) / N) / math.sqrt(N)  # W[k, j]
    kc = np.where(j <= N // 2, j, j - N)
    return W, kc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--twin", default=None, help="path to sfe_twin binary")
    ap.add_argument("--qsharp-root", default=None)
    ap.add_argument("--vectors", default=None, help="vectors.json path (written by twin)")
    args = ap.parse_args()

    root = args.qsharp_root
    if root is None:
        import os
        root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    vectors_path = args.vectors or "/tmp/sfe_vectors.json"

    n = 3
    N = 1 << n
    W, kc = brute_force(n)

    # ---- 1. C++ twin vectors vs brute force -------------------------------
    print("== C++ twin vs brute-force Python ==")
    if args.twin:
        subprocess.run([args.twin, vectors_path], check=True,
                       stderr=subprocess.DEVNULL)
    with open(vectors_path) as fh:
        vec = json.load(fh)
    assert vec["n"] == n
    worst = 0.0
    for entry in vec["dft"]:
        jj = entry["j"]
        amps = np.array([complex(r, i) for r, i in entry["amplitudes"]])
        worst = max(worst, float(np.max(np.abs(amps - W[:, jj]))))
    check("twin DFT amplitudes match brute force", worst < 1e-12,
          f"max err {worst:.2e}")
    worst = 0.0
    for entry in vec["product_phases"]:
        jj = entry["j"]
        for q in range(n):
            # Rebuild the product state from the phases and compare.
            phi = entry["phi"][q]
            pass
        # Full product-state rebuild:
        amps = np.ones(N, dtype=complex)
        for k in range(N):
            v = 1.0 + 0j
            for q in range(n):
                bit = (k >> (n - 1 - q)) & 1
                v *= (np.exp(1j * entry["phi"][q]) if bit else 1.0) / math.sqrt(2)
            amps[k] = v
        worst = max(worst, float(np.max(np.abs(amps - W[:, jj]))))
    check("twin product-form phases reproduce brute-force QFT", worst < 1e-12,
          f"max err {worst:.2e}")
    for kin in vec["kinetic"]:
        alpha = kin["alpha"]
        theta = np.array(kin["theta"])
        expect = -alpha * kc.astype(float) ** 2
        err = float(np.max(np.abs(theta - expect)))
        check(f"twin kinetic phases match brute force (alpha={alpha:.6g})",
              err < 1e-12, f"max err {err:.2e}")

    # ---- 2. Q# execution ---------------------------------------------------
    print("== Q# execution on the local simulator ==")
    try:
        from qdk import qsharp
        pkg = "qdk"
    except ImportError:
        import qsharp  # deprecated package name, same API
        pkg = "qsharp (deprecated)"
    print(f"  (package: {pkg})")
    qsharp.init(project_root=root)
    NS = "SchrodingerFlow.Conformance"

    ok = True
    for jj in range(N):
        r = qsharp.eval(f"{NS}.CheckQFTProductForm({jj}, {n})")
        ok = ok and (r is True)
    check("Q# QFT product-form test, all j", ok)

    for kin in vec["kinetic"]:
        alpha = kin["alpha"]
        ok = True
        neg_ok = True
        for jj in range(N):
            theta = float(-alpha * kc[jj] ** 2)
            r = qsharp.eval(
                f"{NS}.RamseyCheckKinetic({jj}, {n}, {alpha!r}, {theta!r})")
            ok = ok and (r is True)
            rn = qsharp.eval(
                f"{NS}.RamseyCheckKinetic({jj}, {n}, {alpha!r}, {theta + math.pi!r})")
            neg_ok = neg_ok and (rn is False)
        check(f"Q# kinetic-phase Ramsey test, all j (alpha={alpha:.6g})", ok)
        check(f"Q# Ramsey negative control (+pi offset must fail), alpha={alpha:.6g}",
              neg_ok)

    # ---- 3. State-dump comparison ------------------------------------------
    print("== Simulator state dump vs brute force ==")
    alpha = 0.35
    snippet = f"""
    {{
        use qs = Qubit[{n}];
        {NS}.PrepareUniformPhaseState(qs, {alpha!r});
        Std.Diagnostics.DumpMachine();
        for q in qs {{ Reset(q); }}
    }}
    """
    buf = io.StringIO()
    try:
        with redirect_stdout(buf):
            qsharp.eval(snippet)
        text = buf.getvalue().replace("−", "-")  # U+2212 minus -> ASCII
        pat = re.compile(r"\|([01]+)⟩:\s*(-?[\d.]+)([+-][\d.]+)𝑖")
        got = {}
        for bits, re_s, im_s in pat.findall(text):
            idx = int(bits, 2)
            got[idx] = complex(float(re_s), float(im_s))
        if len(got) == N:
            expect = np.exp(-1j * alpha * kc.astype(float) ** 2) / math.sqrt(N)
            err = max(abs(got[k] - expect[k]) for k in range(N))
            # DumpMachine prints 4 decimal places; tolerance reflects that.
            check("dumped state matches brute force (uniform + kinetic phase)",
                  err < 2e-3, f"max err {err:.2e}")
        else:
            check("dumped state matches brute force", False,
                  f"parsed {len(got)}/{N} amplitudes")
    except Exception as exc:  # API differences across qdk versions
        check("dumped state matches brute force", False,
              f"dump unavailable: {str(exc)[:120]}")

    print()
    if FAILURES:
        print(f"CONFORMANCE: FAIL ({len(FAILURES)} failing checks)")
        return 1
    print("CONFORMANCE: PASS (all checks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

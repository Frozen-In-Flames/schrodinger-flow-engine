#!/usr/bin/env python3
"""Compare freshly produced benchmark/test/conformance output against the
published figures in benchmarks/expected-results.json.

Reads the three raw output files written by tools/reproduce.sh, extracts
each published figure, and prints a diff table (expected vs observed).
Exit code 0 iff every figure matches within its stated tolerance.

Usage:
  check_reproduction.py --expected benchmarks/expected-results.json \
      --benchmark OUT.txt --tests OUT.txt --conformance OUT.txt
"""

import argparse
import json
import re
import sys

ROWS = []  # (figure, expected, observed, tolerance, ok)


def row(figure, expected, observed, tolerance, ok):
    ROWS.append((figure, expected, observed, tolerance, bool(ok)))


def fmt(v):
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--expected", required=True)
    ap.add_argument("--benchmark", required=True)
    ap.add_argument("--tests", required=True)
    ap.add_argument("--conformance", required=True)
    args = ap.parse_args()

    with open(args.expected) as f:
        exp = json.load(f)
    with open(args.benchmark) as f:
        bench = f.read()
    with open(args.tests) as f:
        tests = f.read()
    with open(args.conformance) as f:
        conf = f.read()

    # --- Benchmark: circulation retention line ---
    b = exp["benchmark"]
    tol_g = b["tolerance"]["gamma_abs"]
    tol_r = b["tolerance"]["retention_abs"]
    m = re.search(
        r"circulation retention: Schrodinger\s+([0-9.]+)\s+"
        r"\(([0-9.]+)\s*->\s*([0-9.]+)\),\s*baseline\s+([0-9.]+)\s+"
        r"\(([0-9.]+)\s*->\s*([0-9.]+)\)",
        bench,
    )
    if not m:
        row("benchmark output parseable", "retention line present",
            "NOT FOUND", "-", False)
        obs = {}
    else:
        obs = {
            "schrodinger_retention": float(m.group(1)),
            "schrodinger_gamma_initial": float(m.group(2)),
            "schrodinger_gamma_final": float(m.group(3)),
            "baseline_retention": float(m.group(4)),
            "baseline_gamma_initial": float(m.group(5)),
            "baseline_gamma_final": float(m.group(6)),
        }
    for key, tol in [
        ("schrodinger_gamma_initial", tol_g),
        ("schrodinger_gamma_final", tol_g),
        ("schrodinger_retention", tol_r),
        ("baseline_gamma_initial", tol_g),
        ("baseline_gamma_final", tol_g),
        ("baseline_retention", tol_r),
    ]:
        if key in obs:
            row(key, fmt(b[key]), fmt(obs[key]), f"+/-{tol:g}",
                abs(obs[key] - b[key]) <= tol)

    # --- Test suite: pass count, all-pass line, determinism hash ---
    t = exp["test_suite"]
    passes = len(re.findall(r"\[PASS\]", tests))
    fails = len(re.findall(r"\[FAIL\]", tests))
    row("tests passing", f"{t['tests_passing']}/{t['tests_total']}",
        f"{passes} pass, {fails} fail", "exact",
        passes == t["tests_passing"] and fails == 0
        and "ALL TESTS PASS" in tests)
    d = exp["determinism"]
    hm = re.search(r"determinism.*?hash1=([0-9a-f]+)\s+hash2=([0-9a-f]+)",
                   tests, re.S)
    obs_hash = hm.group(1) if hm else "NOT FOUND"
    row("determinism FNV-1a hash", d["fnv1a_snapshot_hash"], obs_hash,
        "exact", bool(hm) and hm.group(1) == d["fnv1a_snapshot_hash"]
        and hm.group(2) == d["fnv1a_snapshot_hash"])

    # --- Q# conformance: verdict, twin error bound, dump error bound ---
    q = exp["qsharp_conformance"]
    row("conformance verdict", q["verdict"],
        "CONFORMANCE: PASS" if "CONFORMANCE: PASS" in conf else "NOT PASS",
        "exact", "CONFORMANCE: PASS" in conf
        and "CONFORMANCE: FAIL" not in conf)
    twin_section = conf.split("== Q# execution")[0]
    twin_errs = [float(x) for x in
                 re.findall(r"max err\s+([0-9.eE+-]+)", twin_section)]
    if twin_errs:
        obs_max = max(twin_errs)
        row("twin vs brute force, max err",
            f"<= {q['twin_vs_brute_force_max_err_bound']:.3g}",
            f"{obs_max:.3g}",
            f"<= {q['twin_vs_brute_force_max_err_bound']:.3g}",
            obs_max <= q["twin_vs_brute_force_max_err_bound"])
    else:
        row("twin vs brute force, max err", "present", "NOT FOUND", "-", False)
    dm = re.search(r"dumped state matches brute force.*?max err\s+"
                   r"([0-9.eE+-]+)", conf, re.S)
    if dm:
        obs_dump = float(dm.group(1))
        row("state dump vs brute force, max err",
            f"<= {q['dump_vs_brute_force_max_err_bound']:.3g}",
            f"{obs_dump:.3g}",
            f"<= {q['dump_vs_brute_force_max_err_bound']:.3g}",
            obs_dump <= q["dump_vs_brute_force_max_err_bound"])
    else:
        row("state dump vs brute force, max err", "present", "NOT FOUND",
            "-", False)

    # --- Report ---
    width = max(len(r[0]) for r in ROWS)
    print(f"{'figure'.ljust(width)}  {'expected':>22}  {'observed':>22}  "
          f"{'tolerance':>12}  result")
    print("-" * (width + 22 + 22 + 12 + 12))
    all_ok = True
    for figure, expected, observed, tolerance, ok in ROWS:
        all_ok = all_ok and ok
        print(f"{figure.ljust(width)}  {expected:>22}  {observed:>22}  "
              f"{tolerance:>12}  {'PASS' if ok else 'FAIL'}")
    print()
    if all_ok:
        print("REPRODUCTION: PASS (all published figures reproduced)")
        return 0
    print("REPRODUCTION: FAIL (one or more published figures did not "
          "reproduce; see FAIL rows above)")
    return 1


if __name__ == "__main__":
    sys.exit(main())

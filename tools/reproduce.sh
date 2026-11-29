#!/usr/bin/env bash
# One-command reproducibility check for the Schrodinger-Flow Engine.
#
# Builds the engine from clean in build/reproduce/, reruns the headline
# measurements (64^3 vortex-ring benchmark for both solvers, the engine
# test suite including the determinism check, and the Q# three-way
# conformance run), then compares every result against the published
# figures in benchmarks/expected-results.json.
#
# Usage:  tools/reproduce.sh
# Exit code 0 iff every published figure reproduces. Raw outputs are
# kept in build/reproduce/logs/ for inspection. See REPRODUCING.md.
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
BUILD="build/reproduce"
LOGS="$BUILD/logs"

echo "== Clean build ($BUILD) =="
rm -rf "$BUILD"
mkdir -p "$LOGS"
cmake -S . -B "$BUILD" -DCMAKE_BUILD_TYPE=Release > "$LOGS/cmake.log" 2>&1 \
  || { echo "cmake configure failed; see $LOGS/cmake.log"; exit 2; }
cmake --build "$BUILD" -j > "$LOGS/build.log" 2>&1 \
  || { echo "build failed; see $LOGS/build.log"; exit 2; }
echo "build OK"

echo "== Benchmark: vortex ring, both solvers (64^3, T = 0.25) =="
"$BUILD/sfe_demo" benchmark > "$LOGS/benchmark.txt" 2>&1
echo "done (output: $LOGS/benchmark.txt)"

echo "== Engine test suite (includes determinism hash) =="
"$BUILD/sfe_tests" > "$LOGS/tests.txt" 2>&1
echo "done (output: $LOGS/tests.txt)"

echo "== Q# three-way conformance (Q# / C++ twin / numpy) =="
PY="qsharp/host/.venv/bin/python"
if [ ! -x "$PY" ]; then
  echo "conformance venv missing; creating it (one-time setup)"
  python3 -m venv qsharp/host/.venv
  qsharp/host/.venv/bin/pip install -q qdk numpy \
    || { echo "venv setup failed"; exit 2; }
fi
"$PY" qsharp/host/conformance.py --twin "$BUILD/sfe_twin" \
  > "$LOGS/conformance.txt" 2>&1
echo "done (output: $LOGS/conformance.txt)"

echo "== Comparing against benchmarks/expected-results.json =="
python3 tools/check_reproduction.py \
  --expected benchmarks/expected-results.json \
  --benchmark "$LOGS/benchmark.txt" \
  --tests "$LOGS/tests.txt" \
  --conformance "$LOGS/conformance.txt"
exit $?

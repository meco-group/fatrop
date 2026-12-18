#!/bin/bash
# Fatrop headless demo: unit tests, C++ examples, CasADi Ipopt-vs-Fatrop quadrotor benchmark.
# Prints "[demo] RESULT: PASS|FAIL" and exits 0|1.
set -u
SRC=${FATROP_SRC:-/opt/fatrop_src}
BUILD=${FATROP_BUILD:-/opt/fatrop_build}
OUT=${DEMO_OUT:-$(mktemp -d -t fatrop_demo.XXXXXX)}
mkdir -p "$OUT"
fail=0
declare -a summary

echo "[demo] output directory: $OUT"

if [ "${DEMO_SKIP_TESTS:-0}" != "1" ]; then
  echo "[demo] === unit tests (ctest) ==="
  if (cd "$BUILD" && ctest -j3 --output-on-failure > "$OUT/ctest.log" 2>&1); then
    summary+=("unit tests: $(grep -E 'tests passed' "$OUT/ctest.log")")
  else
    summary+=("unit tests: FAILED ($(grep -E 'tests passed' "$OUT/ctest.log"))"); fail=1
  fi
  tail -n 3 "$OUT/ctest.log"
fi

echo "[demo] === C++ examples ==="
for ex in ocp/ocp_impl_example ocp/ocp_impl_example_static ocp/quadrotor_lie_example \
          ocp/quadrotor_mpc_example ocp/quaternion_lie_multistep_example ocp/mehrotra_qp_example \
          dense/dense_example dense/robot_ik_example dense/pnp_lie_example \
          dense/quaternion_lie_example graph/graph_example graph/graph_slam_example \
          casadi/ocp_impl_example_codegen; do
  exe="$BUILD/examples/$ex"
  name=$(basename "$ex")
  if [ ! -x "$exe" ]; then
    summary+=("$name: not built"); fail=1; continue
  fi
  start=$(date +%s%N)
  (cd "$OUT" && timeout 300 "$exe" > "$OUT/$name.log" 2>&1)
  rc=$?
  ms=$(( ($(date +%s%N) - start) / 1000000 ))
  if [ $rc -eq 0 ]; then st=ok; else st="FAIL (exit $rc)"; fail=1; fi
  summary+=("$(printf '%-34s %s  (%d ms)' "$name" "$st" "$ms")")
done

echo "[demo] === CasADi quadrotor p2p: Ipopt (MUMPS) vs Fatrop ==="
if python3 /opt/fatrop_demo/bench_quadrotor.py "$SRC/examples/casadi/quadrotor_example.py" "$OUT" \
     > "$OUT/bench_quadrotor.log" 2>&1; then
  summary+=("casadi quadrotor benchmark: ok")
else
  summary+=("casadi quadrotor benchmark: FAIL"); fail=1
fi
grep '^\[bench\]' "$OUT/bench_quadrotor.log"

echo "[demo] === summary ==="
for s in "${summary[@]}"; do echo "[demo] $s"; done
if [ $fail -eq 0 ]; then echo "[demo] RESULT: PASS"; exit 0; else echo "[demo] RESULT: FAIL"; exit 1; fi

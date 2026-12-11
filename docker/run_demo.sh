#!/usr/bin/env bash
# Headless demo of Ptera Software (see Dockerfile header). Prints "[demo] RESULT: PASS|FAIL".
set -u
ROOT=/opt/PteraSoftware
OUT=${DEMO_OUT:-/out}
LOG=/tmp/ptera_demo; mkdir -p "$LOG"
# Published reference (validation/validation_paper.pdf): lift MAE 0.0291 N, exp. RMS 0.0717 N.
MAE_MAX=${DEMO_MAE_MAX:-0.04}
fail=0
step() { echo; echo "========== [demo] $* =========="; }

step "1/3 quick-start steady horseshoe VLM"
python "$ROOT/docker/quickstart_steady.py" 2>&1 | tee "$LOG/quickstart.log"
[[ ${PIPESTATUS[0]} -eq 0 ]] || { echo "[demo] quickstart FAILED"; fail=1; }

step "2/3 unsteady ring UVLM example (static geometry)"
t0=$(date +%s)
python "$ROOT/docker/run_headless.py" "$ROOT/examples/unsteady_ring_vortex_lattice_method_solver_static.py" \
    > "$LOG/unsteady_example.log" 2>&1
rc=$?
tr "\r" "\n" < "$LOG/unsteady_example.log" | grep -vE "^(Simulating|Iterating|Solving)|^\s*$" | tail -n 30
echo "[demo] unsteady example exit=$rc in $(( $(date +%s) - t0 )) s; outputs: $(ls "$ROOT"/examples/renders "$ROOT"/examples/plots 2>/dev/null | tr '\n' ' ')"
[[ $rc -eq 0 ]] || fail=1

step "3/3 experimental validation study (Yeo et al. 2011 flapping test stand)"
if [[ "${DEMO_NOCACHE:-0}" == "1" ]]; then
    echo "[demo] DEMO_NOCACHE=1: removing tracked convergence cache, full convergence study will run"
    rm -f "$ROOT/validation/validation_convergence_cache.json"
fi
t0=$(date +%s)
python "$ROOT/docker/run_headless.py" "$ROOT/validation/validation_study.py" > "$LOG/validation.log" 2>&1
rc=$?
tr "\r" "\n" < "$LOG/validation.log" | grep -vE "^(Simulating|Iterating|Solving)|^\s*$" | tail -n 25
echo "[demo] validation exit=$rc in $(( $(date +%s) - t0 )) s"
mae=$(grep -oP "Lift Mean Absolute Error: \K[0-9.eE+-]+" "$LOG/validation.log" | tail -1)
if [[ $rc -ne 0 || -z "$mae" ]]; then
    echo "[demo] validation FAILED"; fail=1
else
    if python -c "import sys; sys.exit(0 if float('$mae') <= $MAE_MAX else 1)"; then
        echo "[demo] validation lift MAE = $mae N (published 0.0291 N, threshold $MAE_MAX N) -> OK"
    else
        echo "[demo] validation lift MAE = $mae N exceeds threshold $MAE_MAX N"; fail=1
    fi
fi

if [[ "${DEMO_TESTS:-0}" == "1" ]]; then
    step "extra: upstream unittest suite"
    (cd "$ROOT" && python -m unittest discover -s tests) > "$LOG/unittest.log" 2>&1
    rc=$?
    tail -n 6 "$LOG/unittest.log"
    [[ $rc -eq 0 ]] || fail=1
fi

if [[ -d "$OUT" && -w "$OUT" ]]; then
    cp -r "$LOG" "$OUT/logs"
    cp "$ROOT/validation/lift_validation.pdf" "$ROOT/validation/draw.webp" "$OUT/" 2>/dev/null
    mkdir -p "$OUT/unsteady_example"; cp -r "$ROOT"/examples/renders "$ROOT"/examples/plots "$OUT/unsteady_example/" 2>/dev/null
    echo "[demo] artifacts copied to $OUT"
fi
echo
if [[ $fail -eq 0 ]]; then echo "[demo] RESULT: PASS"; else echo "[demo] RESULT: FAIL"; fi
exit $fail

#!/usr/bin/env bash
# Run all Rust (ferx-nlme) fits
# Usage: ./scripts/run_ferx.sh [model_filter]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
EXPERIMENT_DIR="$(dirname "$SCRIPT_DIR")"
FERX_DIR="$EXPERIMENT_DIR/../ferx-nlme"
DATA_DIR="$EXPERIMENT_DIR/data"
RESULTS_DIR="$EXPERIMENT_DIR/results/ferx"
MODEL_DIR="$EXPERIMENT_DIR/models/ferx"

NTHREADS="${NTHREADS:-1}"
FILTER="${1:-}"

mkdir -p "$RESULTS_DIR"

# Ensure cargo is on PATH
export PATH="$HOME/.cargo/bin:$PATH"

# Build ferx-nlme in release mode
echo "=== Building ferx-nlme (release) ==="
(cd "$FERX_DIR" && cargo build --release 2>&1)
FERX_BIN="$FERX_DIR/target/release/ferx"

echo ""
echo "=== Rust (ferx-nlme) Benchmark Runner ==="
echo "Data dir:    $DATA_DIR"
echo "Results dir: $RESULTS_DIR"
echo "Threads:     $NTHREADS (RAYON_NUM_THREADS)"
echo ""

export RAYON_NUM_THREADS="$NTHREADS"

TOTAL=0
PASSED=0
FAILED=0

for datafile in "$DATA_DIR"/*.csv; do
    scenario=$(basename "$datafile" .csv)

    # Skip non-linear ODE models (re-enable later)
    if [[ "$scenario" == *"mm_oral"* ]]; then
        continue
    fi

    # Apply filter if specified
    if [[ -n "$FILTER" && "$scenario" != *"$FILTER"* ]]; then
        continue
    fi

    # Extract model name
    model_name=$(echo "$scenario" | sed -E 's/_(small|medium)_.*//')

    output_dir="$RESULTS_DIR/$scenario"
    mkdir -p "$output_dir"

    model_file="$MODEL_DIR/${model_name}.ferx"

    echo "--- Running: $scenario (model=$model_name) ---"
    TOTAL=$((TOTAL + 1))

    # ferx binary writes {model_name}-timing.txt with high-precision elapsed_seconds
    if (cd "$output_dir" && "$FERX_BIN" "$model_file" --data "$datafile") 2>&1 | tee "$output_dir/console.log"; then
        echo "  -> OK"
        PASSED=$((PASSED + 1))
    else
        echo "  -> FAILED (exit code $?)"
        FAILED=$((FAILED + 1))
    fi
    echo ""
done

echo "=== Ferx Results: $PASSED/$TOTAL passed, $FAILED failed ==="

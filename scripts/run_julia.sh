#!/usr/bin/env bash
# Run all Julia NLME fits
# Usage: ./scripts/run_julia.sh [model_filter]
# Example: ./scripts/run_julia.sh 1cpt_iv  (runs only 1cpt_iv scenarios)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
EXPERIMENT_DIR="$(dirname "$SCRIPT_DIR")"
JULIA_PROJECT="$EXPERIMENT_DIR/../julia-nlme"
DATA_DIR="$EXPERIMENT_DIR/data"
RESULTS_DIR="$EXPERIMENT_DIR/results/julia"

NTHREADS="${NTHREADS:-1}"
FILTER="${1:-}"

mkdir -p "$RESULTS_DIR"

echo "=== Julia NLME Benchmark Runner ==="
echo "Data dir:    $DATA_DIR"
echo "Results dir: $RESULTS_DIR"
echo "Threads:     $NTHREADS"
echo ""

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

    # Extract model name (everything before first _small or _medium)
    model_name=$(echo "$scenario" | sed -E 's/_(small|medium)_.*//')

    output_dir="$RESULTS_DIR/$scenario"
    mkdir -p "$output_dir"

    echo "--- Running: $scenario (model=$model_name) ---"
    TOTAL=$((TOTAL + 1))

    if /usr/local/bin/julia --threads="$NTHREADS" --project="$JULIA_PROJECT" "$SCRIPT_DIR/fit_julia.jl" \
         "$model_name" "$datafile" "$output_dir" "$NTHREADS" 2>&1 | tee "$output_dir/console.log"; then
        echo "  -> OK"
        PASSED=$((PASSED + 1))
    else
        echo "  -> FAILED (exit code $?)"
        FAILED=$((FAILED + 1))
    fi
    echo ""
done

echo "=== Julia Results: $PASSED/$TOTAL passed, $FAILED failed ==="

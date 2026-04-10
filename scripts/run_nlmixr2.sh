#!/usr/bin/env bash
# Run all nlmixr2 fits via Docker (using the pmx container which has nlmixr2)
# Usage: ./scripts/run_nlmixr2.sh [model_filter]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
EXPERIMENT_DIR="$(dirname "$SCRIPT_DIR")"
DATA_DIR="$EXPERIMENT_DIR/data"
RESULTS_DIR="$EXPERIMENT_DIR/results/nlmixr2"
DOCKER="${DOCKER:-$HOME/.orbstack/bin/docker}"

NTHREADS="${NTHREADS:-1}"
FILTER="${1:-}"

mkdir -p "$RESULTS_DIR"

echo "=== nlmixr2 Benchmark Runner (Docker) ==="
echo "Data dir:    $DATA_DIR"
echo "Results dir: $RESULTS_DIR"
echo "Docker:      $DOCKER"
echo "Threads:     $NTHREADS"
echo ""

# Verify Docker is available
if ! "$DOCKER" info > /dev/null 2>&1; then
    echo "ERROR: Docker is not running. Start Orbstack first."
    exit 1
fi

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

    echo "--- Running: $scenario (model=$model_name) ---"
    TOTAL=$((TOTAL + 1))

    if "$DOCKER" run --rm \
        -v "$EXPERIMENT_DIR/scripts:/scripts:ro" \
        -v "$datafile:/work/data.csv:ro" \
        -v "$output_dir:/work/output" \
        -w /work \
        pmx \
        Rscript /scripts/fit_nlmixr2.R "$model_name" /work/data.csv /work/output "$NTHREADS" \
        2>&1 | tee "$output_dir/console.log"; then
        echo "  -> OK"
        PASSED=$((PASSED + 1))
    else
        echo "  -> FAILED (exit code $?)"
        FAILED=$((FAILED + 1))
    fi
    echo ""
done

echo "=== nlmixr2 Results: $PASSED/$TOTAL passed, $FAILED failed ==="

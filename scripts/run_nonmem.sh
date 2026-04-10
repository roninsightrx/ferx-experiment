#!/usr/bin/env bash
# Run all NONMEM fits via Docker (Orbstack)
# Usage: ./scripts/run_nonmem.sh [model_filter]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
EXPERIMENT_DIR="$(dirname "$SCRIPT_DIR")"
DATA_DIR="$EXPERIMENT_DIR/data"
RESULTS_DIR="$EXPERIMENT_DIR/results/nonmem"
MODEL_DIR="$EXPERIMENT_DIR/models/nonmem"
DOCKER="${DOCKER:-$HOME/.orbstack/bin/docker}"
NONMEM_LIC="${NONMEM_LIC:-$HOME/pmx_devops/licenses/nonmem.lic}"

FILTER="${1:-}"

mkdir -p "$RESULTS_DIR"

echo "=== NONMEM 7.5.1 Benchmark Runner (Docker) ==="
echo "Data dir:    $DATA_DIR"
echo "Results dir: $RESULTS_DIR"
echo "Docker:      $DOCKER"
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

    run_dir="$RESULTS_DIR/$scenario"
    mkdir -p "$run_dir"

    # Copy data file to run directory
    cp "$datafile" "$run_dir/data.csv"

    # Create control stream with correct data path
    sed "s|__DATA_PATH__|/work/data.csv|g" "$MODEL_DIR/${model_name}.ctl" > "$run_dir/run.ctl"

    echo "--- Running: $scenario (model=$model_name) ---"
    TOTAL=$((TOTAL + 1))

    t_start=$(date +%s)
    if "$DOCKER" run --rm \
        -v "$run_dir:/work" \
        -v "$NONMEM_LIC:/opt/NONMEM/nm751/license/nonmem.lic:ro" \
        -w /work \
        pmx \
        /opt/NONMEM/nm751/run/nmfe75 /work/run.ctl /work/run.lst \
        2>&1 | tee "$run_dir/console.log"; then
        t_end=$(date +%s)
        elapsed=$((t_end - t_start))
        echo "  -> OK (${elapsed}s)"
        echo "runtime_seconds=$elapsed" > "$run_dir/timing.txt"
        PASSED=$((PASSED + 1))
    else
        t_end=$(date +%s)
        elapsed=$((t_end - t_start))
        echo "  -> FAILED (exit code $?, ${elapsed}s)"
        echo "runtime_seconds=$elapsed" > "$run_dir/timing.txt"
        FAILED=$((FAILED + 1))
    fi
    echo ""
done

echo "=== NONMEM Results: $PASSED/$TOTAL passed, $FAILED failed ==="

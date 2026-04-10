#!/usr/bin/env bash
# Master orchestration script for NLME benchmarking experiment
#
# Usage:
#   ./scripts/run_all.sh              # Run everything
#   ./scripts/run_all.sh simulate     # Only simulate data
#   ./scripts/run_all.sh julia        # Only run Julia fits
#   ./scripts/run_all.sh ferx         # Only run Rust fits
#   ./scripts/run_all.sh nonmem       # Only run NONMEM fits
#   ./scripts/run_all.sh collect      # Only collect results

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
EXPERIMENT_DIR="$(dirname "$SCRIPT_DIR")"
JULIA_PROJECT="$EXPERIMENT_DIR/../julia-nlme"

STEP="${1:-all}"
export NTHREADS="${NTHREADS:-1}"

cd "$EXPERIMENT_DIR"

echo "=============================================="
echo "  NLME Engine Benchmarking Experiment"
echo "=============================================="
echo "Working directory: $EXPERIMENT_DIR"
echo "Step: $STEP"
echo "Threads: $NTHREADS"
echo ""

# Step 1: Simulate datasets
if [[ "$STEP" == "all" || "$STEP" == "simulate" ]]; then
    echo ">>> Step 1: Simulating datasets..."
    /usr/local/bin/julia --project="$JULIA_PROJECT" scripts/simulate_data.jl
    echo ""
fi

# Step 2: Run Julia fits
if [[ "$STEP" == "all" || "$STEP" == "julia" ]]; then
    echo ">>> Step 2: Running Julia fits..."
    bash scripts/run_julia.sh
    echo ""
fi

# Step 3: Run Rust fits
if [[ "$STEP" == "all" || "$STEP" == "ferx" ]]; then
    echo ">>> Step 3: Running Rust (ferx-nlme) fits..."
    bash scripts/run_ferx.sh
    echo ""
fi

# Step 4: Run NONMEM fits
if [[ "$STEP" == "all" || "$STEP" == "nonmem" ]]; then
    echo ">>> Step 4: Running NONMEM fits..."
    bash scripts/run_nonmem.sh
    echo ""
fi

# Step 5: Run nlmixr2 fits
if [[ "$STEP" == "all" || "$STEP" == "nlmixr2" ]]; then
    echo ">>> Step 5: Running nlmixr2 fits..."
    bash scripts/run_nlmixr2.sh
    echo ""
fi

# Step 6: Collect and compare results
if [[ "$STEP" == "all" || "$STEP" == "collect" ]]; then
    echo ">>> Step 6: Collecting results..."
    /usr/local/bin/julia --project="$JULIA_PROJECT" scripts/collect_results.jl
    echo ""
fi

echo "=============================================="
echo "  Experiment complete!"
echo "=============================================="

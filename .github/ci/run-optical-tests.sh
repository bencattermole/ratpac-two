#!/usr/bin/env bash

set -eo pipefail

LOG_DIR="$GITHUB_WORKSPACE/ci-logs"

mkdir -p "$LOG_DIR"

cd "$GITHUB_WORKSPACE/opaque-tests"

# -----------------------------------------------
# Verify the RATPAC2 environment
# -----------------------------------------------

EXPECTED_RATROOT="$(readlink -f "$GITHUB_WORKSPACE/ratpac-ci")"

check_ratroot() {
    if [[ "$RATROOT" != "$EXPECTED_RATROOT" ]]; then
        echo "ERROR: Incorrect RATPAC2 installation"
        echo "Expected: $EXPECTED_RATROOT"
        echo "Actual:   $RATROOT"
        exit 1
    fi
}

check_ratroot

echo "Using RATPAC2 installation: $RATROOT"
echo "OpaqueLTestSims commit: $(git rev-parse HEAD)"

# -----------------------------------------------
# Compile OpaqueLTestSims
# -----------------------------------------------

echo "Preparing OpaqueLTestSims"

# Determine the project name from the configuration.
if [[ -f config/opaqueltestsims.sh.in ]]; then
    SIM_EXECUTABLE="opaqueltestsims"
elif [[ -f config/slartibartfast.sh.in ]]; then
    SIM_EXECUTABLE="slartibartfast"
else
    echo "ERROR: Cannot identify project configuration"
    exit 1
fi

echo "Simulation executable: $SIM_EXECUTABLE"

make clean

make -j"$(nproc)" SHELL="$(command -v bash)" \
    2>&1 | tee "$LOG_DIR/build-opaqueltestsims.log"

source "./${SIM_EXECUTABLE}.sh"

set -eo pipefail

check_ratroot

echo "OpaqueLTestSims executable:"
command -v "$SIM_EXECUTABLE"

# Report which RATPAC2 installation CMake located.
grep '^Ratpac_DIR:' build/CMakeCache.txt || true

# Verify Python dependencies.
python3 -c "import numpy, awkward, uproot"

# -----------------------------------------------
# Function for running an individual test
# -----------------------------------------------

run_test() {

    local name="$1"
    local macro="$2"
    local output="$3"
    local validator="$4"

    echo
    echo "========================================"
    echo "Running Test $name"
    echo "========================================"

    # Remove any stale simulation output.
    rm -f "$output"

    # Run the simulation.
    if ! "$SIM_EXECUTABLE" "$macro" \
        2>&1 | tee "$LOG_DIR/${name}-simulation.log"; then

        echo "FAIL: Simulation failed for Test $name"
        return 1
    fi

    # Check that the ROOT file was produced.
    if [[ ! -s "$output" ]]; then
        echo "FAIL: Missing or empty ROOT file: $output"
        return 1
    fi

    # Run the corresponding Python validation script.
    if ! python3 "$validator" "$output" \
        2>&1 | tee "$LOG_DIR/${name}-validation.log"; then

        echo "FAIL: Validation failed for Test $name"
        return 1
    fi

    echo "PASS: Test $name"

    # Delete successful simulation outputs.
    rm -f "$output"

    return 0
}

# -----------------------------------------------
# Test A: Rayleigh scattering
# -----------------------------------------------

STATUS=0

run_test \
    "A-scattering" \
    "macros/Workflow/TestA_Scattering.mac" \
    "workflow_scattering.root" \
    "tests/Workflow/test_scattering.py" \
    || STATUS=1

# -----------------------------------------------
# Test B: Fibre transport
# -----------------------------------------------

run_test \
    "B-fibre" \
    "macros/Workflow/TestB_Fibre.mac" \
    "workflow_fibre.root" \
    "tests/Workflow/test_fibre.py" \
    || STATUS=1

# -----------------------------------------------
# Test C: LiquidO
# -----------------------------------------------

run_test \
    "C-liquido" \
    "macros/Workflow/TestC_LiquidO.mac" \
    "workflow_liquido.root" \
    "tests/Workflow/test_liquido.py" \
    || STATUS=1

# -----------------------------------------------
# Final result
# -----------------------------------------------

echo
echo "========================================"

if [[ "$STATUS" -eq 0 ]]; then
    echo "PASS: All optical regression tests passed"
else
    echo "FAIL: One or more regression tests failed"
fi

exit "$STATUS"

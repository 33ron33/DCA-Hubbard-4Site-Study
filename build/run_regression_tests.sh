#!/bin/bash
# Run the source-level regression tests of the three corrections (built by build_dca.sh --tests).
# The MPI tests need up to 6 ranks; run on a compute node (e.g. inside an interactive allocation).
#   BUILD_DIR=<repo>/build-dca build/run_regression_tests.sh
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-$REPO/build-dca}"
U="$BUILD_DIR/unit_tests/test/unit/parallel/mpi_concurrency"
LAUNCH="${MPI_LAUNCH:-mpirun -n}"
$LAUNCH 4 "$U/mpi_accumulated_sign_test"   # correction 3 (also valid on 1 and 3 ranks)
$LAUNCH 4 "$U/mpi_jackknife_test"          # correction 2
$LAUNCH 6 "$U/mpi_collective_sum_test"     # correction 1 (leave-one-out sum) and existing tests
"$BUILD_DIR/unit_tests/test/unit/parallel/no_concurrency/serial_collective_sum_test"

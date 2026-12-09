#!/bin/bash
# Configure and build the corrected DCA++ (main_dca, main_analysis) and, optionally, the
# source-level regression tests of the three corrections.
#
# Usage (from the repository root):
#   export HDF5_ROOT=/path/to/hdf5-with-cxx
#   source build/environment_setup.sh
#   build/build_dca.sh                 # executables in $BUILD_DIR/applications/{dca,analysis}/
#   build/build_dca.sh --tests         # also build the regression tests in $BUILD_DIR/unit_tests
#
# Environment variables (all optional except HDF5_ROOT):
#   DCA_SOURCE  DCA++ source tree            (default: <repo>/DCA++)
#   BUILD_DIR   new, empty build directory   (default: <repo>/build-dca)
#   JOBS        parallel compile jobs        (default: 1, as for the production build)
# The script never reuses or modifies an existing build directory unless it is empty or was
# created by this script.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DCA_SOURCE="${DCA_SOURCE:-$REPO/DCA++}"
BUILD_DIR="${BUILD_DIR:-$REPO/build-dca}"
JOBS="${JOBS:-1}"
TESTS=0
[ "${1:-}" = "--tests" ] && TESTS=1
: "${HDF5_ROOT:?set HDF5_ROOT (HDF5 with C++ bindings)}"

if [ -d "$BUILD_DIR" ] && [ -n "$(ls -A "$BUILD_DIR")" ] && [ ! -f "$BUILD_DIR/.created_by_build_dca_sh" ]; then
  echo "build_dca.sh: $BUILD_DIR exists and was not created by this script; choose a new BUILD_DIR" >&2
  exit 1
fi
mkdir -p "$BUILD_DIR"
touch "$BUILD_DIR/.created_by_build_dca_sh"

COMMON=(-DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$(which mpicc)" -DCMAKE_CXX_COMPILER="$(which mpicxx)"
  -DHDF5_ROOT="$HDF5_ROOT" -DDCA_CLUSTER_SOLVER=CT-AUX -DDCA_LATTICE=square -DDCA_MODEL=tight-binding
  -DDCA_POINT_GROUP=D4 -DDCA_WITH_MPI=ON -DDCA_WITH_CUDA=OFF -DDCA_WITH_THREADED_SOLVER=ON)

# Production executables. The helper targets are built first, one at a time, as in the
# production build (building main_dca directly in a fresh tree can fail on generated headers).
cmake -S "$DCA_SOURCE" -B "$BUILD_DIR" "${COMMON[@]}" -DDCA_BUILD_DCA=ON -DDCA_BUILD_ANALYSIS=ON
for t in cmake_options git_version modules timer signals git_version main_dca git_version main_analysis; do
  echo "== building $t"
  cmake --build "$BUILD_DIR" --target "$t" -j "$JOBS"
done
echo "main_dca:      $BUILD_DIR/applications/dca/main_dca"
echo "main_analysis: $BUILD_DIR/applications/analysis/main_analysis"

if [ "$TESTS" = 1 ]; then
  T="$BUILD_DIR/unit_tests"
  cmake -S "$DCA_SOURCE" -B "$T" "${COMMON[@]}" -DDCA_BUILD_DCA=OFF -DDCA_BUILD_ANALYSIS=OFF \
    -DDCA_WITH_TESTS_FAST=ON -DTEST_RUNNER=mpirun -DMPIEXEC_NUMPROC_FLAG=-n
  for t in mpi_accumulated_sign_test mpi_jackknife_test mpi_collective_sum_test serial_collective_sum_test; do
    echo "== building $t"
    cmake --build "$T" --target "$t" -j "$JOBS"
  done
  echo "Run the tests with build/run_regression_tests.sh (needs 6 MPI ranks; use a compute node)."
fi

#!/bin/bash
# Environment for building and running the DCA++ executable used in this study.
# Source this file:  source build/environment_setup.sh
#
# The module names are those of the University of Tennessee ISAAC cluster, where the production
# build was made (see build_provenance.json). On another system, set DCA_SKIP_MODULES=1 and provide
# the compilers and libraries yourself; only the variables below are used by build_dca.sh.
#
# Required: HDF5_ROOT must point to an HDF5 installation with C++ bindings (the study used
# HDF5 1.14.5 configured with --enable-cxx). Set it before sourcing, e.g.
#   export HDF5_ROOT=/path/to/hdf5-1.14.5-cxx

if command -v module >/dev/null 2>&1 && [ "${DCA_SKIP_MODULES:-0}" != "1" ]; then
  module purge
  module load gcc/13.4.0 openmpi/4.1.8-gcc13 cmake/3.30.5-gcc fftw/3.3.11-gcc13 openblas/0.3.12
fi

if [ -z "${HDF5_ROOT:-}" ]; then
  echo "environment_setup.sh: please set HDF5_ROOT to an HDF5 installation with C++ bindings" >&2
  return 1 2>/dev/null || exit 1
fi
export PATH="$HDF5_ROOT/bin:$PATH"
export LD_LIBRARY_PATH="$HDF5_ROOT/lib:${LD_LIBRARY_PATH:-}"
export CMAKE_PREFIX_PATH="$HDF5_ROOT:${CMAKE_PREFIX_PATH:-}"

# One thread per MPI rank, as in the production runs.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

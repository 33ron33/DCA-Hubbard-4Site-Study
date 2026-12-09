# Building the corrected DCA++

The calculations used the CT-AUX solver of DCA++ with the corrections described in `../DCA++/MODIFICATIONS.md`,
built as a CPU-only MPI application. `build_provenance.json` records the toolchain and the CMake options of the
production executable.

## Requirements

| Component | Version used |
|---|---|
| C/C++ compiler | GCC 13.4.0 (C++17) |
| MPI | OpenMPI 4.1.8 (`mpicc`/`mpicxx` wrappers; jobs launched with `srun --mpi=pmix`) |
| CMake | 3.30.5 |
| HDF5 | 1.14.5 with C++ bindings (`--enable-cxx`) |
| FFTW | 3.3.11 |
| BLAS/LAPACK | OpenBLAS 0.3.12 |

## Build on ISAAC (University of Tennessee)

```bash
export HDF5_ROOT=/path/to/hdf5-1.14.5-cxx       # your HDF5 installation with C++ bindings
source build/environment_setup.sh                # loads the modules listed in build_provenance.json
build/build_dca.sh                               # -> build-dca/applications/dca/main_dca
build/build_dca.sh --tests                       # optional: also the regression tests (build-dca/unit_tests)
```

Compilation takes about 5 minutes for `main_dca` and `main_analysis`. Both are compiled one target at a time
(`JOBS=1`), as for the production build.

## Build on another system

1. Provide the libraries above (other recent versions of GCC, OpenMPI, FFTW and a BLAS/LAPACK implementation
   should work, but only the versions above were used).
2. Set `HDF5_ROOT`, put `mpicc`/`mpicxx` and `cmake` on `PATH`, and run
   `DCA_SKIP_MODULES=1 source build/environment_setup.sh` (skips the ISAAC `module` commands).
3. Run `build/build_dca.sh`. `BUILD_DIR` selects a new build directory (default `build-dca/`), `JOBS` the number of
   parallel compile jobs, `DCA_SOURCE` the source tree (default `DCA++/`).

The CMake options are listed in `cmake_options.txt`:

```text
-DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx -DHDF5_ROOT=$HDF5_ROOT
-DDCA_BUILD_DCA=ON -DDCA_BUILD_ANALYSIS=ON -DDCA_CLUSTER_SOLVER=CT-AUX -DDCA_LATTICE=square
-DDCA_MODEL=tight-binding -DDCA_POINT_GROUP=D4 -DDCA_WITH_MPI=ON -DDCA_WITH_CUDA=OFF -DDCA_WITH_THREADED_SOLVER=ON
```

## Regression tests

`build/build_dca.sh --tests` builds the tests of the three corrections, and `build/run_regression_tests.sh`
runs them. The MPI tests need up to 6 ranks, so run them on a compute node (for example inside an interactive
allocation; set `MPI_LAUNCH="srun -n"` if `mpirun` is not available).

| Check | Status |
|---|---|
| Historical regression tests of the production executable (2026-12-07, compute node) | 42/42 passed; a numerical regression against an independently built executable with the same corrections gave bitwise-equal non-timing outputs |
| Executable built from this repository's source (2026-12-09, login node) | compilation successful (`main_dca`, `main_analysis`, tests) |
| Serial test `serial_collective_sum_test` (new build) | 6/6 passed |
| `mpi_accumulated_sign_test` on one rank (new build) | 6/6 passed |
| Multi-rank tests (`mpi_accumulated_sign_test` on 3–4 ranks, `mpi_jackknife_test`, `mpi_collective_sum_test`) on the new build | **not performed** |
| Numerical QMC validation of the new executable against the production results | **not performed** |

The executable built from this repository is not byte-identical to the production executable: it has the same
size but a different checksum (build paths, time stamps and git metadata are embedded), and the 511 source files
it compiles are byte-identical to those of the production build. Monte Carlo results from another build,
compiler, MPI library or machine are expected to agree with the published results within statistical
uncertainty, not bitwise; this has not been tested for the new build.

## Upstream test data

The upstream DCA++ repository contains 46 HDF5 reference files (about 175 MB) that are used only by upstream
DCA++ tests. They are omitted from this repository and listed, with size, sha256 and git blob id, in
`../DCA++/UPSTREAM_TEST_DATA_OMITTED.tsv`. Three small HDF5 inputs that CMake needs at configure time are kept
(`test/system-level/dca/initial_sigma.hdf5` and two files in `test/integration/statistical_tests/square_lattice/`).
These test fixtures are unrelated to the raw production output of the study, which is not distributed (see
`../calculations/README.md`).

To restore the omitted files:

```bash
build/restore_upstream_test_data.sh                # download from github.com/CompFUSE/DCA at 1377e599, verify sha256
build/restore_upstream_test_data.sh --git DIR      # or: read them from a local clone of CompFUSE/DCA
build/restore_upstream_test_data.sh --check        # report which files are present and verified
```

The script writes only the 46 listed paths below `DCA++/test/`, checks size and sha256 before installing each
file, leaves an existing file with a different checksum unchanged (unless `--force`), and changes no other file.
The restored files match `*.hdf5` in `.gitignore` and are not added to the repository.

Neither `main_dca` nor the regression tests of the corrections (`run_regression_tests.sh`) need them. They are
read by the following upstream tests (by source file; none of these is part of the study's verification):

| Upstream test source (under `DCA++/test/`) | Omitted files it reads |
|---|---|
| `integration/cluster_solver/ctaux/bilayer_lattice/Nc1_{interband,intraband,intra_plus_interband}/*.cpp` | `data.ED.hdf5` (and check files) in the `Nc1_*` directories |
| `integration/cluster_solver/ctaux/square_lattice/Nc4_nn/square_lattice_Nc4_nn.cpp` | `data.ED.hdf5`, `check.data.QMC.hdf5` |
| `integration/cluster_solver/ctaux/square_lattice/Nc4_onSite_plus_nn/square_lattice_Nc4_onSite_plus_nn.cpp` | `data.ED.hdf5`, `check_data.QMC.hdf5` |
| `integration/cluster_solver/ctint/ctint_{fe_as,hund_lattice,square_lattice,square_lattice_tp}_test.cpp` | `*_baseline.hdf5` in that directory |
| `integration/cluster_solver/ss_ct_hyb/NiO_no_change_test.cpp` | `NiO_baseline.hdf5`, `NiO_coarse_grained.hdf5` |
| `integration/cluster_solver/stdthread_qmci/stdthread_ctaux_tp_test.cpp`, `stdthread_ctint_cluster_solver_{shared,nonshared}_test.cpp` | `stdthread_*_baseline.hdf5` |
| `integration/coarsegraining/coarsegraining_test.cpp` | `coarsegraining_dca{,_plus}_baseline.hdf5` |
| `integration/phys/lattice_mapping/lattice_mapping_sp_test.cpp` | `lattice_mapping_sp_test_baseline.hdf5` |
| `integration/statistical_tests/FeAs/ctint_fe_as_validation_stattest.cpp` | `ed_check.hdf5` |
| `integration/statistical_tests/bilayer_lattice/*_stattest.cpp` | `data.ed.hdf5`, `hund_data.ed.hdf5`, `verification_covariance_input.hdf5` |
| `integration/statistical_tests/real_materials/NiO_stattest{,_gs}.cpp` | `NiO_coarse_grained.hdf5`, `NiO_covariance_input.hdf5` |
| `system-level/analysis/*/analysis_*_test.cpp` | `dca_tp.hdf5` and `check.hdf5` in each test directory |
| `system-level/dca/ctint_sp_DCA_mpi_thread_test.cpp`, `dca_sp_DCA+_{mpi,mpi_cuda,thread}_test.cpp` | `baseline_ctint_sp_DCA_mpi_thread_test.hdf5`, `check_data.dca_sp_DCA+_{mpi,thread}_test.hdf5` |
| `unit/io/reader_test.cpp` | `vector.hdf5` |
| `unit/phys/dca_step/cluster_solver/shared_tools/accumulation/tp/tp_accumulator_test.cpp`, `tp_accumulator_singleband_test.cpp`, `tp_accumulator_test_complex.cpp` | the corresponding `*_baseline.hdf5` |

Five listed files are not read by name by any test source at this revision
(`integration/cluster_solver/ctint/square_lattice_result_gpu.hdf5`,
`integration/cluster_solver/stdthread_qmci/gpu/threaded_ctaux_input.hdf5`,
`unit/math/function_transform/check.hdf5`, and `check_data.QMC.hdf5` in `ctaux/square_lattice/Nc4_nn/` and
`ctaux/bilayer_lattice/Nc1_intraband/`); they are restored for completeness. Many of these tests need CT-INT, CUDA or other build options than those used here.
Running them was not part of this study.

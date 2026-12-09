# Local modifications of DCA++ in this repository

This directory contains the DCA++ source used for all calculations of the study. The distributed DCA++ source
is based on upstream revision 1377e599 and incorporates three local corrections to the MPI jackknife and
accumulated-sign normalization procedures. These modifications are documented in the accompanying patch and
validated through the recorded regression tests. This is not an official DCA++ release, and the modifications
have not been reviewed or accepted by the DCA++ developers. The original DCA++ authorship, copyright notices,
license and citation information are unchanged.

| | |
|---|---|
| Upstream repository | https://github.com/CompFUSE/DCA |
| Upstream revision | `1377e599f7463f01511d200d6c360767c50a9430` (master, 2026-09-25, merge of pull request #377) |
| License | BSD 3-Clause, see `LICENSE` (copyright ETH Zurich and UT-Battelle, LLC); attribution in `ATTRIBUTIONS.md`, `CITATION.md`, `CONTRIBUTORS.md` |
| Local changes | `LOCAL_MODIFICATIONS.patch` (9 files) |
| Omitted upstream files | 46 HDF5 test baselines, listed with size, sha256 and git blob id in `UPSTREAM_TEST_DATA_OMITTED.tsv`; restore with `../build/restore_upstream_test_data.sh` (see `../build/README.md`) |

`git checkout 1377e599`, `git apply LOCAL_MODIFICATIONS.patch` and removal of the files listed in
`UPSTREAM_TEST_DATA_OMITTED.tsv` reproduce this directory exactly (verified file by file).

## Corrections used in the study

The additional fixed-bath calculations use jackknife error estimation (`JACK_KNIFE`) on 4 MPI ranks. The three
local corrections concern this multi-rank procedure:

1. **Leave-one-out MPI summation** (`include/dca/parallel/mpi_concurrency/mpi_collective_sum.hpp`).
   `leaveOneOutSum` now removes the local rank's contribution, so each rank holds the leave-one-out sum.
2. **Jackknife variance prefactor** (same file). `jackknifeError` uses (N−1)/N for leave-one-out estimates
   instead of 1/[N(N−1)].
3. **Accumulated-sign normalization** (`include/dca/phys/dca_step/cluster_solver/ctaux/ctaux_cluster_solver.hpp`,
   new helper `.../ctaux/full_accumulated_sign.hpp`). Observables accumulated as full sums over ranks (equal-time
   G(r,τ), charge and magnetic cluster moments, d-wave pair correlator) and the printed average sign are
   normalized by the full accumulated sign; the leave-one-out sign continues to normalize the leave-one-out
   measurements.

Regression tests: `test/unit/parallel/mpi_concurrency/mpi_collective_sum_test.cpp` (updated expectations),
`mpi_jackknife_test.cpp` and `mpi_accumulated_sign_test.cpp` (new), registered in
`test/unit/parallel/mpi_concurrency/CMakeLists.txt`.

At half filling the average sign is one, and the regular DCA iterations use error mode `NONE`, so the
self-energy and Green's function data shown in the report do not depend on these corrections.

## Additional changes without effect on the calculations

Two headers compiled into `main_dca` contain additive accessor methods that came with the source snapshot
(they were written for an external single-iteration solver that is not part of this study). They are kept so
that every compiled file is identical to the source of the production executable. No code in `main_dca` calls
them.

- `include/dca/math/random/std_random_wrapper.hpp`: `writeState` / `readState` (text serialization of the
  random-number generator state).
- `include/dca/phys/dca_step/cluster_solver/stdthread_qmci/stdthread_qmci_cluster_solver.hpp`:
  `randomNumberGenerators()` / `walkerConfigurations()` accessors.

## Checksums (sha256)

| File | Upstream 1377e599 | This repository |
|---|---|---|
| `include/dca/parallel/mpi_concurrency/mpi_collective_sum.hpp` | ce67f42a3ffe72769148c0e1f9ad50eee7b55254a525b76f0e00242d578a4f55 | 0f8c28d65d4470ca5e987eb328b5cefee798894a5631724817a52d05b310863b |
| `include/dca/phys/dca_step/cluster_solver/ctaux/ctaux_cluster_solver.hpp` | 47b1cda738b4e138a29f44081e0ca6683ffe8048f027ae4ea45e849e2798a6c7 | 9bcdb0dc29a09657b9f39e7ff792de2c317243cca8aa043927e7f698bed3e4dd |
| `include/dca/phys/dca_step/cluster_solver/ctaux/full_accumulated_sign.hpp` | (new file) | a53b1d96093e083f0148f508bfad28fa804c998b994ff9a2572c3a380ad8981d |
| `include/dca/math/random/std_random_wrapper.hpp` | f4ef53348e442ef4e2ae23553f908c8ad87608ac12b8d274425a170cf8403594 | fbdb63f05e2ed5e65a53dc65d5b9b18f4521071ebbd1a6a8cae804ef4b1bdde9 |
| `include/dca/phys/dca_step/cluster_solver/stdthread_qmci/stdthread_qmci_cluster_solver.hpp` | d4e6794229877bbe8cea12c167516be0296d37cc587a3f3b826ea2a3e68a4531 | e3fc4b2523bea3f8ba5e5ec778e38d3485a2d392dcb2c1ea4524e425da514d61 |
| `test/unit/parallel/mpi_concurrency/CMakeLists.txt` | 306c85f33e6c654c14e6956a46fa6747b2782a0901718e89f10150f6b7bc2eaa | 50bd9212883f71974acbeb0d22253edb75f77dcd9a6f03e9bb6998cf26aac429 |
| `test/unit/parallel/mpi_concurrency/mpi_collective_sum_test.cpp` | 3341e07811a470325851709ba1dc3dac270f85a155459e86723b623fec2f1b7d | e9bca2b67c3b6375191caf73cbaef3c09df7bdcbbfd5b60b8a8d7b1e26f41c76 |
| `test/unit/parallel/mpi_concurrency/mpi_jackknife_test.cpp` | (new file) | d83b514ca0ec01501bc4b32ddaad140910b7e1289c72e3a0f323ed746d9695ad |
| `test/unit/parallel/mpi_concurrency/mpi_accumulated_sign_test.cpp` | (new file) | 18692d72906447b9223c42a39ab2d0f9bfcc3c69a9b3f4eeedbb6a3217b8a025 |

All 511 repository files compiled into the production executable and its regression tests (from the compiler
dependency records of that build) are byte-identical to the files in this directory.

## Test record

| Test | Where | Result |
|---|---|---|
| Unit tests of the three corrections, production build (accumulated-sign 6/6 on 4, 3 and 1 ranks; jackknife 9/9 on 4 ranks; MPI collective sum 9/9 on 6 ranks; serial collective sum 6/6) | compute node, 2026-12-07 | 42/42 passed |
| Numerical regression of the production executable against an independently built executable with the same corrections (4A input, 4 ranks, JACK_KNIFE) | compute node, 2026-12-07 | all non-timing HDF5 datasets bitwise equal |
| Build of this directory with `build/build_dca.sh --tests` | login node, 2026-12-09 | `main_dca`, `main_analysis` and the four test executables built |
| `serial_collective_sum_test`; `mpi_accumulated_sign_test` on 1 rank (this directory's build) | login node, 2026-12-09 | 6/6 and 6/6 passed |
| Multi-rank tests of this directory's build | — | not performed (needs a compute-node allocation; see `build/run_regression_tests.sh`) |
| Numerical QMC validation of this directory's build | — | not performed |

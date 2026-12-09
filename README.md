# Nonlocal Correlations in the Hubbard Model: Dynamical Cluster Approximation

Companion repository for the PHYS 593 Independent Study report of **Rohan Nain** (Department of Physics and
Astronomy, University of Tennessee, Knoxville; supervisor: Prof. Steven Johnston), December 10, 2026.

**Report:** [`report/PHYS_593_Independent_Study.pdf`](report/PHYS_593_Independent_Study.pdf)

We study the half-filled two-dimensional Hubbard model with the four-site dynamical cluster approximation (DCA),
using the continuous-time auxiliary-field (CT-AUX) quantum Monte Carlo solver of DCA++. The interaction strength
is swept from U/t = 2 to 8, upward and downward, at βt = 25. This repository contains the DCA++ source used, the
build and run scripts, the records of all 14 production calculations, the numerical data, and the scripts that
reproduce the report figures.

## Contents

1. [Project overview](#1-project-overview)
2. [Physical motivation](#2-physical-motivation)
3. [Hubbard model](#3-hubbard-model)
4. [Four-site DCA cluster](#4-four-site-dca-cluster)
5. [Method: DCA with CT-AUX](#5-method-dca-with-ct-aux)
6. [Parameters](#6-parameters)
7. [Interaction sweeps](#7-interaction-sweeps)
8. [Main results](#8-main-results)
9. [Repository structure](#9-repository-structure)
10. [Building DCA++](#10-building-dca)
11. [Running the calculations](#11-running-the-calculations)
12. [Reproducing the figures](#12-reproducing-the-figures)
13. [Verification performed](#13-verification-performed)
14. [Numerical limitations](#14-numerical-limitations)
15. [References](#15-references)
16. [Acknowledgments](#16-acknowledgments)
17. [License and citation](#17-license-and-citation)

## 1. Project overview

The study asks how the self-energy and Green's function in each momentum sector of a four-site cluster change
with U at fixed temperature, and what changes compared with single-site dynamical mean-field theory (DMFT) once
the self-energy can depend on momentum. From the cluster quantities we extract the low-energy spectral weight,
a quasiparticle-weight estimate, a measure of momentum differentiation, the momentum occupations and the double
occupancy.

Two levels of reproduction are supported:

- **Figures from the published data** (`plotting/make_report_figures.py`): needs only Python and LaTeX.
- **Repeating the Monte Carlo calculations** (`build/`, `calculations/`): needs an MPI cluster; results are
  expected to agree with the published ones within statistical uncertainty, not bitwise (not yet tested with a
  newly built executable; see Section 13).

## 2. Physical motivation

When the on-site repulsion U becomes comparable to the bandwidth, electrons can localize and form a Mott
insulator even where band theory predicts a metal. DMFT maps the lattice onto a single impurity in a
self-consistent bath and treats local correlations exactly, but its self-energy is momentum independent. In two
dimensions, short-range antiferromagnetic correlations between neighbouring sites are strong. The DCA embeds a
cluster of N_c sites instead of a single site, so the self-energy acquires a momentum dependence with one value
per Brillouin-zone patch. This study is a first step toward replacing the cluster solver with a neural-network
surrogate, as developed earlier for single-site DMFT [5].

## 3. Hubbard model

Single-band Hubbard model on the square lattice in particle-hole symmetric form,

$$
\hat H = -t \sum_{\langle ij\rangle,\sigma} \left(\hat c^\dagger_{i\sigma}\hat c_{j\sigma} + \mathrm{h.c.}\right)
+ U\sum_i \left(\hat n_{i\uparrow}-\tfrac12\right)\left(\hat n_{i\downarrow}-\tfrac12\right),
\qquad \epsilon_{\mathbf k} = -2t(\cos k_x + \cos k_y),
$$

with nearest-neighbour hopping t = 1 (energy unit), t′ = 0, bandwidth W = 8t, half filling ⟨n⟩ = 1 and μ = 0 in
this convention (μ = U/2 in the conventional form). Only normal, paramagnetic solutions are considered.

## 4. Four-site DCA cluster

<p align="center"><img src="figures/Fig04_Cluster_Geometry.png" width="700" alt="Four-site cluster and momentum patches"></p>

The 2×2 (4A) cluster with superlattice vectors A₁ = (2,0), A₂ = (0,2) has the cluster momenta Γ = (0,0),
X₁ = (0,π), X₂ = (π,0) and M = (π,π) (report Fig. 4). It is the smallest cluster with the full square-lattice
symmetry that contains the X points, which lie on the noninteracting Fermi surface at half filling.
Particle-hole symmetry gives Σ_c(K+Q, iωₙ) = −Σ_c*(K, iωₙ) with Q = (π,π), and fourfold symmetry gives
Σ_c(X₁) = Σ_c(X₂); together, Re Σ_c vanishes at X, and only Σ_c(Γ) and Im Σ_c(X₁) are independent.

## 5. Method: DCA with CT-AUX

The Brillouin zone is divided into N_c patches around the cluster momenta K, and the self-energy is taken
constant within each patch. In iteration m, the coarse-grained Green's function
Ḡ(K, iωₙ) = (N_c/N) Σ_{k∈P_K} [iωₙ + μ − ε_k − Σ_c(K, iωₙ)]⁻¹ defines the cluster Weiss field
𝒢₀⁻¹ = Ḡ⁻¹ + Σ_c; CT-AUX computes the cluster Green's function G_c, and Dyson's equation gives the new
self-energy Σ_c = 𝒢₀⁻¹ − G_c⁻¹ (report Fig. 3).

CT-AUX [6] expands the partition function in the interaction, decouples each vertex with an auxiliary Ising
field (expansion parameter K = 1), and samples configurations with the Metropolis–Hastings algorithm in
continuous imaginary time. At half filling the average sign is one. The calculations use the DCA++
implementation [7]. The distributed DCA++ source is based on upstream revision 1377e599 and incorporates three
local corrections to the MPI jackknife and accumulated-sign normalization procedures. These modifications are
documented in the accompanying patch and validated through the recorded regression tests
(`DCA++/MODIFICATIONS.md`).

## 6. Parameters

| Parameter | Value |
|---|---|
| Cluster | 4A, N_c = 4 |
| Hopping | t = 1, t′ = 0 |
| Filling, chemical potential | ⟨n⟩ = 1, μ = 0 |
| Temperature | βt = 25 (T/t = 0.04) |
| Interaction | U/t = 2, 3, 4, 5, 6, 7, 8 |
| Positive Matsubara frequencies | 1024 |
| Imaginary-time intervals | 1024 |
| Single-particle host grid | 8 × 8 (coarse-graining k-mesh recursion 6) |
| MPI ranks × walkers | 4 × 1 |
| Warm-up sweeps per walker | 20,000 |
| Measurements per iteration | 100,000 (25,000 per rank) |
| Self-energy mixing | 1.0 |
| Convergence tolerance | 0.005 (native L2 measure, report Eq. 26) |
| Maximum regular DCA iterations | 15 |

The complete input settings, identical in all calculations apart from U, seeds and paths, are listed in
`calculations/README.md`.

## 7. Interaction sweeps

Each sweep starts from Σ_c = 0: ascending U/t = 2 → 3 → … → 8, descending U/t = 8 → 7 → … → 2. At every point:

1. **Regular DCA calculation**: the self-consistency loop runs until the native measure
   L2 = (1/N_c) [Σ_{K,σ} |Σ_c^{(m+1)}(K, iω₀) − Σ_c^{(m)}(K, iω₀)|²]^{1/2} is below 0.005 or 15 iterations are
   done. **All observables in the report come from the final regular iteration.**
2. **Additional fixed-bath calculation**: one CT-AUX run with the Weiss field built from the final regular
   self-energy and kept fixed, a new random seed, the same measurement and warm-up budget, jackknife error
   estimation and additional imaginary-time measurements.
3. **Initialization of the next point** from the self-energy of the additional calculation.

The additional fixed-bath calculation supplies the self-energy used to initialize the next interaction strength
and provides statistical estimates for numerical validation (`validation/`). The physical observables plotted in
the report, and the files in `data/`, are obtained exclusively from the final regular DCA iteration.

| U/t | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| Ascending: iterations | 2 | 2 | 6 | 15 | 15 | 15 | 15 |
| Descending: iterations | 2 | 3 | 15 | 15 | 15 | 15 | 15 |

Five calculations satisfied the native convergence criterion: U/t = 2, 3, 4 (ascending) and U/t = 2, 3
(descending). Nine calculations reached the maximum of 15 regular DCA iterations without satisfying the native
absolute convergence criterion. These comprise both sweeps at U/t ≥ 5 and the descending sweep at U/t = 4
(150 regular iterations in total). See Section 14.

## 8. Main results

<p align="center"><img src="figures/Fig06_Self_Energy.png" width="760" alt="Cluster self-energy"></p>

**Momentum-dependent self-energy** (report Fig. 6). At Γ, Im Σ_c grows smoothly with U. At X₁, the
low-frequency self-energy changes qualitatively between U/t = 4 and 5 and then becomes pole-like, growing toward
the lowest Matsubara frequency (|Im Σ_c(X₁, iω₀)| ≈ 13 t at U/t = 5 and ≈ 60 t at U/t = 8), as expected when a gap
opens at the Fermi level in this sector. Re Σ_c(X₁) vanishes by symmetry.

<p align="center">
<img src="figures/Fig08_Low_Energy_Spectral_Weight_X1.png" width="420" alt="Low-energy spectral weight at X1">
<img src="figures/supplementary/FigS2_Momentum_Differentiation.png" width="420" alt="Momentum differentiation">
</p>

**Low-energy spectral weight** (report Fig. 8). W_X₁ = −βG_c(X₁, β/2), obtained from the imaginary-time cluster
Green's function (supplementary Fig. S1) and a measure of the spectral weight within a
few T of the Fermi level, decreases from ≈ 1.7/t at U/t = 2 to ≈ 1.0/t at U/t = 4 and is strongly suppressed
(essentially zero) for U/t ≥ 5 in both sweeps. Together with the pole-like self-energy, this indicates that the
X sector changes from metallic to insulating between U/t = 4 and 5 at this temperature. With a U grid of 1t,
a single temperature and a four-site cluster, this is not a determination of a thermodynamic critical
interaction strength. The quasiparticle-weight estimate Z_X from the lowest Matsubara frequency (report Fig. 9) falls
from ≈ 0.8 to ≈ 0.2 between U/t = 2 and 4 and is close to zero above.

**Momentum differentiation** (supplementary Fig. S2). D_Σ(iω₀), the root-mean-square deviation of Σ_c(K, iω₀) from its
local part (the size of the nonlocal self-energy, zero in single-site DMFT), is small for U/t ≤ 4 and grows
strongly for U/t ≥ 5, dominated by the large Im Σ_c at X₁. The Γ sector changes only gradually over the whole
range.

**Occupations and double occupancy** (report Figs. 10, 11). The spin-summed patch occupation n_Γ decreases from
≈ 1.97 at U/t = 2 to 1.65–1.67 at U/t = 8, while n_M increases correspondingly (n_Γ + n_M = 2, n_X = 1 by symmetry):
the occupations of Γ and M move toward one and the momentum distribution flattens. The double occupancy decreases
from ≈ 0.20 to ≈ 0.05 (0.25 for uncorrelated electrons), with nearly identical values in the two sweeps,
consistent with the formation of local moments.

For comparison, single-site DMFT on the Bethe lattice at the same βt [5] has its Mott transition near
U_c ≈ 1.2 W, whereas the X sector of the four-site DCA becomes insulating near U ≈ 0.5–0.6 W. The lattices
differ, so this is only a rough indication that short-range correlations shift the insulating behaviour to
weaker coupling.

The repository contains all 11 figures appearing in the independent study report, together with two additional
scientific figures showing the imaginary-time cluster Green's function and momentum differentiation. The
supplementary figures and their underlying numerical data are provided to facilitate further investigation and
reproducibility.

Report figures: [1](figures/Fig01_DMFT_Mapping.pdf) · [2](figures/Fig02_DCA_Mapping.pdf) ·
[3](figures/Fig03_DCA_Self_Consistency.pdf) · [4](figures/Fig04_Cluster_Geometry.pdf) ·
[5](figures/Fig05_Interaction_Sweeps.pdf) · [6](figures/Fig06_Self_Energy.pdf) ·
[7](figures/Fig07_Greens_Function.pdf) · [8](figures/Fig08_Low_Energy_Spectral_Weight_X1.pdf) ·
[9](figures/Fig09_Quasiparticle_Renormalization.pdf) · [10](figures/Fig10_Momentum_Occupation.pdf) ·
[11](figures/Fig11_Double_Occupancy.pdf). Supplementary:
[S1](figures/supplementary/FigS1_Imaginary_Time_Greens_Function.pdf) ·
[S2](figures/supplementary/FigS2_Momentum_Differentiation.pdf) (index: `figures/README.md`).

## 9. Repository structure

```text
DCA++/          DCA++ source (upstream 1377e599 with local corrections; MODIFICATIONS.md, LOCAL_MODIFICATIONS.patch)
build/          build_dca.sh, environment_setup.sh, run_regression_tests.sh, restore_upstream_test_data.sh,
                cmake_options.txt, build_provenance.json
calculations/   dca_sweep.py (runner), tests/, templates/, calculation_summary.csv, record_provenance.csv,
                interaction_up/U2…U8/, interaction_down/U8…U2/  (inputs, Slurm scripts and output, run summaries)
data/           Σ_c and G_c on all Matsubara frequencies, G_c(τ), observables vs U, cluster geometry, provenance
plotting/       report_data.py, make_report_figures.py, extract_observables.py, requirements.txt
figures/        the 11 report figures (PDF + PNG/JPEG), supplementary/ (Figs. S1, S2), index, checksums
validation/     convergence and consistency tables, summarize_validation.py
report/         the report (PDF)
LICENSE         licensing map; license texts in LICENSES/ (BSD 3-Clause, CC BY 4.0)
```

## 10. Building DCA++

```bash
export HDF5_ROOT=/path/to/hdf5-with-cxx      # HDF5 1.14.5 with C++ bindings was used
source build/environment_setup.sh            # ISAAC modules: GCC 13.4.0, OpenMPI 4.1.8, CMake 3.30.5, FFTW 3.3.11, OpenBLAS 0.3.12
build/build_dca.sh                           # -> build-dca/applications/dca/main_dca
build/build_dca.sh --tests                   # also the source-level regression tests
```

CT-AUX, square lattice, D4 point group, MPI on, CUDA off, threaded solver on, Release (`-O3`). See
`build/README.md` for other systems and `build/build_provenance.json` for the production toolchain.

## 11. Running the calculations

```bash
export DCA_EXECUTABLE=$PWD/build-dca/applications/dca/main_dca DCA_SLURM_ACCOUNT=<account> DCA_SLURM_PARTITION=<partition>
python calculations/dca_sweep.py prepare-chain 4A up            # prepare the ascending sweep (submits nothing)
python calculations/dca_sweep.py submit-chain 4A up --dry-run   # check only
python calculations/dca_sweep.py submit-chain 4A up             # submit 7 dependent Slurm jobs
python calculations/dca_sweep.py prepare-chain 4A down && python calculations/dca_sweep.py submit-chain 4A down
python calculations/dca_sweep.py resume-chain 4A up             # after an interruption
```

The production runs took from 2 minutes (U/t = 2) to 5 hours (U/t = 8) per point on 4 cores, about 106
core-hours for both sweeps. The records of the
published runs (inputs, seeds, Slurm scripts and output, DCA++ output, iteration counts, convergence values,
initialization) are in `calculations/interaction_*/U*/`; see `calculations/README.md`. The raw HDF5 output of
the production runs is not distributed; it is kept in the author's research archive and identified by sha256 in
`calculations/calculation_summary.csv`. The only HDF5 files in this repository are three small DCA++ test inputs
under `DCA++/test/`; 46 further upstream test files are omitted and can be restored with
`build/restore_upstream_test_data.sh` (`build/README.md`).

## 12. Reproducing the figures

```bash
pip install -r plotting/requirements.txt                       # numpy, matplotlib (+ h5py for new runs); LaTeX needed
python plotting/make_report_figures.py                         # Figures 4, 6-11, S1, S2 into plotting/output/
python plotting/extract_observables.py --calculations runs/results_index.csv --out my_data   # from new DCA++ runs
```

From the distributed data the script reproduces the nine data figures exactly (byte-identical PNG files with the
package versions in `requirements.txt`). Figures 1, 2, 3 and 5 are schematics supplied as files.

## 13. Verification performed

| Check | Status |
|---|---|
| Source equivalence | the 511 source files compiled into the production executable are byte-identical to those in `DCA++/` |
| Historical regression tests (production executable) | 42/42 passed |
| Independent compilation from this repository | successful |
| New build: serial tests | 6/6 passed |
| New build: one-rank accumulated-sign tests | 6/6 passed |
| New build: multi-rank regression tests | not performed |
| New build: independent numerical QMC validation | not performed |
| Runner tests (`calculations/tests/`) | 27/27 passed; the 28 published inputs and seeds are regenerated |
| Independent numerical figure reproduction (Figures 4, 6–11, S1, S2) | 9/9 passed: PNG files byte-identical, PDF files identical except for the creation date |
| Upstream test-data restoration | 46/46 files verified by sha256 |

The newly compiled executable is not bitwise identical to the production executable (`build/README.md`).

## 14. Numerical limitations

- **Finite cluster, single temperature.** Four momenta cannot distinguish the nodal point (π/2, π/2) from the
  antinodal region, so momentum-selective (pseudogap) physics seen in larger clusters [10] is not accessible.
  All results are at βt = 25 with a U grid of 1t.
- **Spectral-weight indicator.** W_K probes a window of a few T around the Fermi level; it is not the
  real-frequency spectral function (no analytic continuation was done).
- **Convergence.** The tolerance 0.005 is absolute. Nine calculations reached the maximum of 15 regular DCA
  iterations without satisfying the native absolute convergence criterion: both sweeps at U/t ≥ 5 and the
  descending sweep at U/t = 4. For U/t ≥ 5, |Im Σ_c(X₁, iω₀)| is 13–65 t and the Monte Carlo noise of
  Σ_c(X, iω₀) exceeds the tolerance, so L2 saturates. The strong-coupling calculations generally exhibit
  late-iteration stabilization, although residual sampling and self-consistency uncertainties remain: the
  relative change of Σ_c(K, iω₀) over the last five iterations is 1.0–2.2 % (6.2 % for ascending U/t = 7),
  comparable to the converged weak-coupling points (1.5–3.4 %), and the final values of Im Σ_c(X₁, iω₀), n_Γ
  and D differ from their last-five-iteration means by ≤ 1.5 %, ≤ 0.1 % and ≤ 0.6 %. The descending U/t = 4
  calculation, close to the change of the X sector, still drifts systematically in its final iterations
  (relative change 12 %, Im Σ_c(X₁, iω₀) 19 % from its last-five-iteration mean). None of these nine
  calculations is claimed to be statistically converged (`validation/`).
- **Statistical uncertainty.** No error bars are shown. Iteration-to-iteration scatter is not a Monte Carlo
  error estimate and underestimates the uncertainty. The differences between the two sweeps at U/t = 7 and 8
  cannot be separated from Monte Carlo and self-consistency uncertainty. They are not interpreted as hysteresis;
  with the present data, hysteresis is neither established nor ruled out.
- **Consistency checks.** The density stays at 1 (to 10⁻¹²), the average sign is 1, and the particle-hole,
  spin, X₁/X₂ and frequency-conjugation relations hold to round-off; these relations are partly imposed by
  DCA++ and are not tests of convergence. The high-frequency self-energy follows Σ_c(K, iωₙ) → U²/(4iωₙ)
  without any imposed tail: the fitted coefficient agrees with U²/4 to ≈ 1 % (U/t ≥ 4) and ≈ 2 % (U/t = 2, 3)
  for the main fit window, with a window dependence of a few percent.
- **Reproducibility.** A rebuilt executable or a different machine is expected to give statistically
  equivalent, not bitwise identical, Monte Carlo results.

## 15. References

1. J. Hubbard, Proc. R. Soc. Lond. A **276**, 238 (1963).
2. A. Georges, G. Kotliar, W. Krauth, and M. J. Rozenberg, Rev. Mod. Phys. **68**, 13 (1996).
3. M. H. Hettler, M. Mukherjee, M. Jarrell, and H. R. Krishnamurthy, Phys. Rev. B **61**, 12739 (2000).
4. T. Maier, M. Jarrell, T. Pruschke, and M. H. Hettler, Rev. Mod. Phys. **77**, 1027 (2005).
5. R. Nain, P. M. Dee, K. Barros, S. Johnston, and T. A. Maier, Phys. Rev. B **114**, 225114 (2026).
6. E. Gull, P. Werner, O. Parcollet, and M. Troyer, Europhys. Lett. **82**, 57003 (2008).
7. U. R. Hähner, G. Alvarez, T. A. Maier, R. Solcà, P. Staar, M. S. Summers, and T. C. Schulthess,
   Comput. Phys. Commun. **246**, 106709 (2020).
8. M. Jarrell, Th. Maier, C. Huscroft, and S. Moukouri, Phys. Rev. B **64**, 195130 (2001).
9. B. Efron, Ann. Stat. **7**, 1 (1979).
10. P. Werner, E. Gull, O. Parcollet, and A. J. Millis, Phys. Rev. B **80**, 045120 (2009).

## 16. Acknowledgments

I thank Prof. Steven Johnston for his guidance and many helpful discussions throughout this independent study.
Computational resources were provided by the University of Tennessee's ISAAC high-performance computing
infrastructure. The calculations use DCA++ [7], developed at ETH Zurich and Oak Ridge National Laboratory.

## 17. License and citation

DCA++ (in `DCA++/`) keeps its BSD 3-Clause License, copyright notices and attribution; the local corrections are
distributed under the same license and are not part of an official DCA++ release. The companion software is
licensed under the BSD 3-Clause License; the data, figures, documentation and report under CC BY 4.0. `LICENSE`
gives the details. If you use this repository, please cite it (`CITATION.cff`) and the DCA++ paper [7].

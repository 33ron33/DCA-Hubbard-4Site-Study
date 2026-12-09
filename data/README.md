# Numerical data

The data behind every figure and number in the report: the four-site (4A) DCA solution of the half-filled
Hubbard model at βt = 25, U/t = 2–8, both sweeps (14 calculations).

**Source.** For each calculation, the final regular DCA iteration m (`iteration` column; HDF5 group
`step_{m-1}` of the regular calculation's `dca_sp.hdf5`). No averaging over iterations, no data from the
additional fixed-bath calculation, no interpolation, no smoothing, and no analytic tail imposed on the stored
self-energy. The source files are identified by sha256 in `observables_vs_U.csv` (`source_hdf5_sha256`) and
`data_provenance.json`; the HDF5 files themselves are kept in the private research archive.

**Conventions.** Energies and frequencies in units of t (t = 1, k_B = 1); β = 25. Fermionic Matsubara
frequencies ωₙ = (2n+1)π/β, n = −1024 … 1023 (ω₀ = π/25 = 0.12566, ω_max = 257.23). Cluster momenta
Γ = (0,0), X₁ = (0,π), X₂ = (π,0), M = (π,π), identified from the momentum vectors stored in each file.
Spin up is given; Σ_c and G_c are spin independent (|Σ↑ − Σ↓| = 0 in every iteration, see `../validation/`).
`sweep` is `ascending` or `descending`; `sequence` is the calculation label used in `../calculations/`.
Floating-point values are written with 17 significant digits (exact float64 round trip).

## Files

| File | Rows | Content |
|---|---:|---|
| `self_energy_matsubara.csv` | 114,688 | Σ_c(K, iωₙ): all 2048 stored frequencies × 4 K × 14 calculations |
| `greens_function_matsubara.csv` | 114,688 | G_c(K, iωₙ), same grid |
| `greens_function_tau.csv` | 2,814 | G_c(K, τ) at 201 points τ/β = 0, 0.005, …, 1, per calculation |
| `observables_vs_U.csv` | 14 | scalar observables and per-calculation metadata |
| `cluster_geometry.csv` | 8 | cluster momenta (units of π) with patch area fractions, real-space sites (units of a) |
| `data_provenance.json` | — | source HDF5 checksums, scripts, output checksums |

### `self_energy_matsubara.csv`, `greens_function_matsubara.csv`

`sequence, U_over_t, sweep, iteration, K, n, omega_n, Re_Sigma, Im_Sigma` (resp. `Re_G, Im_G`).

- Σ_c is DCA++'s stored cluster self-energy (`functions/Self_Energy`). With mixing factor 1 it is the
  self-energy obtained from the cluster solution of iteration m, Eq. (13) of the report. In the particle-hole
  symmetric form of the Hamiltonian used here, Σ_c(K, iωₙ → ∞) → 0 (no Hartree constant).
- G_c is the cluster Green's function measured by CT-AUX (`functions/cluster_greens_function_G_r_w`, Fourier
  transformed from the cluster sites to K: G(K) = Σ_R e^{−iK·R} G(R)).

### `greens_function_tau.csv`

`sequence, U_over_t, sweep, iteration, tau_over_beta, G_tau_Gamma, G_tau_X1, G_tau_X2, G_tau_M`.

G_c(K, τ) = (1/β) Σₙ e^{−iωₙτ} G_c(K, iωₙ), evaluated from the 1024 positive frequencies with the
high-frequency moments handled analytically: G(iωₙ) ≈ 1/(iωₙ) + c₂/(iωₙ)² + c₃/(iωₙ)³ with c₂, c₃ fitted to the
top quarter of the frequency grid; the remainder is summed numerically and the three tail terms are transformed
exactly (`report_data.g_tau`). The fitted c₂, c₃ are in `observables_vs_U.csv`. This is a reconstruction from
the Matsubara data, not DCA++'s own G(τ).

### `observables_vs_U.csv`

| Column | Definition |
|---|---|
| `sequence, U_over_t, sweep, iteration, stop_reason, beta_t` | calculation and the regular iteration used |
| `omega_0` | π/β |
| `average_sign`, `density`, `chemical_potential`, `L2_Sigma_difference`, `expansion_order` | DCA++ loop values of iteration m |
| `expansion_parameter_K` | CT-AUX expansion parameter K (input) |
| `double_occupancy_D` | D = ½ − (⟨k⟩ − K)/(β U N_c), from the average expansion order ⟨k⟩ (see below) |
| `local_moment_1_minus_2D` | m²_loc = 1 − 2D |
| `D_Sigma_iw0` | D_Σ(iω₀) = [ (1/N_c) Σ_K \|Σ_c(K, iω₀) − Σ_loc(iω₀)\|² ]^{1/2}, all four K, Σ_loc = (1/N_c) Σ_K Σ_c(K, iω₀) (supplementary Fig. S2) |
| `Z_X` | Z_X = [1 − Im Σ_c(X₁, iω₀)/ω₀]⁻¹ (Eq. 31) |
| `W_<K>` | W_K = −β G_c(K, β/2) = −2 Σ_{n≥0} (−1)ⁿ Im G_c(K, iωₙ), last two partial sums averaged (Eq. 30); units 1/t |
| `n_<K>` | n_K = −2 G_c(K, β⁻) from the τ reconstruction (spin-summed occupation, Eq. 32) |
| `Re_Sigma_iw0_<K>`, `Im_Sigma_iw0_<K>`, `Im_Sigma_iw1_<K>` | Σ_c at ω₀ and ω₁ |
| `G_moment_c2_<K>`, `G_moment_c3_<K>` | fitted tail coefficients used in the τ transform |
| `source_hdf5_group`, `source_hdf5_sha256` | origin of the data |

The midpoint W_K measures the spectral weight within a few T of the Fermi level (W_K ≈ πA_K(0) if A_K is smooth
on that scale); it is not the real-frequency spectral function. W from the alternating sum and −βG(β/2) from
the τ reconstruction agree to ≤ 2×10⁻⁶. At U/t ≥ 5, W_X₁ ≤ 6×10⁻⁴, essentially zero compared with
W_X₁ ≈ 1.0–1.7 at U/t ≤ 4.

**Double occupancy.** In CT-AUX the average expansion order is ⟨k⟩ = K − β⟨H_int⟩ with
H_int = U Σ_j [n_j↑ n_j↓ − (n_j↑ + n_j↓)/2] (Eq. 15 of the report) and the total expansion parameter K = 1
(`expansion-parameter-K`). At half filling (⟨n_jσ⟩ = ½) this gives ⟨k⟩ = K − βU N_c (D − ½), i.e.
D = ½ − (⟨k⟩ − K)/(βU N_c), with D the site-averaged ⟨n↑n↓⟩. In the additional calculations, where DCA++ also
measures the double occupancy directly (charge cluster moment), the two agree to better than 0.9 %.

## Reproducing the data

- **From these files (no DCA++ needed):** `python plotting/make_report_figures.py` rebuilds all arrays from
  the Matsubara CSV files, recomputes every observable above and checks it against `observables_vs_U.csv`
  before plotting.
- **From new DCA++ runs:** `python plotting/extract_observables.py --calculations results_index.csv --out <dir>`
  writes the same files from `dca_sp.hdf5` output (the runner's `index` command lists the completed runs). New
  Monte Carlo runs agree with these data within statistical uncertainty, not bitwise.

Applied to the original HDF5 files, the extraction reproduces the data used for the report figures to their
stored precision (≤ 5×10⁻¹⁰ relative), and rebuilding from these CSV files reproduces the HDF5-derived
observables bitwise.

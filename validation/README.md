# Convergence and consistency checks

Compact tables supporting Sections 3.3 and 4.1 of the report. `summarize_validation.py` recomputes the two
summary tables and the numbers quoted below from the per-iteration tables:

```bash
python validation/summarize_validation.py
```

## Files

| File | Content |
|---|---|
| `iterations.csv` | One row per iteration: the 150 regular iterations and the 14 additional fixed-bath calculations (`calculation` column). Native L2, relative change δ, sign, density, Im Σ_c(X₁, iω₀), Re/Im Σ_c(Γ, iω₀), W_X₁, n_Γ, D, D_Σ(iω₀), expansion order |
| `consistency_per_iteration.csv` | Density, sign and symmetry checks for the same 164 iterations |
| `high_frequency_fits.csv` | Free fits of the high-frequency self-energy moment, all K, runs and fit windows |
| `high_frequency_window_means.csv` | Window means of R_K = −4ωₙ Im Σ_c(K, iωₙ)/U² |
| `symmetry_checks.csv` | Checks of the final regular iteration, written by `plotting/extract_observables.py` |
| `convergence_summary.csv`, `numerical_consistency_summary.csv` | Summaries written by `summarize_validation.py` |

The per-iteration values come from the HDF5 output of every iteration; only the final iterations are published
in `../data/`. The additional calculation's L2 and δ compare its self-energy with the input self-energy.

## Definitions

- **Native L2** (DCA++ `L2_Sigma_difference`, report Eq. 26): (1/N_c) [Σ_{K,σ} |Σ^{(m+1)}(K, iω₀) − Σ^{(m)}(K, iω₀)|²]^{1/2}.
- **Relative change δ**: the same norm divided by [Σ_{K,σ} |Σ^{(m)}(K, iω₀)|²]^{1/2} (undefined for the first
  iteration of a sweep, which starts from Σ = 0).
- **Late-iteration comparison**: final regular value versus the mean of the last five regular iterations
  (11–15 for the capped runs).
- **High-frequency moment**: A_K = −ωₙ Im Σ_c(K, iωₙ) should approach U²/4 (report Eq. 27). Fits A_K = c₀ + c₁/ωₙ²
  (and + c₂/ωₙ⁴) with c₀ free, no tail imposed; windows given by the positive-frequency index n (ωₙ = (2n+1)π/β).

## Results

| Check | Result |
|---|---|
| Iterations | 150 regular iterations in 14 calculations; 5 met L2 < 0.005, 9 reached the cap of 15 |
| Final vs last-five mean, U/t ≥ 5 | Im Σ_c(X₁, iω₀): ≤ 1.48 %; n_Γ: ≤ 0.10 %; D: ≤ 0.54 % |
| Mean δ over the last five iterations, U/t ≥ 5 | 1.0–2.2 %, except ascending U/t = 7: 6.2 % |
| δ at the last iteration of the early-converged runs | 1.5–3.4 % |
| Average sign | 1 in all 164 iterations (stored and printed values) |
| Density | \|n − 1\| ≤ 1.4×10⁻¹²; n_Γ + n_M − 2 and n_X − 1 ≤ 3.2×10⁻¹² |
| Particle-hole symmetry | \|Σ(Γ) + Σ*(M)\| ≤ 3.3×10⁻⁸; \|Re Σ(X₁,₂)\| ≤ 7.8×10⁻⁸ |
| X₁/X₂ equivalence | \|Σ(X₁) − Σ(X₂)\| ≤ 1.4×10⁻¹⁴ |
| Spin symmetry | \|Σ↑ − Σ↓\| = 0 |
| Frequency conjugation | \|Σ(−iωₙ) − Σ*(iωₙ)\| = 0 |
| High-frequency moment c₀/(U²/4), main window n = 64–1023 | 0.992–1.009 for U/t = 4–8; 0.979–1.021 for U/t = 2, 3 |
| Same, all fit windows and forms | 0.958–1.027 (U/t = 4–8); 0.939–1.075 (U/t = 2, 3) |

**Interpretation.** The tolerance of 0.005 is absolute. At U/t ≥ 5, |Im Σ_c(X₁, iω₀)| is 13–65 t, and the
iteration-to-iteration Monte Carlo noise of Σ_c(X, iω₀) exceeds the tolerance, so L2 saturates instead of
decreasing. The relative changes of the capped runs are comparable to those of the converged weak-coupling runs.
The scatter over the last iterations is descriptive: it is not a Monte Carlo error bar, and it underestimates
the uncertainty. Runs at U/t = 7 and 8 from independent starting points differ by more than this scatter, and
the difference between the ascending and descending sweeps there cannot be separated from Monte Carlo and
self-consistency uncertainty; it is not evidence for or against hysteresis.

The density, sign and symmetry checks are consistency checks, not tests of convergence: DCA++ symmetrizes the
cluster functions, so the symmetry relations hold by construction up to round-off.

The high-frequency coefficient depends on the fit window. Below ωₙ ≈ 30 t the next-order term matters; above
ωₙ ≈ 60 t the noise of R_K grows ∝ ωₙ/U², most strongly at weak coupling. The spread over windows (a few
percent) is a more realistic uncertainty than the descriptive fit errors in `high_frequency_fits.csv`, and none
of these numbers is a statistical confidence interval. The leading coefficient is K independent within ≈ 1 %.

## Numerical limitations

- **Finite cluster, single temperature.** Four momenta cannot distinguish the nodal point (π/2, π/2) from the
  antinodal region, so momentum-selective (pseudogap) physics seen in larger clusters is not accessible. All
  results are at βt = 25 with a U grid of 1t; no thermodynamic critical interaction strength is determined.
- **Spectral-weight indicator.** W_K probes a window of a few T around the Fermi level; it is not the
  real-frequency spectral function (no analytic continuation was done).
- **Convergence.** Nine calculations reached the maximum of 15 regular DCA iterations without satisfying the
  native absolute convergence criterion: both sweeps at U/t ≥ 5 and the descending sweep at U/t = 4. The
  strong-coupling calculations generally exhibit late-iteration stabilization, although residual sampling and
  self-consistency uncertainties remain. The descending U/t = 4 calculation, close to the change of the X sector,
  still drifts systematically in its final iterations (mean δ over the last five iterations 12 %;
  Im Σ_c(X₁, iω₀) 19 % from its last-five-iteration mean). None of these nine calculations is claimed to be
  statistically converged.
- **Statistical uncertainty.** No error bars are shown in the figures. The additional fixed-bath calculations
  provide statistical estimates for validation; the plotted observables come from the final regular iteration.
- **Reproducibility.** A rebuilt executable or a different machine is expected to give statistically
  equivalent, not bitwise identical, Monte Carlo results.

## Verification of this repository

| Check | Status |
|---|---|
| Source equivalence | the 511 source files compiled into the production executable are byte-identical to those in `../DCA++/` |
| Historical regression tests (production executable) | 42/42 passed |
| Independent compilation from this repository | successful |
| New build: serial tests | 6/6 passed |
| New build: one-rank accumulated-sign tests | 6/6 passed |
| New build: multi-rank regression tests | not performed |
| New build: independent numerical QMC validation | not performed |
| Runner tests (`../calculations/tests/`) | 27/27 passed; the 28 published inputs and seeds are regenerated |
| Independent numerical figure reproduction (Figures 4, 6–11, S1, S2) | 9/9 passed: PNG files byte-identical, PDF files identical except for the creation date |
| Upstream test-data restoration | 46/46 files verified by sha256 |

The newly compiled executable is not bitwise identical to the production executable (`../build/README.md`).

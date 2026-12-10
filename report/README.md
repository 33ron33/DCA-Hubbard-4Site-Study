# Report

R. Nain, *Nonlocal Correlations in the Hubbard Model: Dynamical Cluster Approximation*, PHYS 593 Independent
Study report, Department of Physics and Astronomy, University of Tennessee, Knoxville (supervisor:
Prof. Steven Johnston), December 10, 2026.

| | |
|---|---|
| File | [`PHYS_593_Independent_Study.pdf`](PHYS_593_Independent_Study.pdf) |
| Date | December 10, 2026 |
| Pages | 15 |
| Figures | 11 |
| sha256 | `680b29d2247847b24200dfce6573bf5eb7c30dfffaf17bd87c3f6a27c4815905` |
| License | CC BY 4.0 (see `../LICENSE`) |

This is the final version of the report, distributed exactly as supplied by the author. The 11 report figures
are in `../figures/` with the same numbering; `../figures/supplementary/` contains two further figures from the
same calculations that are not part of the report.

## Notes on the calculation records

The calculation records (`../calculations/`) and validation tables (`../validation/`) document the numerical
procedure in detail. Where the report's wording is more concise, the records give the following:

- **Convergence.** Five calculations met the native convergence criterion (ascending U/t = 2, 3, 4; descending
  U/t = 2, 3). The other nine reached the maximum of 15 regular iterations without meeting it: both sweeps at
  U/t ≥ 5 and the descending sweep at U/t = 4. The strong-coupling calculations show late-iteration
  stabilization, with residual sampling and self-consistency uncertainty; the descending U/t = 4 calculation
  still drifts in its final iterations. These calculations are not claimed to be statistically converged.
- **Sweep differences.** The differences between the ascending and descending sweeps at U/t = 7 and 8 are
  comparable to the Monte Carlo and self-consistency uncertainty. They are not interpreted as hysteresis;
  hysteresis is neither established nor ruled out by these data.
- **Additional calculations.** The additional fixed-bath calculation after each point is not "after
  convergence" for the nine calculations that reached the iteration limit; it follows the final regular
  iteration in all cases.
- **Momentum differentiation.** D_Σ, mentioned in the conclusions of the report, is defined and shown in
  supplementary Figure S2 (`../figures/supplementary/FigS2_Momentum_Differentiation.pdf`).

See also the numerical limitations in `../validation/README.md`.

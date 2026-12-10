# Nonlocal Correlations in the Hubbard Model: Dynamical Cluster Approximation

## 1. Project Overview

This repository accompanies the PHYS 593 Independent Study of **Rohan Nain** (Department of Physics and
Astronomy, University of Tennessee, Knoxville; supervisor: Prof. Steven Johnston). The study investigates
nonlocal electronic correlations in the half-filled two-dimensional Hubbard model using the four-site dynamical
cluster approximation (DCA), with the continuous-time auxiliary-field (CT-AUX) quantum Monte Carlo solver of
DCA++ [7]. The interaction strength is swept upward and downward over U/t = 2–8 at βt = 25, and the
momentum-resolved self-energy and Green's function, the low-energy spectral weight, a quasiparticle-weight
estimate, the momentum differentiation, the momentum occupations and the double occupancy are analysed.

**Report:** [`report/PHYS_593_Independent_Study.pdf`](report/PHYS_593_Independent_Study.pdf)

The repository contains the DCA++ implementation used, the computational scripts, the records of all 14
production calculations, the numerical datasets and the figures. Documentation:
[build](build/README.md) · [calculations](calculations/README.md) · [plotting](plotting/README.md) ·
[data](data/README.md) · [validation](validation/README.md) · [figures](figures/README.md) ·
[DCA++ modifications](DCA++/MODIFICATIONS.md).

I thank Prof. Steven Johnston for his guidance throughout this independent study. Computational resources were
provided by the University of Tennessee's ISAAC high-performance computing infrastructure. DCA++ was developed
at ETH Zurich and Oak Ridge National Laboratory.

## 2. References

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

## 3. License and Citation

DCA++ ([github.com/CompFUSE/DCA](https://github.com/CompFUSE/DCA)) is distributed under its BSD 3-Clause
License ([`DCA++/LICENSE`](DCA++/LICENSE)), with its original authorship and the copyright notices of ETH Zurich
and UT-Battelle, LLC; bundled third-party code keeps its own licenses. The local corrections are distributed
under the same license and are not part of an official DCA++ release. The companion software is licensed under
the BSD 3-Clause License, and the data, figures, documentation and report under CC BY 4.0, Copyright © 2026
Rohan Nain. Details are in [`LICENSE`](LICENSE).

If you use this repository, please cite it ([`CITATION.cff`](CITATION.cff)) and the DCA++ paper [7].

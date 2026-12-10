# Nonlocal Correlations in the Hubbard Model: Dynamical Cluster Approximation

## 1. Project Overview

This repository presents a numerical investigation of nonlocal electronic correlations in the half-filled
two-dimensional Hubbard model using the four-site dynamical cluster approximation (DCA) and the continuous-time
auxiliary-field (CT-AUX) quantum Monte Carlo solver.

The calculations were performed using a modified version of DCA++ [7], with ascending and descending
interaction-strength sweeps over U/t = 2–8 at βt = 25. The momentum-resolved self-energy, Green's function,
low-energy spectral weight, quasiparticle-weight estimate, momentum differentiation, momentum occupations and
double occupancy are investigated.

**Report:** [`report/PHYS_593_Independent_Study.pdf`](report/PHYS_593_Independent_Study.pdf)

Documentation: [build](build/README.md) · [calculations](calculations/README.md) ·
[plotting](plotting/README.md) · [data](data/README.md) · [validation](validation/README.md) ·
[figures](figures/README.md).

Computational resources were provided by the University of Tennessee's ISAAC high-performance computing
infrastructure. DCA++ was developed by its original authors (see [`DCA++/CONTRIBUTORS.md`](DCA++/CONTRIBUTORS.md)
and [7]); this repository uses a modified version of their implementation.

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

This repository uses a modified version of [DCA++](https://github.com/CompFUSE/DCA). The original DCA++
implementation is distributed under the BSD 3-Clause License, with its original authorship, copyright notices
of ETH Zurich and UT-Battelle, LLC, and third-party licenses preserved.

The modifications and companion software are distributed under the BSD 3-Clause License. The original
scientific data, figures, documentation and report are licensed under CC BY 4.0. See [`LICENSE`](LICENSE) for
the complete licensing information.

Following the original DCA++ citation guidelines, if the DCA++ code contributes to your research, please cite:

U. R. Hähner, G. Alvarez, T. A. Maier, R. Solcà, P. Staar, M. S. Summers, and T. C. Schulthess, DCA++: A
software framework to solve correlated electron problems with modern quantum cluster methods, Computer Physics
Communications 246, 106709 (2020).

https://doi.org/10.1016/j.cpc.2019.01.006

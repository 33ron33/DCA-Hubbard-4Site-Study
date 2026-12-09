# Ascending sweep, U/t = 2, βt = 25 (4A-UP-01)

| | Regular DCA calculation | Additional fixed-bath calculation |
|---|---|---|
| Input | `regular_input.json` | `additional_input.json` |
| Seed | 808519512 | 2124504469 |
| Initial self-energy | zero (first point of the sweep) | final self-energy of the regular calculation |
| Iterations | 2 of at most 15 (EARLY_CONVERGED) | 1 (Weiss field fixed) |
| Final native L2 / tolerance | 5.2639e-04 / 0.005 | — |
| Error mode, extra time measurements | NONE, no | JACK_KNIFE, yes |
| Elapsed (s) | 72 | 55 |
| DCA++ output | `regular_main_dca_stdout.log`, `regular_main_dca_stderr.log` | `additional_main_dca_stdout.log`, `additional_main_dca_stderr.log` |

Slurm job 6747654 ran both calculations in one allocation (4 MPI ranks, 1 CPU each) with
`run_attempt_02.sbatch`; `slurm-6747654.out` holds the runner's checks after each calculation and
`slurm-6747654.err` its error stream. The report uses iteration 2 of the regular calculation; the
additional calculation provides the starting self-energy of the next point. Details: `run_summary.json`.
Paths and site identifiers in these files are redacted (see `../../README.md`).

# Ascending sweep, U/t = 4, βt = 25 (4A-UP-03)

| | Regular DCA calculation | Additional fixed-bath calculation |
|---|---|---|
| Input | `regular_input.json` | `additional_input.json` |
| Seed | 403653437 | 1318886275 |
| Initial self-energy | self-energy of the additional calculation at the previous point (4A-UP-02) | final self-energy of the regular calculation |
| Iterations | 6 of at most 15 (EARLY_CONVERGED) | 1 (Weiss field fixed) |
| Final native L2 / tolerance | 4.8846e-03 / 0.005 | — |
| Error mode, extra time measurements | NONE, no | JACK_KNIFE, yes |
| Elapsed (s) | 880 | 170 |
| DCA++ output | `regular_main_dca_stdout.log`, `regular_main_dca_stderr.log` | `additional_main_dca_stdout.log`, `additional_main_dca_stderr.log` |

Slurm job 6747656 ran both calculations in one allocation (4 MPI ranks, 1 CPU each) with
`run.sbatch`; `slurm-6747656.out` holds the runner's checks after each calculation and
`slurm-6747656.err` its error stream. The report uses iteration 6 of the regular calculation; the
additional calculation provides the starting self-energy of the next point. Details: `run_summary.json`.
Paths and site identifiers in these files are redacted (see `../../README.md`).

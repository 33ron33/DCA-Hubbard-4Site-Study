# Descending sweep, U/t = 3, βt = 25 (4A-DOWN-06)

| | Regular DCA calculation | Additional fixed-bath calculation |
|---|---|---|
| Input | `regular_input.json` | `additional_input.json` |
| Seed | 1650164823 | 682138531 |
| Initial self-energy | self-energy of the additional calculation at the previous point (4A-DOWN-05) | final self-energy of the regular calculation |
| Iterations | 3 of at most 15 (EARLY_CONVERGED) | 1 (Weiss field fixed) |
| Final native L2 / tolerance | 1.6937e-03 / 0.005 | — |
| Error mode, extra time measurements | NONE, no | JACK_KNIFE, yes |
| Elapsed (s) | 213 | 93 |
| DCA++ output | `regular_main_dca_stdout.log`, `regular_main_dca_stderr.log` | `additional_main_dca_stdout.log`, `additional_main_dca_stderr.log` |

Slurm job 6747666 ran both calculations in one allocation (4 MPI ranks, 1 CPU each) with
`run.sbatch`; `slurm-6747666.out` holds the runner's checks after each calculation and
`slurm-6747666.err` its error stream. The report uses iteration 3 of the regular calculation; the
additional calculation provides the starting self-energy of the next point. Details: `run_summary.json`.
Paths and site identifiers in these files are redacted (see `../../README.md`).

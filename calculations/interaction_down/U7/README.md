# Descending sweep, U/t = 7, βt = 25 (4A-DOWN-02)

| | Regular DCA calculation | Additional fixed-bath calculation |
|---|---|---|
| Input | `regular_input.json` | `additional_input.json` |
| Seed | 2133692084 | 1920455827 |
| Initial self-energy | self-energy of the additional calculation at the previous point (4A-DOWN-01) | final self-energy of the regular calculation |
| Iterations | 15 of at most 15 (CAP_REACHED) | 1 (Weiss field fixed) |
| Final native L2 / tolerance | 2.4821e-01 / 0.005 | — |
| Error mode, extra time measurements | NONE, no | JACK_KNIFE, yes |
| Elapsed (s) | 13369 | 979 |
| DCA++ output | `regular_main_dca_stdout.log`, `regular_main_dca_stderr.log` | `additional_main_dca_stdout.log`, `additional_main_dca_stderr.log` |

Slurm job 6747662 ran both calculations in one allocation (4 MPI ranks, 1 CPU each) with
`run.sbatch`; `slurm-6747662.out` holds the runner's checks after each calculation and
`slurm-6747662.err` its error stream. The report uses iteration 15 of the regular calculation; the
additional calculation provides the starting self-energy of the next point. Details: `run_summary.json`.
Paths and site identifiers in these files are redacted (see `../../README.md`).

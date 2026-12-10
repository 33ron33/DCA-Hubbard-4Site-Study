# Production calculations

This directory holds the records of the 14 calculations used in the report and the runner that produced them.

## Workflow

Each interaction point is one Slurm job with two DCA++ runs:

1. **Regular DCA calculation.** The DCA self-consistency loop starts from the initial self-energy and stops
   when the native convergence measure (the L2 change of Σ_c(K, iω₀) between iterations, Eq. 26 of the report)
   falls below 0.005, or after 15 iterations. Error mode `NONE`. **The final regular iteration provides every
   observable in the report.**
2. **Additional fixed-bath calculation.** One CT-AUX run with the Weiss field built from the final regular
   self-energy and kept fixed, a new random seed and fresh Monte Carlo configurations, the same 10⁵ measurements
   and 2×10⁴ warm-up sweeps, error mode `JACK_KNIFE` and additional imaginary-time and equal-time
   measurements. Its output is not used in the report figures.
3. **Interaction-sweep initialization.** The next interaction strength starts from the self-energy of the
   additional calculation.

Both sweeps start independently from Σ_c = 0: ascending U/t = 2 → 3 → … → 8 and descending U/t = 8 → 7 → … → 2.
The runner checks that every run started from the intended self-energy: the Weiss field of the first stored
iteration agrees with the one predicted from the source self-energy to ≤ 10⁻¹⁰ (relative).

## Parameters (identical in all 28 inputs unless stated)

| Parameter | Input key | Value |
|---|---|---|
| Model, lattice | `single-band-Hubbard-model` | t = 1, t′ = 0 (DCA++ default), U/t = 2–8 |
| Inverse temperature | `physics.beta` | βt = 25 (T/t = 0.04) |
| Filling, chemical potential | `physics` | density 1, μ = 0, not adjusted |
| Cluster | `domains.real-space-grids.cluster` | [[2,0],[0,2]] (4A, N_c = 4) |
| Single-particle host grid | `sp-host` | [[8,0],[0,8]] |
| Coarse-graining | `DCA.coarse-graining` | k-mesh recursion 6, quadrature rule 1, periods 0, tail frequencies 0, 1 thread |
| Positive Matsubara frequencies | `sp-fermionic-frequencies` | 1024 |
| Imaginary-time intervals | `sp-time-intervals` | 1024 (32 for time measurements) |
| Self-energy mixing | `self-energy-mixing-factor` | 1.0 |
| Regular calculation | `DCA.iterations`, `DCA.accuracy` | 15, 0.005 |
| Additional calculation | `DCA.iterations`, `DCA.accuracy` | 1, 0.0 (one iteration, no stopping test) |
| Measurements per iteration | `Monte-Carlo-integration.measurements` | 100,000 (25,000 per rank, `fix-meas-per-walker`) |
| Warm-up | `warm-up-sweeps` | 20,000 per walker; 1 sweep per measurement |
| Walkers, accumulators | `threaded-solver` | 1 and 1 per rank, shared thread |
| MPI ranks, threads | Slurm script | 4 ranks × 1 CPU; OMP/OpenBLAS threads 1 |
| CT-AUX | `CT-AUX` | expansion parameter K = 1, initial configuration 16, initial matrix 128, max submatrix 32, Bennett updates on |
| Error mode | `error-computation-type` | regular `NONE`; additional `JACK_KNIFE` |
| Extra time measurements | `additional-time-measurements` | regular false; additional true |
| Initial self-energy | `DCA.initial-self-energy` | `zero` at the first point of each sweep, else the previous point's additional calculation |

## Calculations

`calculation_summary.csv` lists every point. Iterations of the regular calculation:

| U/t | Ascending | Descending |
|---:|---:|---:|
| 2 | 2 (converged) | 2 (converged) |
| 3 | 2 (converged) | 3 (converged) |
| 4 | 6 (converged) | 15 (cap) |
| 5 | 15 (cap) | 15 (cap) |
| 6 | 15 (cap) | 15 (cap) |
| 7 | 15 (cap) | 15 (cap) |
| 8 | 15 (cap) | 15 (cap) |

Total: 14 regular calculations with 150 iterations, and 14 additional calculations. "Converged" means the native
criterion L2 < 0.005 was met; "cap" means the loop ran the full 15 iterations. At strong coupling the absolute
tolerance is below the Monte Carlo noise of Σ_c(X, iω₀) (see `../validation/`). The average sign was 1 in every
iteration.

## Records per point (`interaction_up/U*/`, `interaction_down/U*/`)

| File | Content |
|---|---|
| `regular_input.json`, `additional_input.json` | DCA++ inputs as run (paths redacted) |
| `run.sbatch` (ascending U/t = 2: `run_attempt_02.sbatch`) | Slurm script as submitted (paths, account and e-mail redacted) |
| `slurm-<job>.out`, `slurm-<job>.err` | Slurm output of the job, unchanged |
| `regular_main_dca_stdout.log`, `..._stderr.log` | DCA++ output of the regular calculation |
| `additional_main_dca_stdout.log`, `..._stderr.log` | DCA++ output of the additional calculation |
| `run_summary.json` | seeds, initialization, iterations, L2 per iteration, sign, density, expansion order, timings, checks, HDF5 checksums |

Each job wrote the DCA++ output of the two calculations to separate files; the Slurm `.out` file contains only
the runner's checks (5 × EARLY_CONVERGED, 9 × CAP_REACHED, 14 × VERIFIED). The DCA++ stderr logs contain
progress lines (`current step`, `completed_iteration`) and a harmless PMIx `psec/munge` component notice. The first submission
of the ascending U/t = 2 job failed before DCA++ started (memory request above the partition's per-CPU limit);
the point was rerun as attempt 2, and the remaining points of both sweeps were resubmitted. Only the accepted
runs are included.

The production runs took from 2 minutes (U/t = 2) to 5 hours (U/t = 8) per point on 4 cores, about 106
core-hours for both sweeps.

The HDF5 output files (about 1.3 GB) are kept in the authors' private research archive; their sha256 checksums
are in `calculation_summary.csv` and `run_summary.json`. The numerical data used in the report are in `../data/`.

### Redactions

The records are copies of the original files with these text substitutions only (no numerical content changed):

| Original | Replaced by |
|---|---|
| directory of the production runs | `<production-root>` |
| build directory of the production executable | `<build>` |
| runner directory, Python interpreter, HDF5 installation | `<runner-dir>`, `<python>`, `<HDF5_ROOT>` |
| other private paths | `<research-root>` |
| Slurm account; notification e-mail | `<account>`; `<redacted>` |
| e-mail address in the embedded build metadata | `<redacted-email>` |
| compute-node host names | `<compute-node>` |

`record_provenance.csv` lists the sha256 of every original file and of its public copy (28 files are
unchanged). The production directory names `stage_A/attempt_NN` (regular calculation) and `stage_B/...`
(additional calculation) appear in the redacted paths. The DCA++ output begins with the git state of the build
source (commit of the private research repository plus the seven files changed by the corrections).

## Running the sweeps

`dca_sweep.py` is the production runner with site-specific settings moved to environment variables (see its
docstring). It prepares inputs from `templates/input_template.json` (the template of the production runs;
its output directory field is replaced by `./results/`), writes the Slurm scripts and manifests, submits the
chain with `afterok` dependencies, and checks every step inside the job.

```bash
export DCA_STUDY_ROOT=$PWD/runs                     # where runs are written (default: <repo>/runs)
export DCA_EXECUTABLE=$PWD/build-dca/applications/dca/main_dca
export HDF5_ROOT=/path/to/hdf5-1.14.5-cxx
export DCA_SLURM_ACCOUNT=<account> DCA_SLURM_PARTITION=<partition>   # optional: QOS, CONSTRAINT, MAIL_USER
export DCA_SEEDS=production                         # optional: reuse the published seeds

python calculations/dca_sweep.py prepare-chain 4A up          # inputs, scripts, manifests; submits nothing
python calculations/dca_sweep.py submit-chain 4A up --dry-run # checks; prints the sbatch command
python calculations/dca_sweep.py submit-chain 4A up           # submits the ascending sweep (7 dependent jobs)
python calculations/dca_sweep.py prepare-chain 4A down && python calculations/dca_sweep.py submit-chain 4A down
python calculations/dca_sweep.py status                       # progress
python calculations/dca_sweep.py resume-chain 4A up           # after a failure; then submit-chain again
python calculations/dca_sweep.py index                        # results_index.csv of completed points
python plotting/extract_observables.py --calculations runs/results_index.csv --out my_data
```

A single point: `prepare 4A-UP-01` and `submit runs/points/4A/interaction_up/U2_b25_n1`. The runner refuses to
reuse directories, to submit a point twice, or to start a point whose parent did not finish. Monte Carlo
results of a new run are expected to agree with the published ones within statistical uncertainty, not
bitwise; no new production run has been made with an executable built from this repository. With
`DCA_SEEDS=production` the seeds are those of the published runs; without it, new seeds follow the same rule
(SHA-256 of the point label and attempt, expanded with NumPy's `SeedSequence`, master seed 20261207).

`prepare-smoke early|cap` sets up a short runner test with reduced statistics (not a physics calculation).

Offline tests (no solver runs, Slurm faked): `python -m pytest calculations/tests` (needs pytest, numpy, h5py).
They check the fixed input values, the stopping rules, dependency chains, restarts, initialization, the seed
rule (it reproduces all 28 published seeds) and that generated inputs equal the 28 published inputs apart
from paths.

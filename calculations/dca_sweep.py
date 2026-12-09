"""Runner for the four-site (4A) DCA interaction sweeps of the PHYS 593 study (CT-AUX, DCA++).

This is the production runner used for the 14 calculations of the report, with site-specific paths and
project bookkeeping replaced by configuration. The numerical procedure is unchanged.

One Slurm job per interaction point runs, in one allocation:

    worker-start -> regular DCA calculation (<= 15 iterations, native tolerance 0.005, error mode NONE,
                    no additional time measurements; starts from Sigma = 0 or from the previous point)
                 -> gate-a   (EARLY_CONVERGED or CAP_REACHED launch the next step; FATAL problems stop)
                 -> additional fixed-bath calculation (one CT-AUX iteration with the Weiss field built from the
                    final regular self-energy and kept fixed; new seed, same 100,000 measurements and warm-up,
                    JACK_KNIFE error mode, additional time measurements)
                 -> verify-b (checks that the bath was built from the final regular self-energy)

Observables for analysis are taken from the final regular iteration. The self-energy of the additional
calculation initializes the next interaction strength of the sweep. In the code, "Stage A" is the regular
calculation and "Stage B" the additional fixed-bath calculation.

A sweep (ascending U/t = 2 -> 8 or descending 8 -> 2) is submitted at once as a chain of afterok dependencies;
a child reads its parent's additional-calculation self-energy. CAP_REACHED is recorded as a warning and the
chain continues; only FATAL checkpoint problems exit nonzero, which cancels the rest of the chain
(--kill-on-invalid-dep=yes).

Commands (nothing is submitted except by `submit` / `submit-chain` without --dry-run):
    matrix                         write <root>/manifests/job_matrix.csv
    prepare SEQUENCE_ID            inputs, Slurm script, manifest (e.g. 4A-UP-01; parent must be prepared)
    prepare-chain 4A up|down       prepare every not-yet-prepared point of a sweep
    submit DIRECTORY [--dry-run]   sbatch one prepared point (afterok on a queued parent)
    submit-chain 4A up|down [--dry-run]   submit every prepared point of a sweep in order
    resume-chain 4A up|down        after a failure: new attempt for the failed point, reset never-started ones
    prepare-smoke early|cap        reduced-statistics runner test (not a physics run), below <root>/preflight/
    worker-start | gate-a | verify-b DIRECTORY ...   (run inside the Slurm job)
    set-time-limit DIRECTORY HH:MM:SS --reason TEXT   reduce a pending job's limit in place (scontrol update)
    status | summary               queue/manifest status; rewrite <root>/manifests/sweep_summary.csv
    index                          write <root>/results_index.csv for plotting/extract_observables.py

Configuration (environment variables):
    DCA_STUDY_ROOT        run directory (default: <repo>/runs)
    DCA_EXECUTABLE        main_dca (default: <repo>/build-dca/applications/dca/main_dca)
    DCA_PYTHON            Python used inside the jobs (default: the interpreter running this script)
    DCA_SEEDS             "production" reuses the recorded seeds of the published calculations for attempt 1;
                          otherwise new seeds are derived with the production seed rule
    DCA_SLURM_ACCOUNT, DCA_SLURM_PARTITION, DCA_SLURM_QOS, DCA_SLURM_CONSTRAINT, DCA_SLURM_MAIL_USER
    DCA_MAX_MEM_PER_CPU_MB (default 3800), DCA_MIN_WALL_HOURS (default 10), DCA_MAX_WALL_HOURS (default 24)
    HDF5_ROOT             written into the job script (see build/environment_setup.sh)
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import copy
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

import h5py
import numpy as np

REPO = Path(__file__).resolve().parents[1]
ROOT = Path(os.environ.get("DCA_STUDY_ROOT", REPO / "runs")).resolve()
EXE = Path(os.environ.get("DCA_EXECUTABLE", REPO / "build-dca/applications/dca/main_dca")).resolve()
# sha256 of the executable used for the published calculations (recorded for reference; a rebuilt
# executable has a different checksum because build paths and time stamps are embedded).
PRODUCTION_EXE_SHA256 = "b686b3a7ecb6e891e14895ac11631cd8d46cc98d687bd0e32b989dbe6d202633"
TEMPLATE = REPO / "calculations/templates/input_template.json"
PYTHON = os.environ.get("DCA_PYTHON", sys.executable)
PRODUCTION_SEEDS = REPO / "calculations/calculation_summary.csv"
MASTER_SEED = 20261207
SEED_SEPARATION = 10**6  # rank r of seed s uses hash(s + local_id * n_ranks + r): keep job seeds far apart

CLUSTERS = {"4A": [[2, 0], [0, 2]]}
N_C = {"4A": 4}
HOST = [[8, 0], [0, 8]]
DIRECTORY_NAME = {"up": "interaction_up", "down": "interaction_down"}
JOB_TAG = {"up": "up", "down": "down"}

# Fixed production values. Never overridden.
PRODUCTION = {"ranks": 4, "measurements": 100000, "warm_up": 20000, "iterations_A": 15, "accuracy_A": 0.005,
              "n_frequencies": 1024, "n_tau": 1024, "time_measurement_intervals": 32, "mixing": 1.0,
              "memory_per_cpu_mb": 3800}
# Runner test only: reduced statistics, preflight directory only (not a physics calculation).
SMOKE = {"ranks": 4, "measurements": 4000, "warm_up": 1000, "n_frequencies": 1024, "n_tau": 1024,
         "time_measurement_intervals": 32, "mixing": 1.0, "memory_per_cpu_mb": 1000, "wall": "00:30:00"}
SMOKE_SCENARIOS = {"early": {"iterations_A": 15, "accuracy_A": 1000.0},
                   "cap": {"iterations_A": 2, "accuracy_A": 1e-12}}
SMOKE_POINT = {"cluster": "4A", "U": 4.0, "beta": 25.0}

SLURM = {"account": os.environ.get("DCA_SLURM_ACCOUNT", ""), "partition": os.environ.get("DCA_SLURM_PARTITION", ""),
         "qos": os.environ.get("DCA_SLURM_QOS", ""), "constraint": os.environ.get("DCA_SLURM_CONSTRAINT", ""),
         "mail-user": os.environ.get("DCA_SLURM_MAIL_USER", ""),
         "mail-type": "BEGIN,END,FAIL" if os.environ.get("DCA_SLURM_MAIL_USER") else ""}
# The job sources build/environment_setup.sh (modules, HDF5, one thread per rank). HDF5_ROOT is taken from the
# environment at prepare time.
ENVIRONMENT = f"""export HDF5_ROOT={shlex.quote(os.environ.get("HDF5_ROOT", ""))}
source {shlex.quote(str(REPO / "build/environment_setup.sh"))} || exit 10
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1"""

# Partition MaxMemPerCPU (ISAAC campus: 3800 MB). Requesting more per CPU makes Slurm raise cpus-per-task to 2
# and srun aborts.
MAX_MEM_PER_CPU_MB = int(os.environ.get("DCA_MAX_MEM_PER_CPU_MB", 3800))
MIN_WALL_SECONDS = int(float(os.environ.get("DCA_MIN_WALL_HOURS", 10)) * 3600)  # production: at least 10 h per point
MAX_WALL_SECONDS = int(float(os.environ.get("DCA_MAX_WALL_HOURS", 24)) * 3600)  # production: QOS limit 24 h
WALL_FACTOR = 2.5  # headroom over the cost proxy below
BATH_TOLERANCE = 1e-10  # relative; the identity holds to ~2e-15 within a DCA++ run


def k_mesh_recursion_for_beta(beta):
    """Coarse-graining k-mesh recursion: 5 below beta*t = 25, 6 from 25 on (t = 1)."""
    return 5 if beta < 25 else 6


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_manifest(path, manifest):
    """Readers should never see a half-written manifest during batch execution."""
    with tempfile.NamedTemporaryFile(mode="w", dir=Path(path).parent, delete=False) as stream:
        temporary = Path(stream.name)
        json.dump(manifest, stream, indent=2, allow_nan=False)
        stream.write("\n")
    os.replace(temporary, path)


@contextmanager
def _submission_lock(manifest_path, *, wait=True):
    # A fast worker must wait until sbatch's returned ID has been recorded.
    with (Path(manifest_path).parent / ".submission.lock").open("a") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | (0 if wait else fcntl.LOCK_NB))
        except BlockingIOError as error:
            raise RuntimeError("This run is already being prepared, submitted, or executed") from error
        try:
            yield
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


def check_initial_sigma(input_path) -> list[str]:
    """Refuse an initial-self-energy file whose Matsubara grid differs from the run's.

    DCA++ (DcaData::initializeSigma -> HDF5Reader::execute) checks only array sizes, so a
    file with the same number of frequencies but a different beta is copied index by
    index: Sigma(i w_n at beta_file) lands at i w_n = (2n+1) pi / beta_run, a different
    frequency, without any warning. Returns a list of problems (empty = OK).
    """
    d = json.loads(Path(input_path).read_text())
    src = d["DCA"]["initial-self-energy"]
    if src == "zero":
        return []
    beta = float(d["physics"]["beta"])
    n = int(d["domains"]["imaginary-frequency"]["sp-fermionic-frequencies"])
    expected = (2 * np.arange(-n, n) + 1) * np.pi / beta
    problems = []
    with h5py.File(src, "r") as f:
        last = f[f"step_{max(int(k.split('_')[1]) for k in f if k.startswith('step_'))}"]
        w = np.asarray(last["domains/frequency-domain/elements"][()])
        beta_file = float(np.ravel(last["parameters/physics/beta"][()])[0])
    if w.shape != expected.shape:
        problems.append(f"frequency count {w.size} in file vs {expected.size} in run (DCA++ would abort)")
    elif not np.allclose(w, expected, rtol=1e-12, atol=1e-12):
        problems.append(f"beta {beta_file:g} in file vs {beta:g} in run: same array size, different "
                        f"Matsubara frequencies (DCA++ would copy index by index without warning)")
    return problems


def executable_sha256():
    return sha256_file(EXE) if EXE.is_file() else None


def now():
    return datetime.now(timezone.utc).isoformat()


# ----------------------------------------------------------------------------- sequence matrix
def sequence_matrix():
    """The 14 interaction points of the study: 4A, beta t = 25, ascending and descending sweeps."""
    rows = []
    for cluster in CLUSTERS:
        for direction, values in (("up", [2, 3, 4, 5, 6, 7, 8]), ("down", [8, 7, 6, 5, 4, 3, 2])):
            for i, u in enumerate(values):
                rows.append({"id": f"{cluster}-{direction.upper()}-{i + 1:02d}", "cluster": cluster,
                             "direction": direction, "U": float(u), "beta": 25.0,
                             "parent": f"{cluster}-{direction.upper()}-{i:02d}" if i else None})
    return {row["id"]: row for row in rows}


def sequence_directory(spec):
    return ROOT / "points" / spec["cluster"] / DIRECTORY_NAME[spec["direction"]] / f"U{spec['U']:g}_b{spec['beta']:g}_n1"


def job_name(spec):
    return f"dca-{spec['cluster']}-{JOB_TAG[spec['direction']]}-U{spec['U']:g}-b{spec['beta']:g}"


def scale(cluster, u, beta):
    """Illustrative cost scale (1 at 4A, U=4, beta=20); used only for the wall-time request."""
    return max(0.15, ((N_C[cluster] / 4) * u * beta / 80) ** 2)


def wall_request(cluster, u, beta, iterations):
    """WALL_FACTOR x (iterations x 120 s x s + 180 s x s + 300 s), rounded up to 30 min, at least MIN_WALL."""
    s = scale(cluster, u, beta)
    estimate = iterations * 120 * s + 180 * s + 300
    seconds = max(MIN_WALL_SECONDS, math.ceil(WALL_FACTOR * estimate / 1800) * 1800)
    if seconds > MAX_WALL_SECONDS:
        raise ValueError(f"Wall request exceeds the limit of {MAX_WALL_SECONDS // 3600} h; split the sequence")
    return f"{seconds // 3600:02d}:{seconds % 3600 // 60:02d}:00", estimate


# ----------------------------------------------------------------------------- inputs
def _key_tree(value):
    if isinstance(value, dict):
        return {key: _key_tree(item) for key, item in value.items()}
    return None


def build_input(cluster, u, beta, stage, settings, seed, output_directory, initial_sigma):
    """Clone the validated corrected-input template and set only the study parameters."""
    template = json.loads(TEMPLATE.read_text())
    data = copy.deepcopy(template)
    final = stage == "B"
    data["output"].update({"directory": str(Path(output_directory).resolve()) + "/", "output-format": "HDF5",
                           "filename-dca": "dca_sp.hdf5", "dump-every-iteration": True,
                           "dump-lattice-self-energy": True, "dump-cluster-Greens-functions": True})
    data["physics"].update({"beta": float(beta), "density": 1.0, "chemical-potential": 0.0,
                            "adjust-chemical-potential": False})
    data["single-band-Hubbard-model"].update({"t": 1.0, "U": float(u)})
    data["DCA"].update({"initial-self-energy": str(initial_sigma),
                        "iterations": 1 if final else int(settings["iterations_A"]),
                        "accuracy": 0.0 if final else float(settings["accuracy_A"]),
                        "self-energy-mixing-factor": settings["mixing"]})
    data["DCA"]["coarse-graining"].update({"k-mesh-recursion": k_mesh_recursion_for_beta(beta), "threads": 1})
    data["domains"]["real-space-grids"].update({"cluster": CLUSTERS[cluster], "sp-host": HOST})
    data["domains"]["imaginary-time"].update({"sp-time-intervals": settings["n_tau"],
                                              "time-intervals-for-time-measurements": settings["time_measurement_intervals"]})
    data["domains"]["imaginary-frequency"]["sp-fermionic-frequencies"] = settings["n_frequencies"]
    mc = data["Monte-Carlo-integration"]
    mc.update({"seed": int(seed), "warm-up-sweeps": settings["warm_up"], "sweeps-per-measurement": 1.0,
               "measurements": settings["measurements"], "store-configuration": False,
               "error-computation-type": "JACK_KNIFE" if final else "NONE"})
    mc["threaded-solver"].update({"walkers": 1, "accumulators": 1, "shared-walk-and-accumulation-thread": True,
                                  "fix-meas-per-walker": True, "g4-distribution": "NONE"})
    data["CT-AUX"].update({"expansion-parameter-K": 1.0, "additional-time-measurements": final})
    if _key_tree(data) != _key_tree(template):
        raise RuntimeError("Input schema differs from the validated template")
    return data


def check_input(data, cluster, u, beta, stage, settings):
    """Every value the plan fixes; used at prepare time and again inside the job."""
    final = stage == "B"
    expected = {
        ("physics", "beta"): float(beta), ("physics", "density"): 1.0, ("physics", "chemical-potential"): 0.0,
        ("physics", "adjust-chemical-potential"): False, ("single-band-Hubbard-model", "t"): 1.0,
        ("single-band-Hubbard-model", "U"): float(u),
        ("DCA", "iterations"): 1 if final else settings["iterations_A"],
        ("DCA", "accuracy"): 0.0 if final else settings["accuracy_A"],
        ("DCA", "self-energy-mixing-factor"): 1.0,
        ("DCA", "coarse-graining", "k-mesh-recursion"): k_mesh_recursion_for_beta(beta),
        ("domains", "real-space-grids", "cluster"): CLUSTERS[cluster],
        ("domains", "real-space-grids", "sp-host"): HOST,
        ("domains", "imaginary-time", "sp-time-intervals"): settings["n_tau"],
        ("domains", "imaginary-time", "time-intervals-for-time-measurements"): settings["time_measurement_intervals"],
        ("domains", "imaginary-frequency", "sp-fermionic-frequencies"): settings["n_frequencies"],
        ("Monte-Carlo-integration", "warm-up-sweeps"): settings["warm_up"],
        ("Monte-Carlo-integration", "measurements"): settings["measurements"],
        ("Monte-Carlo-integration", "sweeps-per-measurement"): 1.0,
        ("Monte-Carlo-integration", "error-computation-type"): "JACK_KNIFE" if final else "NONE",
        ("Monte-Carlo-integration", "threaded-solver", "walkers"): 1,
        ("Monte-Carlo-integration", "threaded-solver", "accumulators"): 1,
        ("Monte-Carlo-integration", "threaded-solver", "fix-meas-per-walker"): True,
        ("CT-AUX", "additional-time-measurements"): final,
    }
    problems = []
    for path, value in expected.items():
        found = data
        for key in path:
            found = found[key]
        if found != value:
            problems.append(f"{'.'.join(path)} = {found!r}, expected {value!r}")
    if problems:
        raise ValueError(f"Stage {stage} input violates the fixed settings: " + "; ".join(problems))


# ----------------------------------------------------------------------------- seeds
def used_seeds():
    seeds = set()
    for path in ROOT.rglob("input.json"):
        try:
            seeds.add(int(json.loads(path.read_text())["Monte-Carlo-integration"]["seed"]))
        except (KeyError, TypeError, ValueError, json.JSONDecodeError):
            continue
    return seeds


def assign_seed(key, used):
    salt = 0
    while True:
        word = int.from_bytes(hashlib.sha256(f"{key}|salt={salt}".encode()).digest()[:8], "little")
        seed = int(np.random.SeedSequence([MASTER_SEED, word]).generate_state(1, np.uint64)[0] % (2**31 - 1))
        if all(abs(seed - other) >= SEED_SEPARATION for other in used):
            return seed, salt
        salt += 1


def production_seeds(spec):
    """Recorded (regular, additional) seeds of the published calculation at this point, or None."""
    if os.environ.get("DCA_SEEDS") != "production" or spec.get("cluster") != "4A":
        return None
    sweep = {"up": "ascending", "down": "descending"}.get(spec["direction"])
    with PRODUCTION_SEEDS.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["sweep"] == sweep and float(row["U_over_t"]) == spec["U"] and float(row["beta_t"]) == spec["beta"]:
                return int(row["regular_seed"]), int(row["additional_seed"])
    return None


def stage_folders(attempt):
    """Folders of one attempt: regular DCA calculation (Stage A) and additional fixed-bath calculation (Stage B)."""
    return f"regular/attempt_{attempt:02d}", f"additional/attempt_{attempt:02d}"


def script_name(attempt):
    return "run.sbatch" if attempt == 1 else f"run_attempt_{attempt:02d}.sbatch"


def slurm_script(directory, name, wall, memory_per_cpu_mb, ranks, attempt=1):
    if not 0 < memory_per_cpu_mb <= MAX_MEM_PER_CPU_MB:
        raise ValueError(f"memory per CPU {memory_per_cpu_mb} MB exceeds the campus MaxMemPerCPU {MAX_MEM_PER_CPU_MB} MB")
    directives = {"job-name": name, **{k: SLURM[k] for k in ("account", "partition", "qos")},
                  "nodes": 1, "ntasks": ranks, "cpus-per-task": 1, "mem-per-cpu": f"{memory_per_cpu_mb}M", "time": wall,
                  "constraint": SLURM["constraint"], "mail-user": SLURM["mail-user"], "mail-type": SLURM["mail-type"],
                  "output": f"{directory}/slurm-%j.out", "error": f"{directory}/slurm-%j.err"}
    directives = {key: value for key, value in directives.items() if value != ""}   # unset site options omitted
    lines = ["#!/bin/bash", *[f"#SBATCH --{key}={value}" for key, value in directives.items()],
             "# Generated by calculations/dca_sweep.py. Do not edit; submit only with `dca_sweep.py submit`.",
             "# Stage A = regular DCA calculation; Stage B = additional fixed-bath calculation.",
             "# Exit 0: both calculations ran and no FATAL check failed (warnings are recorded in the manifest).",
             "# Exit 10/11/12: fatal; dependent jobs (afterok, --kill-on-invalid-dep=yes) are cancelled.",
             "set -uo pipefail", ENVIRONMENT,
             f"SEQ={shlex.quote(str(directory))}", f"PY={shlex.quote(PYTHON)}",
             f"RUNNER={shlex.quote(str(Path(__file__).resolve()))}", f"EXE={shlex.quote(str(EXE))}",
             '"$PY" "$RUNNER" worker-start "$SEQ" || exit 10']
    for stage, folder, check in zip("AB", stage_folders(attempt), ("gate-a", "verify-b")):
        lines += [f'cd "$SEQ/{folder}/results" || exit 11', "t0=$SECONDS",
                  f'srun --mpi=pmix -n "$SLURM_NTASKS" "$EXE" "$SEQ/{folder}/input.json" '
                  f'> "$SEQ/{folder}/main_dca_stdout.log" 2> "$SEQ/{folder}/main_dca_stderr.log"',
                  f"rc{stage}=$?",
                  f'"$PY" "$RUNNER" {check} "$SEQ" --rc "$rc{stage}" --elapsed $((SECONDS - t0)) || exit 12']
    return "\n".join(lines) + "\n"


# ----------------------------------------------------------------------------- manifests
USABLE = ("COMPLETED_PENDING_REVIEW", "ACCEPTED")   # a usable continuation checkpoint exists
ACTIVE = ("submitting", "submitted", "running_A", "running_B")


def manifest_path(directory):
    return Path(directory) / "sequence_manifest.json"


def load_manifest(directory):
    return json.loads(manifest_path(directory).read_text())


def settings_for(manifest):
    if manifest["profile"] == "production":
        return PRODUCTION
    settings = dict(SMOKE)
    settings.update(SMOKE_SCENARIOS[manifest["smoke_scenario"]])
    return settings


def checkpoint_of(manifest):
    """Stage B output of a sequence's current attempt: the continuation checkpoint for its child."""
    return Path(manifest["stages"]["B"]["directory"]) / "results/dca_sp.hdf5"


def _stage_records(directory, spec, profile, settings, attempt, initial_sigma, extra_used=()):
    """Write the Stage A/B inputs of one attempt; returns the stage records for the manifest."""
    used = used_seeds() | set(extra_used)
    base = f"{profile}|{spec['cluster']}|{spec['direction']}|U{spec['U']:g}|b{spec['beta']:g}|attempt{attempt:02d}"
    recorded = production_seeds(spec) if attempt == 1 else None
    if recorded:                       # DCA_SEEDS=production: the seeds of the published calculation
        (seed_a, salt_a), (seed_b, salt_b) = (recorded[0], "production"), (recorded[1], "production")
    else:
        seed_a, salt_a = assign_seed(base + "|A", used)
        seed_b, salt_b = assign_seed(base + "|B", used | {seed_a})
    folder_a, folder_b = stage_folders(attempt)
    stages = {}
    for stage, folder, seed, salt in (("A", folder_a, seed_a, salt_a), ("B", folder_b, seed_b, salt_b)):
        stage_dir = Path(directory) / folder
        if stage_dir.exists():
            raise ValueError(f"Refusing to reuse {stage_dir}")
        (stage_dir / "results").mkdir(parents=True)
        sigma = initial_sigma if stage == "A" else Path(directory) / folder_a / "results/dca_sp.hdf5"
        data = build_input(spec["cluster"], spec["U"], spec["beta"], stage, settings, seed, stage_dir / "results", sigma)
        check_input(data, spec["cluster"], spec["U"], spec["beta"], stage, settings)
        (stage_dir / "input.json").write_text(json.dumps(data, indent=2) + "\n")
        stages[stage] = {"directory": str(stage_dir), "input": str(stage_dir / "input.json"),
                         "input_sha256": sha256_file(stage_dir / "input.json"), "seed": seed, "seed_salt": salt,
                         "initial_self_energy": str(sigma), "attempt": attempt}
    return stages


def _write_sequence(directory, spec, profile, settings, wall, estimate, initial_sigma, parent, smoke_scenario=None):
    directory = Path(directory)
    if directory.exists() and any(directory.iterdir()):
        raise ValueError(f"Refusing to reuse {directory}: it is not empty")
    directory.mkdir(parents=True, exist_ok=True)
    stages = _stage_records(directory, spec, profile, settings, 1, initial_sigma)
    if executable_sha256() is None:
        raise ValueError(f"Executable not found: {EXE} (build it with build/build_dca.sh or set DCA_EXECUTABLE)")
    if initial_sigma != "zero" and Path(initial_sigma).is_file():
        problems = check_initial_sigma(directory / stage_folders(1)[0] / "input.json")
        if problems:
            raise ValueError(f"Initial self-energy incompatible: {problems}")
    name = job_name(spec) if profile == "production" else f"p0b-{spec['cluster']}-{smoke_scenario}-U{spec['U']:g}-b{spec['beta']:g}"
    (directory / "run.sbatch").write_text(slurm_script(directory, name, wall, settings["memory_per_cpu_mb"], settings["ranks"]))
    manifest = {
        "sequence": spec, "profile": profile, "smoke_scenario": smoke_scenario, "status": "prepared",
        "attempt": 1, "previous_attempts": [], "created_utc": now(), "settings": settings,
        "master_seed": MASTER_SEED, "seed_mode": os.environ.get("DCA_SEEDS", "derived"),
        "executable": {"path": str(EXE), "sha256": executable_sha256(),
                       "production_sha256": PRODUCTION_EXE_SHA256},
        "template": str(TEMPLATE), "template_sha256": sha256_file(TEMPLATE), "parent": parent, "stages": stages,
        "slurm": {"script": str(directory / "run.sbatch"), "script_sha256": sha256_file(directory / "run.sbatch"),
                  "job_name": name, "wall_request": wall, "estimated_seconds": estimate,
                  "ranks": settings["ranks"], "memory_per_cpu_mb": settings["memory_per_cpu_mb"], **SLURM},
        "continuation_policy": ("CAP_REACHED continues automatically; only FATAL checkpoint problems stop the "
                                "chain; the next point starts from this point's Stage B (additional) self-energy"),
        "momentum_labels": "X1=(0,pi), X2=(pi,0); identify sectors from the stored momentum vectors",
    }
    _write_manifest(manifest_path(directory), manifest)
    return manifest


def prepare(sequence_id):
    """Prepare one production sequence. A child may be prepared before its parent has run: the parent's
    checkpoint path is fixed now; its existence, verification status and sha256 are checked at run time."""
    matrix = sequence_matrix()
    if sequence_id not in matrix:
        raise ValueError(f"Unknown sequence {sequence_id}; see `matrix`")
    spec = matrix[sequence_id]
    parent, initial_sigma = None, "zero"
    if spec["parent"]:
        parent_dir = sequence_directory(matrix[spec["parent"]])
        if not manifest_path(parent_dir).exists():
            raise ValueError(f"Parent {spec['parent']} has not been prepared")
        parent_manifest = load_manifest(parent_dir)
        if parent_manifest["status"] in ("REJECTED",) or parent_manifest["status"].startswith("FAILED"):
            raise ValueError(f"Parent {spec['parent']} is {parent_manifest['status']}; resume it first")
        initial_sigma = checkpoint_of(parent_manifest)
        parent = {"id": spec["parent"], "directory": str(parent_dir), "checkpoint": str(initial_sigma)}
    wall, estimate = wall_request(spec["cluster"], spec["U"], spec["beta"], PRODUCTION["iterations_A"])
    return _write_sequence(sequence_directory(spec), spec, "production", PRODUCTION, wall, estimate,
                           initial_sigma, parent)


def prepare_smoke(scenario):
    spec = {"id": f"SMOKE-{scenario}", "direction": "smoke", "parent": None, **SMOKE_POINT}
    settings = dict(SMOKE)
    settings.update(SMOKE_SCENARIOS[scenario])
    return _write_sequence(ROOT / "preflight/runner_smoke" / scenario, spec, "smoke", settings, SMOKE["wall"],
                           None, "zero", None, smoke_scenario=scenario)


def chain(cluster, direction):
    """Sequence IDs of one dependency chain, in execution order."""
    if direction not in ("up", "down"):
        raise ValueError("direction must be up or down")
    ids = [s for s, spec in sequence_matrix().items() if spec["cluster"] == cluster and spec["direction"] == direction]
    return sorted(ids)


def prepare_chain(cluster, direction):
    done = []
    for sequence_id in chain(cluster, direction):
        if manifest_path(sequence_directory(sequence_matrix()[sequence_id])).exists():
            continue
        prepare(sequence_id)
        done.append(sequence_id)
    return done


def write_matrix():
    folder = ROOT / "manifests"
    folder.mkdir(parents=True, exist_ok=True)
    matrix = sequence_matrix()
    with (folder / "job_matrix.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["sequence", "cluster", "direction", "U", "beta", "T", "parent", "initial_sigma",
                         "job_name", "wall_request", "estimated_capped_seconds", "directory"])
        for spec in matrix.values():
            wall, estimate = wall_request(spec["cluster"], spec["U"], spec["beta"], PRODUCTION["iterations_A"])
            writer.writerow([spec["id"], spec["cluster"], spec["direction"], f"{spec['U']:g}", f"{spec['beta']:g}",
                             f"{1 / spec['beta']:.6f}", spec["parent"] or "", "parent Stage B" if spec["parent"] else "zero",
                             job_name(spec), wall, round(estimate), sequence_directory(spec).relative_to(ROOT)])
    points = {}
    for spec in matrix.values():
        points.setdefault((spec["cluster"], spec["U"], spec["beta"]), []).append(spec["id"])
    with (folder / "point_matrix.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["cluster", "U", "beta", "T", "sequences"])
        for (cluster, u, beta), ids in sorted(points.items()):
            writer.writerow([cluster, f"{u:g}", f"{beta:g}", f"{1 / beta:.6f}", " ".join(ids)])
    return len(matrix), len(points)


# ----------------------------------------------------------------------------- submission
def queue_state(job_id):
    """Slurm state of a job still known to squeue, or None once it has left the queue."""
    if not job_id:
        return None
    text = subprocess.run(["squeue", "-h", "-j", str(job_id), "-o", "%T"], capture_output=True, text=True).stdout.strip()
    return text or None


def queued_names():
    text = subprocess.run(["squeue", "-h", "-u", os.environ.get("USER", ""), "-o", "%j"],
                          capture_output=True, text=True).stdout
    return set(text.split())


def submit(directory, dry_run=False):
    """sbatch one prepared sequence. If its parent has not finished, the job depends on the parent's job
    (afterok, --kill-on-invalid-dep=yes). Refuses duplicates. With dry_run, print the sbatch command only."""
    directory = Path(directory).resolve()
    with _submission_lock(manifest_path(directory), wait=False):
        manifest = load_manifest(directory)
        if manifest["status"] != "prepared":
            raise ValueError(f"{manifest['sequence']['id']} is {manifest['status']}, not prepared; not resubmitting")
        if manifest["slurm"]["job_name"] in queued_names():
            raise ValueError(f"A job named {manifest['slurm']['job_name']} is already in the queue")
        if executable_sha256() != manifest["executable"]["sha256"]:
            raise RuntimeError("Executable changed since prepare")
        script = directory / script_name(manifest["attempt"])
        if sha256_file(script) != manifest["slurm"]["script_sha256"]:
            raise RuntimeError(f"{script.name} was modified after prepare")
        dependency = None
        if manifest["parent"]:
            parent = load_manifest(manifest["parent"]["directory"])
            if parent["status"] in USABLE:
                dependency = None
            elif parent["status"] in ACTIVE and queue_state(parent["slurm"].get("job_id")):
                dependency = parent["slurm"]["job_id"]
            else:
                raise ValueError(f"Parent {parent['sequence']['id']} is {parent['status']} and not queued; "
                                 "resume the chain first")
            if Path(manifest["stages"]["A"]["initial_self_energy"]) != checkpoint_of(parent):
                raise ValueError("Stage A input does not point at the parent's current checkpoint; resume the chain")
        command = ["sbatch", "--parsable"]
        if dependency:
            command += [f"--dependency=afterok:{dependency}", "--kill-on-invalid-dep=yes"]
        if dry_run:
            print("dry run (not submitted):", " ".join(command + [str(script)]))
            return None, dependency
        manifest["status"] = "submitting"
        _write_manifest(manifest_path(directory), manifest)
        try:
            result = subprocess.run(command + [str(script)], capture_output=True, text=True, check=True)
        except (OSError, subprocess.CalledProcessError) as error:
            manifest.update(status="prepared", submission_error=str(error))
            _write_manifest(manifest_path(directory), manifest)
            raise
        job_id = result.stdout.strip().split(";")[0]
        manifest = load_manifest(directory)
        if manifest["slurm"].get("job_id"):
            manifest["slurm"].setdefault("previous_job_ids", []).append(manifest["slurm"]["job_id"])
        manifest["slurm"].update(job_id=job_id, submitted_utc=now(), dependency=f"afterok:{dependency}" if dependency else None)
        if manifest["status"] == "submitting":
            manifest["status"] = "submitted"
        _write_manifest(manifest_path(directory), manifest)
    return job_id, dependency


def submit_chain(cluster, direction, dry_run=False):
    """Submit every prepared sequence of a chain, in order, each depending on its parent's job.
    With dry_run, check the chain and print the first sbatch command only (later points depend on its job ID)."""
    submitted = []
    for sequence_id in chain(cluster, direction):
        directory = sequence_directory(sequence_matrix()[sequence_id])
        manifest = load_manifest(directory)
        if manifest["status"] == "prepared":
            job_id, dependency = submit(directory, dry_run)
            submitted.append((sequence_id, job_id, dependency))
            if dry_run:
                break
        elif manifest["status"] in ACTIVE or manifest["status"] in USABLE:
            continue
        else:
            raise ValueError(f"{sequence_id} is {manifest['status']}; run `resume-chain` first")
    return submitted


def _retarget(directory, manifest, new_sigma):
    """Point a never-started Stage A input at its parent's current checkpoint (no results exist yet)."""
    record = manifest["stages"]["A"]
    data = json.loads(Path(record["input"]).read_text())
    if Path(data["DCA"]["initial-self-energy"]) == Path(new_sigma):
        return False
    data["DCA"]["initial-self-energy"] = str(new_sigma)
    Path(record["input"]).write_text(json.dumps(data, indent=2) + "\n")
    record.update(input_sha256=sha256_file(record["input"]), initial_self_energy=str(new_sigma))
    manifest["parent"]["checkpoint"] = str(new_sigma)
    return True


def resume_chain(cluster, direction):
    """Make a broken chain submittable again without repeating completed calculations.

    Completed sequences are kept. The first sequence that ran and failed gets a new attempt (new folders,
    new seeds, previous attempt preserved). Sequences that never started (cancelled by the invalid
    dependency, or never submitted) are reset to `prepared` and pointed at their parent's current
    checkpoint. Then run `submit-chain`."""
    actions = []
    restart_from = None
    for sequence_id in chain(cluster, direction):
        directory = sequence_directory(sequence_matrix()[sequence_id])
        with _submission_lock(manifest_path(directory), wait=False):
            manifest = load_manifest(directory)
            status = manifest["status"]
            if status in USABLE:
                if restart_from is not None:
                    raise ValueError(f"{sequence_id} completed after an earlier failure; inspect manually")
                continue
            if status in ACTIVE and queue_state(manifest["slurm"].get("job_id")):
                raise ValueError(f"{sequence_id} is still queued or running (job {manifest['slurm']['job_id']})")
            ran = "runtime" in manifest
            spec, settings = manifest["sequence"], settings_for(manifest)
            if manifest["profile"] == "production":
                wall, estimate = wall_request(spec["cluster"], spec["U"], spec["beta"], settings["iterations_A"])
                manifest["slurm"].update(wall_request=wall, estimated_seconds=estimate)
            manifest["slurm"]["memory_per_cpu_mb"] = settings["memory_per_cpu_mb"]
            manifest["slurm"].pop("memory", None)
            if ran and restart_from is not None:
                raise ValueError(f"{sequence_id} ran after an earlier failure; inspect manually")
            if ran:
                attempt = manifest["attempt"] + 1
                old = {"attempt": manifest["attempt"], "status": status, "stages": manifest["stages"],
                       "runtime": manifest.get("runtime"), "slurm_job_id": manifest["slurm"].get("job_id"),
                       "archived_utc": now()}
                sigma = (checkpoint_of(load_manifest(manifest["parent"]["directory"])) if manifest["parent"] else "zero")
                stages = _stage_records(directory, spec, manifest["profile"], settings, attempt, sigma)
                script = directory / script_name(attempt)
                script.write_text(slurm_script(directory, manifest["slurm"]["job_name"], manifest["slurm"]["wall_request"],
                                               settings["memory_per_cpu_mb"], settings["ranks"], attempt))
                manifest["previous_attempts"].append(old)
                manifest.pop("runtime", None)
                manifest.update(attempt=attempt, stages=stages, status="prepared")
                if manifest["parent"]:
                    manifest["parent"]["checkpoint"] = str(sigma)
                manifest["slurm"].update(script=str(script), script_sha256=sha256_file(script))
                actions.append((sequence_id, f"new attempt {attempt:02d}"))
            else:
                if manifest["parent"]:
                    _retarget(directory, manifest, checkpoint_of(load_manifest(manifest["parent"]["directory"])))
                script = directory / script_name(manifest["attempt"])
                script.write_text(slurm_script(directory, manifest["slurm"]["job_name"], manifest["slurm"]["wall_request"],
                                               settings["memory_per_cpu_mb"], settings["ranks"], manifest["attempt"]))
                manifest["slurm"].update(script=str(script), script_sha256=sha256_file(script))
                manifest["status"] = "prepared"
                actions.append((sequence_id, "reset to prepared (never started); Slurm script regenerated"))
            restart_from = restart_from or sequence_id
            _write_manifest(manifest_path(directory), manifest)
    return actions


# ----------------------------------------------------------------------------- in-job checks
def _finite_list(values):
    """JSON-safe list (the manifest writer refuses NaN/inf)."""
    return [float(x) if np.isfinite(x) else repr(float(x)) for x in np.ravel(values)]


def _steps(handle):
    return sorted(int(key[5:]) for key in handle if key.startswith("step_"))


def _matrix(group, name):
    data = np.asarray(group[f"functions/{name}"][()])
    return data.reshape(data.shape[0], data.shape[1], 2, 2)


def classify_stage_a(h5_path, exit_code, cap, accuracy, ranks=None, measurements_per_rank=None):
    """EARLY_CONVERGED / CAP_REACHED (Stage B launches) or FAILED (fatal), with evidence and warnings."""
    result = {"exit_code": int(exit_code), "cap": int(cap), "accuracy": float(accuracy), "warnings": []}

    def failed(reason):
        result.update(stop_reason="FAILED", reason=reason)
        return result

    if exit_code != 0:
        return failed(f"main_dca exit code {exit_code}")
    if not Path(h5_path).is_file():
        return failed("missing Stage A HDF5 file")
    try:
        with h5py.File(h5_path, "r") as handle:
            steps = _steps(handle)
            if not steps or steps != list(range(len(steps))):
                return failed(f"step groups not contiguous: {steps}")
            last = handle[f"step_{steps[-1]}"]
            completed = int(np.ravel(last["DCA-loop-functions/completed-iteration"][()])[-1])
            m = completed + 1
            if m != len(steps) or m > cap:
                return failed(f"completed-iteration {completed} inconsistent with {len(steps)} steps and cap {cap}")
            l2 = np.asarray(last["DCA-loop-functions/L2_Sigma_difference"][()], dtype=float)[:m]
            sigma = np.asarray(last["functions/Self_Energy"][()])
            loop = {key: np.asarray(last[f"DCA-loop-functions/{key}"][()], dtype=float)[:m]
                    for key in ("sign", "density", "expansion_order", "chemical-potential")}
            times = np.asarray(last["DCA-loop-functions/times_per_mpi_task"][()], dtype=float)[:m] \
                if "DCA-loop-functions/times_per_mpi_task" in last else np.array([])
            rank_measurements = np.asarray(last["actual/rank_measurements"][()]).tolist() if "actual" in last else None
    except (OSError, KeyError, ValueError) as error:
        return failed(f"unreadable Stage A HDF5: {type(error).__name__}: {error}")
    result.update(m=m, L2=_finite_list(l2), final_L2=_finite_list(l2[-1:])[0] if len(l2) else None,
                  rank_measurements=rank_measurements, times_per_mpi_task=_finite_list(times),
                  **{key: _finite_list(value) for key, value in loop.items()})
    if len(l2) != m or not np.all(np.isfinite(l2)) or not np.all(np.isfinite(sigma)):
        return failed("non-finite L2 or Self_Energy")
    if measurements_per_rank is not None and rank_measurements != [measurements_per_rank] * ranks:
        result["warnings"].append(f"rank measurements {rank_measurements}, expected {ranks} x {measurements_per_rank}")
    result["warnings"] += _loop_warnings(loop)
    below = np.flatnonzero(l2 < accuracy)
    result["threshold_iteration"] = int(below[0]) + 1 if below.size else None
    if l2[-1] < accuracy:
        result.update(stop_reason="EARLY_CONVERGED", reason=f"L2 {l2[-1]:.4e} < {accuracy:g} at iteration {m}")
    elif m == cap:
        result.update(stop_reason="CAP_REACHED", reason=f"cap {cap} reached; final L2 {l2[-1]:.4e} >= {accuracy:g}")
        result["warnings"].append(f"CAP_REACHED: native threshold {accuracy:g} not met in {cap} iterations "
                                  f"(final L2 {l2[-1]:.4e}); not converged by the native criterion")
    else:
        return failed(f"stopped at iteration {m} < cap {cap} with L2 {l2[-1]:.4e} >= {accuracy:g}")
    return result


def _loop_warnings(loop):
    warnings = []
    if np.any(np.abs(loop["sign"] - 1) > 1e-6):
        warnings.append(f"average sign (rank-0 HDF5 value) deviates from 1: min {np.min(loop['sign']):.6f}")
    if np.any(np.abs(loop["density"] - 1) > 1e-3):
        warnings.append(f"density deviates from 1: {_finite_list(loop['density'])}")
    if np.any(np.abs(loop["chemical-potential"]) > 0):
        warnings.append(f"chemical potential not 0: {_finite_list(loop['chemical-potential'])}")
    return warnings


def slurm_seconds(text):
    """Seconds in a Slurm duration such as 45:00, 10:00:00 or 1-02:03:04; None if unparsable."""
    match = re.fullmatch(r"(?:(\d+)-)?(?:(\d+):)?(\d+):(\d+)", text.strip())
    if not match:
        return None
    days, hours, minutes, seconds = (int(x) if x else 0 for x in match.groups())
    return ((days * 24 + hours) * 60 + minutes) * 60 + seconds


def slurm_remaining_seconds():
    job = os.environ.get("SLURM_JOB_ID")
    if not job:
        return None
    return slurm_seconds(subprocess.run(["squeue", "-h", "-j", job, "-o", "%L"], capture_output=True, text=True).stdout)


def _stdout_facts(path):
    text = Path(path).read_text(errors="replace") if Path(path).is_file() else ""
    mu = re.findall(r"chemical-potential from Sigma file:\s*(\S+)", text)
    return {"total_measurements": [int(x) for x in re.findall(r"Total number of measurements:\s*(\d+)", text)],
            "printed_sign": [float(x) for x in re.findall(r"^\s*sign\s*:\s*(\S+)", text, re.M)],
            "sigma_file_read": "reading Sigma File" in text,
            "chemical_potential_from_file": [float(x) for x in mu],
            "final_output_written": "final output written to file" in text}


def _step_resources(step):
    """Elapsed and MaxRSS of a finished job step from sacct (best effort; accounting may lag)."""
    job = os.environ.get("SLURM_JOB_ID")
    if not job:
        return None
    text = subprocess.run(["sacct", "-n", "-P", "-j", f"{job}.{step}", "-o", "Elapsed,MaxRSS,State"],
                          capture_output=True, text=True).stdout.strip()
    return text or None


def _job_check(manifest):
    job = os.environ.get("SLURM_JOB_ID")
    if not job or manifest["slurm"].get("job_id") not in (None, job):
        raise RuntimeError("Not running inside the recorded Slurm job")
    return job


def bath_identity(source_h5, target_h5):
    """max |G0_target(step 0) - (Gbar^-1 + Sigma)^-1| / max |G0_target| with the last stored Gbar and Sigma of
    source: proves the target run started from the source's final Sigma."""
    with h5py.File(source_h5, "r") as a, h5py.File(target_h5, "r") as b:
        last = a[f"step_{_steps(a)[-1]}"]
        sigma, gbar = _matrix(last, "Self_Energy"), _matrix(last, "cluster_greens_function_G_k_w")
        g0 = _matrix(b["step_0"], "cluster_excluded_greens_function_G0_k_w")
    predicted = np.linalg.inv(np.linalg.inv(gbar) + sigma)
    return float(np.abs(predicted - g0).max() / np.abs(g0).max())


def worker_start(directory):
    """Fatal pre-run checks: job identity, executable, inputs, no existing results, parent checkpoint."""
    directory = Path(directory).resolve()
    with _submission_lock(manifest_path(directory)):
        manifest = load_manifest(directory)
        job = _job_check(manifest)
        problems = []
        if manifest["status"] not in ("submitting", "submitted"):
            problems.append(f"status {manifest['status']}")
        if manifest["profile"] == "production" and not str(directory).startswith(str(ROOT / "points")):
            problems.append("production sequence outside points/")
        if manifest["profile"] == "smoke" and not str(directory).startswith(str(ROOT / "preflight/runner_smoke")):
            problems.append("smoke sequence outside preflight/runner_smoke/")
        if executable_sha256() != manifest["executable"]["sha256"]:
            problems.append("executable sha256 changed since prepare")
        if os.environ.get("SLURM_CPUS_PER_TASK", "1") != "1":
            problems.append(f"SLURM_CPUS_PER_TASK={os.environ['SLURM_CPUS_PER_TASK']} (expected 1): srun would abort; "
                            f"check the memory request against MaxMemPerCPU={MAX_MEM_PER_CPU_MB} MB")
        settings = settings_for(manifest)
        spec = manifest["sequence"]
        for stage in ("A", "B"):
            record = manifest["stages"][stage]
            if sha256_file(record["input"]) != record["input_sha256"]:
                problems.append(f"Stage {stage} input modified")
            try:
                check_input(json.loads(Path(record["input"]).read_text()), spec["cluster"], spec["U"], spec["beta"],
                            stage, settings)
            except ValueError as error:
                problems.append(str(error))
            if (Path(record["directory"]) / "results/dca_sp.hdf5").exists():
                problems.append(f"Stage {stage} results already exist")
        parent_record = None
        if manifest["parent"]:
            parent = load_manifest(manifest["parent"]["directory"])
            checkpoint = checkpoint_of(parent)
            parent_record = {"id": parent["sequence"]["id"], "status": parent["status"],
                             "attempt": parent["attempt"], "checkpoint": str(checkpoint),
                             "stop_reason_A": parent["stages"]["A"].get("stop_reason"),
                             "verified_sha256": parent["stages"]["B"].get("results_sha256")}
            if parent["status"] not in USABLE:
                problems.append(f"parent {parent['sequence']['id']} is {parent['status']}")
            elif not checkpoint.is_file():
                problems.append(f"parent checkpoint missing: {checkpoint}")
            else:
                parent_record["runtime_sha256"] = sha256_file(checkpoint)
                if parent_record["runtime_sha256"] != parent_record["verified_sha256"]:
                    problems.append("parent checkpoint differs from the file its verify-b checked")
                elif Path(manifest["stages"]["A"]["initial_self_energy"]) != checkpoint:
                    problems.append("Stage A input does not point at the parent's current checkpoint")
                else:
                    try:
                        problems += check_initial_sigma(manifest["stages"]["A"]["input"])
                    except (OSError, KeyError, ValueError) as error:
                        problems.append(f"parent checkpoint unreadable: {type(error).__name__}: {error}")
        ldd = subprocess.run(["ldd", str(EXE)], capture_output=True, text=True)
        if "not found" in ldd.stdout:
            problems.append("missing shared libraries")
        head = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--untracked-files=no"],
                               capture_output=True, text=True).stdout
        manifest["runtime"] = {"job_id": job, "host": os.uname().nodename, "started_utc": now(),
                               "ntasks": os.environ.get("SLURM_NTASKS"), "git_head": head,
                               "git_tracked_diff_sha256": hashlib.sha256(dirty.encode()).hexdigest(),
                               "modules": os.environ.get("LOADEDMODULES", ""), "parent_checkpoint": parent_record,
                               "fatal": problems}
        manifest["slurm"]["job_id"] = job
        manifest["status"] = "FAILED_PREFLIGHT" if problems else "running_A"
        _write_manifest(manifest_path(directory), manifest)
    _refresh_summary()
    if problems:
        print("worker-start FATAL:\n  " + "\n  ".join(problems), file=sys.stderr)
        return 1
    return 0


def gate_a(directory, exit_code, elapsed):
    directory = Path(directory).resolve()
    manifest = load_manifest(directory)
    _job_check(manifest)
    settings = settings_for(manifest)
    stage_dir = Path(manifest["stages"]["A"]["directory"])
    h5 = stage_dir / "results/dca_sp.hdf5"
    result = classify_stage_a(h5, exit_code, settings["iterations_A"], settings["accuracy_A"],
                              settings["ranks"], settings["measurements"] // settings["ranks"])
    result["elapsed_seconds"] = int(elapsed)
    result["step_resources"] = _step_resources(0)
    facts = _stdout_facts(stage_dir / "main_dca_stdout.log")
    result["stdout"] = facts
    fatal = [] if result["stop_reason"] != "FAILED" else [result["reason"]]
    if not fatal:
        if not facts["final_output_written"]:
            fatal.append("stdout lacks 'final output written to file'")
        if facts["total_measurements"] != [settings["measurements"]] * result["m"]:
            result["warnings"].append(f"printed measurement totals {facts['total_measurements']}")
        if facts["printed_sign"] and min(facts["printed_sign"]) < 1 - 1e-6:
            result["warnings"].append(f"printed global sign below 1: min {min(facts['printed_sign'])}")
        if manifest["parent"]:
            try:
                deviation = bath_identity(manifest["runtime"]["parent_checkpoint"]["checkpoint"], h5)
                result["parent_restart_identity_max_relative_deviation"] = _finite_list([deviation])[0]
                if not deviation <= BATH_TOLERANCE:
                    fatal.append(f"Stage A did not start from the parent's final Sigma (bath deviation {deviation:.2e})")
            except (OSError, KeyError, ValueError, np.linalg.LinAlgError) as error:
                fatal.append(f"parent restart check failed: {type(error).__name__}: {error}")
        result["results_sha256"] = sha256_file(h5)
        b_input = json.loads(Path(manifest["stages"]["B"]["input"]).read_text())
        if Path(b_input["DCA"]["initial-self-energy"]).resolve() != h5.resolve():
            fatal.append("Stage B input does not point at this Stage A file")
        fatal += check_initial_sigma(manifest["stages"]["B"]["input"])
        remaining = slurm_remaining_seconds()
        needed = 2.0 * 1.6 * elapsed / result["m"] + 600
        result.update(remaining_seconds=remaining, needed_seconds_for_B=round(needed))
        if remaining is not None and remaining < needed:
            fatal.append(f"remaining wall time {remaining} s < {needed:.0f} s needed for Stage B")
    result["fatal"] = fatal
    result["stage_B_launch"] = "NOT_LAUNCHED" if fatal else "LAUNCHED"
    _write_manifest(stage_dir / "manifest.json", {"sequence": manifest["sequence"]["id"], "stage": "A",
                                                   "written_utc": now(), **result})
    with _submission_lock(manifest_path(directory)):
        manifest = load_manifest(directory)
        manifest["stages"]["A"].update(result)
        manifest["status"] = "FAILED_A" if fatal else "running_B"
        _write_manifest(manifest_path(directory), manifest)
    _refresh_summary()
    print(f"gate-a: {result['stop_reason']} ({result['reason']}); Stage B {result['stage_B_launch']}"
          + "".join(f"\n  FATAL {p}" for p in fatal) + "".join(f"\n  warning {w}" for w in result["warnings"]))
    return 1 if fatal else 0


def verify_b(directory, exit_code, elapsed):
    """Fatal: anything that makes the Stage B checkpoint unusable or shows a wrong restart.
    Warnings (exit 0): measurement counts, JK coverage, sum rule, sign, density."""
    directory = Path(directory).resolve()
    manifest = load_manifest(directory)
    _job_check(manifest)
    settings = settings_for(manifest)
    stage_dir = Path(manifest["stages"]["B"]["directory"])
    h5 = stage_dir / "results/dca_sp.hdf5"
    a_h5 = Path(manifest["stages"]["A"]["directory"]) / "results/dca_sp.hdf5"
    facts = _stdout_facts(stage_dir / "main_dca_stdout.log")
    result = {"exit_code": int(exit_code), "elapsed_seconds": int(elapsed), "stdout": facts,
              "physical_iteration": manifest["stages"]["A"]["m"] + 1, "step_resources_A": _step_resources(0),
              "step_resources_B": _step_resources(1)}
    fatal, warnings = [], []
    if exit_code != 0:
        fatal.append(f"main_dca exit code {exit_code}")
    if not h5.is_file():
        fatal.append("missing Stage B HDF5 file")
    else:
        try:
            if sha256_file(a_h5) != manifest["stages"]["A"]["results_sha256"]:
                fatal.append("Stage A checkpoint changed during Stage B")
            with h5py.File(h5, "r") as handle:
                steps = _steps(handle)
                group = handle["step_0"]
                completed = int(np.ravel(group["DCA-loop-functions/completed-iteration"][()])[-1])
                if steps != [0] or completed != 0:
                    fatal.append(f"expected one completed iteration, found steps {steps}, completed {completed}")
                sigma = np.asarray(group["functions/Self_Energy"][()])
                if sigma.shape[:2] != (2 * settings["n_frequencies"], N_C[manifest["sequence"]["cluster"]]) \
                        or not np.all(np.isfinite(sigma)):
                    fatal.append(f"Stage B Self_Energy invalid: shape {sigma.shape}, finite {np.all(np.isfinite(sigma))}")
                ranks = np.asarray(group["actual/rank_measurements"][()]).tolist()
                if ranks != [settings["measurements"] // settings["ranks"]] * settings["ranks"]:
                    warnings.append(f"rank measurements {ranks}")
                coverage = {}
                for name in ("Self_Energy-error", "G_k_w-error", "G_r_w-error"):
                    if f"functions/{name}" not in group:
                        warnings.append(f"{name} missing: no native JK errors")
                        continue
                    error = _matrix(group, name)
                    diagonal = np.stack([error[..., 0, 0], error[..., 1, 1]])
                    coverage[name] = {"spin_diagonal_entries": int(diagonal.size),
                                      "nonzero_finite": int(np.sum(np.isfinite(diagonal) & (np.abs(diagonal) > 0)))}
                    if coverage[name]["nonzero_finite"] != coverage[name]["spin_diagonal_entries"]:
                        warnings.append(f"{name}: zero or non-finite spin-diagonal JK errors; not valid error bars there")
                solver = group["CT-AUX-SOLVER-functions"]
                charge = np.ravel(solver["charge-cluster-moment"][()]) if "charge-cluster-moment" in solver else np.array([np.nan])
                magnetic = np.ravel(solver["magnetic-cluster-moment"][()]) if "magnetic-cluster-moment" in solver else np.array([np.nan])
                sum_rule = float(np.max(np.abs(2 * charge + magnetic - 1)))
                if not sum_rule <= 1e-8 or "G_r_t" not in solver:
                    warnings.append(f"equal-time data: G_r_t present {'G_r_t' in solver}, "
                                    f"max|2*charge + magnetic - 1| = {sum_rule:.2e}")
                loop = {key: np.ravel(group[f"DCA-loop-functions/{key}"][()])[:1].astype(float)
                        for key in ("sign", "density", "chemical-potential")}
                warnings += _loop_warnings(loop)
                l2 = float(np.ravel(group["DCA-loop-functions/L2_Sigma_difference"][()])[0])
                result.update(jackknife_coverage=coverage, double_occupancy_per_site=_finite_list(charge),
                              equal_time_sum_rule_max_deviation=_finite_list([sum_rule])[0],
                              L2_B_vs_input=_finite_list([l2])[0], hdf5_rank0_sign=_finite_list(loop["sign"])[0],
                              density=_finite_list(loop["density"])[0], rank_measurements=ranks,
                              expansion_order=_finite_list(np.ravel(group["DCA-loop-functions/expansion_order"][()])[:1])[0],
                              times_per_mpi_task=_finite_list(np.ravel(group["DCA-loop-functions/times_per_mpi_task"][()])[:1]))
            deviation = bath_identity(a_h5, h5)
            result["bath_identity_max_relative_deviation"] = _finite_list([deviation])[0]
            if not deviation <= BATH_TOLERANCE:
                fatal.append(f"Stage B bath is not built from Stage A's last Sigma (deviation {deviation:.2e})")
            result["results_sha256"] = sha256_file(h5)
        except (OSError, KeyError, ValueError, np.linalg.LinAlgError) as error:
            fatal.append(f"unreadable Stage B output: {type(error).__name__}: {error}")
    if not facts["sigma_file_read"] or facts["chemical_potential_from_file"] != [0.0]:
        fatal.append(f"stdout: Sigma file read {facts['sigma_file_read']}, mu {facts['chemical_potential_from_file']}")
    if not facts["final_output_written"]:
        fatal.append("stdout lacks 'final output written to file'")
    if facts["total_measurements"] != [settings["measurements"]]:
        warnings.append(f"printed measurement totals {facts['total_measurements']}")
    result["printed_global_sign"] = facts["printed_sign"][-1] if facts["printed_sign"] else None
    if result["printed_global_sign"] is not None and result["printed_global_sign"] < 1 - 1e-6:
        warnings.append(f"printed global sign {result['printed_global_sign']}")
    result.update(fatal=fatal, warnings=warnings, status="FAILED" if fatal else "VERIFIED")
    _write_manifest(stage_dir / "primary_manifest.json", {
        "sequence": manifest["sequence"]["id"], "stage": "B", "written_utc": now(),
        "input_checkpoint": {"path": str(a_h5), "sha256": manifest["stages"]["A"].get("results_sha256"),
                             "stage_A_stop_reason": manifest["stages"]["A"]["stop_reason"],
                             "stage_A_iterations": manifest["stages"]["A"]["m"]},
        **result})
    with _submission_lock(manifest_path(directory)):
        manifest = load_manifest(directory)
        manifest["stages"]["B"].update(result)
        manifest["convergence_classification"] = manifest["stages"]["A"]["stop_reason"]
        manifest["warnings"] = manifest["stages"]["A"].get("warnings", []) + warnings
        manifest["status"] = "FAILED_B" if fatal else "COMPLETED_PENDING_REVIEW"
        manifest["finished_utc"] = now()
        _write_manifest(manifest_path(directory), manifest)
    _refresh_summary()
    print(f"verify-b: {result['status']}" + "".join(f"\n  FATAL {p}" for p in fatal)
          + "".join(f"\n  warning {w}" for w in warnings))
    return 1 if fatal else 0


def set_time_limit(directory, limit, reason):
    """Reduce the time limit of a PENDING job in place (scontrol update); job ID and dependency are kept.
    Records the change in the manifest. Never raises a limit and never touches running or finished jobs."""
    directory = Path(directory).resolve()
    new_seconds = slurm_seconds(limit)
    if new_seconds is None or new_seconds < 3600:
        raise ValueError(f"time limit {limit!r} must be HH:MM:SS and at least 1 h")
    with _submission_lock(manifest_path(directory), wait=False):
        manifest = load_manifest(directory)
        job = manifest["slurm"].get("job_id")
        state = queue_state(job)
        if state != "PENDING":
            raise ValueError(f"{manifest['sequence']['id']}: job {job} is {state or 'not queued'}; only pending jobs are changed")
        current = subprocess.run(["squeue", "-h", "-j", str(job), "-o", "%l"], capture_output=True, text=True).stdout.strip()
        if slurm_seconds(current) is None or new_seconds > slurm_seconds(current):
            raise ValueError(f"{manifest['sequence']['id']}: {limit} would not reduce the current limit {current}")
        subprocess.run(["scontrol", "update", f"JobId={job}", f"TimeLimit={limit}"], capture_output=True, text=True, check=True)
        applied = subprocess.run(["squeue", "-h", "-j", str(job), "-o", "%l"], capture_output=True, text=True).stdout.strip()
        if slurm_seconds(applied) != new_seconds:
            raise RuntimeError(f"{manifest['sequence']['id']}: Slurm reports {applied!r} after setting {limit}")
        manifest["slurm"].setdefault("time_limit_updates", []).append(
            {"job_id": job, "from": current, "to": applied, "utc": now(), "reason": reason})
        manifest["slurm"]["time_limit"] = applied
        _write_manifest(manifest_path(directory), manifest)
    _refresh_summary()
    return current, applied


# ----------------------------------------------------------------------------- summaries
SUMMARY_COLUMNS = ["sequence", "cluster", "direction", "U", "beta", "status", "attempt", "job_id", "dependency",
                   "parent", "initial_sigma", "stop_reason", "m_A", "threshold_iteration", "final_L2_A", "L2_B",
                   "physical_iteration_B", "printed_sign_B", "double_occupancy_mean", "elapsed_A_s", "elapsed_B_s",
                   "wall_request", "n_warnings", "fatal", "directory"]


def summary_rows():
    rows = []
    for path in sorted((ROOT / "points").rglob("sequence_manifest.json")):
        m = json.loads(path.read_text())
        a, b, s = m["stages"]["A"], m["stages"]["B"], m["sequence"]
        d = [x for x in b.get("double_occupancy_per_site", []) if isinstance(x, float)]
        fatal = (m.get("runtime", {}).get("fatal") or []) + a.get("fatal", []) + b.get("fatal", [])
        rows.append({"sequence": s["id"], "cluster": s["cluster"], "direction": s["direction"], "U": f"{s['U']:g}",
                     "beta": f"{s['beta']:g}", "status": m["status"], "attempt": m.get("attempt", 1),
                     "job_id": m["slurm"].get("job_id", ""), "dependency": m["slurm"].get("dependency") or "",
                     "parent": (m["parent"] or {}).get("id", ""), "initial_sigma": a["initial_self_energy"],
                     "stop_reason": a.get("stop_reason", ""), "m_A": a.get("m", ""),
                     "threshold_iteration": a.get("threshold_iteration") or "", "final_L2_A": a.get("final_L2", ""),
                     "L2_B": b.get("L2_B_vs_input", ""), "physical_iteration_B": b.get("physical_iteration", ""),
                     "printed_sign_B": b.get("printed_global_sign", ""),
                     "double_occupancy_mean": f"{np.mean(d):.6f}" if d else "",
                     "elapsed_A_s": a.get("elapsed_seconds", ""), "elapsed_B_s": b.get("elapsed_seconds", ""),
                     "wall_request": m["slurm"].get("time_limit", m["slurm"]["wall_request"]),
                     "n_warnings": len(m.get("warnings", a.get("warnings", []))), "fatal": " | ".join(fatal),
                     "directory": str(path.parent.relative_to(ROOT.parent))})
    return rows


def _refresh_summary():
    """Rewrite manifests/sweep_summary.csv from all production manifests (best effort, atomic)."""
    try:
        folder = ROOT / "manifests"
        folder.mkdir(parents=True, exist_ok=True)
        temporary = folder / f".sweep_summary.{os.getpid()}.tmp"
        with temporary.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=SUMMARY_COLUMNS)
            writer.writeheader()
            writer.writerows(summary_rows())
        os.replace(temporary, folder / "sweep_summary.csv")
    except (OSError, KeyError, ValueError) as error:
        print(f"summary not refreshed: {error}", file=sys.stderr)


def write_index():
    """results_index.csv: the final regular iteration of every completed point (input of extract_observables.py)."""
    rows = []
    for path in sorted((ROOT / "points").rglob("sequence_manifest.json")):
        m = json.loads(path.read_text())
        if m["status"] not in USABLE:
            continue
        a, spec = m["stages"]["A"], m["sequence"]
        data = json.loads(Path(a["input"]).read_text())
        rows.append({"sequence": spec["id"], "U_over_t": f"{spec['U']:g}",
                     "sweep": {"up": "ascending", "down": "descending"}[spec["direction"]], "iteration": a["m"],
                     "stop_reason": a["stop_reason"], "beta_t": f"{spec['beta']:g}",
                     "expansion_parameter_K": data["CT-AUX"]["expansion-parameter-K"],
                     "hdf5": str(Path(a["directory"]) / "results/dca_sp.hdf5")})
    with (ROOT / "results_index.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["sequence", "U_over_t", "sweep", "iteration", "stop_reason",
                                                    "beta_t", "expansion_parameter_K", "hdf5"])
        writer.writeheader()
        writer.writerows(rows)
    return ROOT / "results_index.csv", len(rows)


def status():
    rows = []
    for path in sorted(ROOT.rglob("sequence_manifest.json")):
        manifest = json.loads(path.read_text())
        stage_a = manifest["stages"]["A"]
        job = manifest["slurm"].get("job_id", "")
        rows.append((manifest["sequence"]["id"], manifest["status"], stage_a.get("stop_reason", ""),
                     str(stage_a.get("m", "")), str(job), str(queue_state(job) or "") if job else "",
                     str(path.parent.relative_to(ROOT))))
    for row in rows:
        print("  ".join(row))
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("matrix", "status", "summary", "index"):
        commands.add_parser(name)
    commands.add_parser("prepare").add_argument("sequence")
    commands.add_parser("prepare-smoke").add_argument("scenario", choices=sorted(SMOKE_SCENARIOS))
    for name in ("prepare-chain", "submit-chain", "resume-chain"):
        sub = commands.add_parser(name)
        sub.add_argument("cluster", choices=sorted(CLUSTERS))
        sub.add_argument("direction", choices=("up", "down"))
        if name == "submit-chain":
            sub.add_argument("--dry-run", action="store_true", help="check and print the sbatch command; submit nothing")
    sub = commands.add_parser("submit")
    sub.add_argument("directory")
    sub.add_argument("--dry-run", action="store_true", help="check and print the sbatch command; submit nothing")
    commands.add_parser("worker-start").add_argument("directory")
    for name in ("gate-a", "verify-b"):
        sub = commands.add_parser(name)
        sub.add_argument("directory")
        sub.add_argument("--rc", type=int, required=True)
        sub.add_argument("--elapsed", type=int, required=True)
    sub = commands.add_parser("set-time-limit")
    sub.add_argument("directory")
    sub.add_argument("limit")
    sub.add_argument("--reason", required=True)
    args = parser.parse_args(argv)
    if args.command == "matrix":
        print("sequences, points:", write_matrix())
    elif args.command == "status":
        status()
    elif args.command == "index":
        print("%s (%d points)" % write_index())
    elif args.command == "summary":
        _refresh_summary()
        print(ROOT / "manifests/sweep_summary.csv")
    elif args.command == "prepare":
        prepare(args.sequence)
        print(manifest_path(sequence_directory(sequence_matrix()[args.sequence])))
    elif args.command == "prepare-smoke":
        prepare_smoke(args.scenario)
        print(ROOT / "preflight/runner_smoke" / args.scenario)
    elif args.command == "prepare-chain":
        print("prepared:", prepare_chain(args.cluster, args.direction))
    elif args.command == "submit-chain":
        for row in submit_chain(args.cluster, args.direction, args.dry_run):
            print(("checked %s (dry run) job %s dependency %s" if args.dry_run else "submitted %s job %s dependency %s") % row)
        _refresh_summary()
    elif args.command == "resume-chain":
        for row in resume_chain(args.cluster, args.direction):
            print("%s: %s" % row)
    elif args.command == "submit":
        print(submit(args.directory, args.dry_run))
    elif args.command == "worker-start":
        return worker_start(args.directory)
    elif args.command == "gate-a":
        return gate_a(args.directory, args.rc, args.elapsed)
    elif args.command == "verify-b":
        return verify_b(args.directory, args.rc, args.elapsed)
    elif args.command == "set-time-limit":
        print("%s -> %s" % set_time_limit(args.directory, args.limit, args.reason))
    return 0


if __name__ == "__main__":
    sys.exit(main())

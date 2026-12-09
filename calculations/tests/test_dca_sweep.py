"""Offline tests for calculations/dca_sweep.py (no solver runs, no submissions; Slurm is faked)."""
import importlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


REPO = Path(__file__).resolve().parents[2]


@pytest.fixture()
def study(tmp_path, monkeypatch):
    exe = tmp_path / "main_dca"
    exe.write_bytes(b"stand-in executable for offline tests")
    monkeypatch.setenv("DCA_STUDY_ROOT", str(tmp_path / "runs"))
    monkeypatch.setenv("DCA_EXECUTABLE", str(exe))
    monkeypatch.setenv("HDF5_ROOT", "/opt/hdf5")
    for key, value in (("ACCOUNT", "test-account"), ("PARTITION", "campus"), ("QOS", "campus"),
                       ("CONSTRAINT", "cascadelake"), ("MAIL_USER", "user@example.org")):
        monkeypatch.setenv(f"DCA_SLURM_{key}", value)
    monkeypatch.delenv("DCA_SEEDS", raising=False)
    import dca_sweep
    return importlib.reload(dca_sweep)


def fake_stage_a(path, l2, cap, ranks=4, per_rank=25000, sigma_value=1.0, steps=None):
    """Minimal Stage A file with the native layout: steps 0..m-1, L2 padded with zeros to the cap."""
    m = len(l2)
    padded = np.zeros(cap)
    padded[:m] = l2
    with h5py.File(path, "w") as handle:
        for step in range(m if steps is None else steps):
            group = handle.create_group(f"step_{step}")
            loop = group.create_group("DCA-loop-functions")
            loop["completed-iteration"] = np.array([step])
            loop["L2_Sigma_difference"] = padded
            for key in ("sign", "density", "expansion_order", "chemical-potential"):
                loop[key] = np.ones(cap)
            group["functions/Self_Energy"] = np.full((8, 2, 2, 1, 2, 1), sigma_value, dtype=complex)
            group["actual/rank_measurements"] = np.full(ranks, per_rank)
    return path


def test_classification_paths(study, tmp_path):
    classify = study.classify_stage_a
    early = classify(fake_stage_a(tmp_path / "e.h5", [0.2, 0.01, 0.004], 15), 0, 15, 0.005, 4, 25000)
    assert (early["stop_reason"], early["m"], early["threshold_iteration"]) == ("EARLY_CONVERGED", 3, 3)
    cap = classify(fake_stage_a(tmp_path / "c.h5", [0.2] + [0.006] * 14, 15), 0, 15, 0.005, 4, 25000)
    assert (cap["stop_reason"], cap["m"], cap["threshold_iteration"]) == ("CAP_REACHED", 15, None)
    # threshold met exactly at the cap counts as converged, not capped
    last = classify(fake_stage_a(tmp_path / "l.h5", [0.2] * 14 + [0.001], 15), 0, 15, 0.005, 4, 25000)
    assert last["stop_reason"] == "EARLY_CONVERGED"
    # an earlier dip below threshold followed by a rise cannot happen natively, but is reported
    assert cap["final_L2"] == pytest.approx(0.006)


def test_count_mismatch_is_warning_not_fatal(study, tmp_path):
    result = study.classify_stage_a(fake_stage_a(tmp_path / "a.h5", [0.2, 0.004], 15, per_rank=20000), 0, 15, 0.005, 4, 25000)
    assert result["stop_reason"] == "EARLY_CONVERGED"
    assert any("rank measurements" in w for w in result["warnings"])
    cap = study.classify_stage_a(fake_stage_a(tmp_path / "c.h5", [0.2] + [0.006] * 14, 15), 0, 15, 0.005, 4, 25000)
    assert any(w.startswith("CAP_REACHED") for w in cap["warnings"])


@pytest.mark.parametrize("case", ["exit", "missing", "nan", "short", "steps", "corrupt"])
def test_failure_paths(study, tmp_path, case):
    path = tmp_path / "a.h5"
    rc, per_rank = 0, 25000
    if case == "exit":
        fake_stage_a(path, [0.2, 0.004], 15)
        rc = 137
    elif case == "nan":
        fake_stage_a(path, [0.2, 0.004], 15, sigma_value=np.nan)
    elif case == "short":  # stopped before the cap without crossing the threshold
        fake_stage_a(path, [0.2, 0.05], 15)
    elif case == "steps":  # completed-iteration disagrees with the step groups
        fake_stage_a(path, [0.2, 0.004], 15, steps=1)
        with h5py.File(path, "a") as handle:
            del handle["step_0/DCA-loop-functions/completed-iteration"]
            handle["step_0/DCA-loop-functions/completed-iteration"] = np.array([1])
    elif case == "corrupt":
        path.write_bytes(b"not an hdf5 file")
    result = study.classify_stage_a(path, rc, 15, 0.005, 4, per_rank)
    assert result["stop_reason"] == "FAILED", result
    json.dumps(result, allow_nan=False)  # manifests must stay writable


def test_production_inputs_fixed(study):
    for stage in ("A", "B"):
        data = study.build_input("4A", 8.0, 25.0, stage, study.PRODUCTION, 123456789, "/tmp/x", "zero")
        study.check_input(data, "4A", 8.0, 25.0, stage, study.PRODUCTION)
        mc, ctaux, dca = data["Monte-Carlo-integration"], data["CT-AUX"], data["DCA"]
        assert (mc["measurements"], mc["warm-up-sweeps"]) == (100000, 20000)
        assert dca["self-energy-mixing-factor"] == 1.0
        assert data["domains"]["imaginary-frequency"]["sp-fermionic-frequencies"] == 1024
        assert data["domains"]["imaginary-time"]["sp-time-intervals"] == 1024
        assert dca["coarse-graining"]["k-mesh-recursion"] == 6
        if stage == "A":
            assert (dca["iterations"], dca["accuracy"], mc["error-computation-type"],
                    ctaux["additional-time-measurements"]) == (15, 0.005, "NONE", False)
        else:
            assert (dca["iterations"], dca["accuracy"], mc["error-computation-type"],
                    ctaux["additional-time-measurements"]) == (1, 0.0, "JACK_KNIFE", True)
    smoke = study.build_input("4A", 4.0, 25.0, "A", {**study.SMOKE, **study.SMOKE_SCENARIOS["cap"]}, 1, "/tmp/x", "zero")
    with pytest.raises(ValueError):
        study.check_input(smoke, "4A", 4.0, 25.0, "A", study.PRODUCTION)


def test_seeds_are_separated(study):
    used = {study.assign_seed("x", set())[0]}
    for key in range(50):
        seed, _ = study.assign_seed(f"key{key}", used)
        assert all(abs(seed - other) >= study.SEED_SEPARATION for other in used)
        assert 0 <= seed < 2**31 - 1
        used.add(seed)
    assert study.assign_seed("key3", set()) == study.assign_seed("key3", set())


def test_matrix_names_and_walls(study):
    matrix = study.sequence_matrix()
    assert len(matrix) == 14
    assert len({(s["cluster"], s["U"], s["beta"]) for s in matrix.values()}) == 7
    assert len({study.job_name(s) for s in matrix.values()}) == 14
    assert len({study.sequence_directory(s) for s in matrix.values()}) == 14
    assert matrix["4A-DOWN-05"]["U"] == 4 and matrix["4A-DOWN-05"]["parent"] == "4A-DOWN-04"
    assert matrix["4A-UP-01"]["parent"] is None and matrix["4A-DOWN-01"]["U"] == 8 and matrix["4A-DOWN-01"]["parent"] is None
    for spec in matrix.values():
        wall, _ = study.wall_request(spec["cluster"], spec["U"], spec["beta"], 15)
        assert "10:00:00" <= wall <= "24:00:00"


def test_child_requires_prepared_parent(study):
    with pytest.raises(ValueError, match="not been prepared"):
        study.prepare("4A-UP-02")


def test_slurm_script(study, tmp_path):
    script = study.slurm_script(tmp_path, "dca-4A-down-U8-b25", "10:00:00", 3800, 4)
    for line in ("#SBATCH --mail-user=user@example.org", "#SBATCH --mail-type=BEGIN,END,FAIL",
                 "#SBATCH --ntasks=4", "#SBATCH --job-name=dca-4A-down-U8-b25", "#SBATCH --qos=campus",
                 "#SBATCH --cpus-per-task=1", "#SBATCH --mem-per-cpu=3800M", "#SBATCH --time=10:00:00"):
        assert line in script
    assert script.index("gate-a") < script.index("additional/attempt_01/input.json") < script.index("verify-b")
    assert script.index("regular/attempt_01/input.json") < script.index("gate-a")


# ----------------------------------------------------------------------------- dependency chains
class FakeSlurm:
    """Stands in for sbatch/squeue/sacct: records submissions, keeps a fake queue."""

    def __init__(self):
        self.next_id, self.queue, self.calls, self.limits, self.states = 1000, {}, [], {}, {}

    def __call__(self, command, capture_output=True, text=True, check=False, **kwargs):
        import subprocess
        self.calls.append(command)
        out = ""
        if command[0] == "sbatch":
            self.next_id += 1
            self.queue[str(self.next_id)] = (command, Path(command[-1]).read_text().split("--job-name=")[1].split()[0])
            out = f"{self.next_id}\n"
        elif command[0] == "squeue" and "-j" in command:
            job = command[command.index("-j") + 1]
            if job in self.queue:
                out = self.limits.get(job, "10:00:00") if "%l" in command else self.states.get(job, "PENDING")
        elif command[0] == "scontrol":
            job = command[2].split("=")[1]
            self.limits[job] = command[3].split("=")[1]
        elif command[0] == "squeue":
            out = "\n".join(name for _, name in self.queue.values())
        elif command[0] in ("ldd", "git", "sacct"):
            return subprocess.CompletedProcess(command, 0, "", "")
        return subprocess.CompletedProcess(command, 0, out, "")


@pytest.fixture()
def slurm(study, monkeypatch):
    fake = FakeSlurm()
    monkeypatch.setattr(study.subprocess, "run", fake)
    return fake


def test_chain_submission_with_dependencies(study, slurm):
    assert study.prepare_chain("4A", "up") == [f"4A-UP-0{i}" for i in range(1, 8)]
    child = study.load_manifest(study.sequence_directory(study.sequence_matrix()["4A-UP-02"]))
    parent_dir = study.sequence_directory(study.sequence_matrix()["4A-UP-01"])
    assert child["stages"]["A"]["initial_self_energy"] == str(parent_dir / "additional/attempt_01/results/dca_sp.hdf5")
    rows = study.submit_chain("4A", "up")
    assert rows[0][2] is None and [r[2] for r in rows[1:]] == [r[1] for r in rows[:-1]]
    sbatch = [c for c in slurm.calls if c[0] == "sbatch"]
    assert "--kill-on-invalid-dep=yes" in sbatch[1] and f"--dependency=afterok:{rows[0][1]}" in sbatch[1]
    assert study.submit_chain("4A", "up") == []          # nothing submitted twice
    with pytest.raises(ValueError, match="not prepared"):
        study.submit(parent_dir)
    # the descending chain is independent: its endpoint has no dependency
    study.prepare_chain("4A", "down")
    down = study.submit_chain("4A", "down")
    assert down[0][2] is None and down[0][0] == "4A-DOWN-01"


def test_duplicate_queue_name_refused(study, slurm):
    study.prepare("4A-UP-01")
    directory = study.sequence_directory(study.sequence_matrix()["4A-UP-01"])
    slurm.queue["999"] = (["sbatch"], "dca-4A-up-U2-b25")
    with pytest.raises(ValueError, match="already in the queue"):
        study.submit(directory)


def _set(study, sequence_id, **changes):
    directory = study.sequence_directory(study.sequence_matrix()[sequence_id])
    manifest = study.load_manifest(directory)
    manifest.update(changes)
    study._write_manifest(study.manifest_path(directory), manifest)
    return directory


def test_resume_after_failure(study, slurm):
    study.prepare_chain("4A", "up")
    study.submit_chain("4A", "up")
    for sid in ("4A-UP-01", "4A-UP-02"):
        _set(study, sid, status="COMPLETED_PENDING_REVIEW")
    _set(study, "4A-UP-03", status="FAILED_B", runtime={"job_id": "x"})
    slurm.queue.clear()                                   # descendants were cancelled by the invalid dependency
    actions = dict(study.resume_chain("4A", "up"))
    assert actions["4A-UP-03"] == "new attempt 02" and "4A-UP-01" not in actions
    assert all(actions[f"4A-UP-0{i}"].startswith("reset") for i in range(4, 8))
    failed_dir = study.sequence_directory(study.sequence_matrix()["4A-UP-03"])
    third = study.load_manifest(failed_dir)
    assert third["attempt"] == 2 and third["previous_attempts"][0]["status"] == "FAILED_B"
    assert (failed_dir / "regular/attempt_01").is_dir() and (failed_dir / "regular/attempt_02/input.json").is_file()
    fourth = study.load_manifest(study.sequence_directory(study.sequence_matrix()["4A-UP-04"]))
    assert fourth["stages"]["A"]["initial_self_energy"] == str(failed_dir / "additional/attempt_02/results/dca_sp.hdf5")
    assert third["stages"]["A"]["seed"] not in [a["stages"]["A"]["seed"] for a in third["previous_attempts"]]
    rows = study.submit_chain("4A", "up")
    assert [r[0] for r in rows] == [f"4A-UP-0{i}" for i in range(3, 8)] and rows[0][2] is None
    assert "run_attempt_02.sbatch" in [c for c in slurm.calls if c[0] == "sbatch"][-5][-1]


def test_worker_start_parent_checks(study, slurm, monkeypatch):
    study.prepare_chain("4A", "up")
    parent = _set(study, "4A-UP-01", status="COMPLETED_PENDING_REVIEW")
    child = _set(study, "4A-UP-02", status="submitted")
    monkeypatch.setenv("SLURM_JOB_ID", "4242")
    assert study.worker_start(child) == 1
    assert any("parent checkpoint missing" in p for p in study.load_manifest(child)["runtime"]["fatal"])
    checkpoint = parent / "additional/attempt_01/results/dca_sp.hdf5"
    checkpoint.write_bytes(b"x")
    manifest = study.load_manifest(parent)
    manifest["stages"]["B"]["results_sha256"] = "0" * 64
    study._write_manifest(study.manifest_path(parent), manifest)
    _set(study, "4A-UP-02", status="submitted")
    assert study.worker_start(child) == 1
    assert any("differs from the file its verify-b checked" in p for p in study.load_manifest(child)["runtime"]["fatal"])


def test_memory_never_exceeds_max_mem_per_cpu(study, tmp_path):
    """--mem=16G for 4 tasks (4096 MB/CPU > MaxMemPerCPU 3800) doubled cpus-per-task and srun aborted (production)."""
    assert study.PRODUCTION["memory_per_cpu_mb"] <= study.MAX_MEM_PER_CPU_MB
    with pytest.raises(ValueError, match="MaxMemPerCPU"):
        study.slurm_script(tmp_path, "x", "10:00:00", 4096, 4)
    study.prepare("4A-UP-01")
    script = (study.sequence_directory(study.sequence_matrix()["4A-UP-01"]) / "run.sbatch").read_text()
    assert "#SBATCH --mem-per-cpu=3800M" in script and "--mem=" not in script


def test_worker_start_rejects_doubled_cpus(study, slurm, monkeypatch):
    study.prepare("4A-UP-01")
    directory = _set(study, "4A-UP-01", status="submitted")
    monkeypatch.setenv("SLURM_JOB_ID", "1")
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "2")
    assert study.worker_start(directory) == 1
    assert any("SLURM_CPUS_PER_TASK=2" in p for p in study.load_manifest(directory)["runtime"]["fatal"])


def test_resume_regenerates_scripts(study, slurm):
    study.prepare_chain("4A", "down")
    study.submit_chain("4A", "down")
    old = study.sequence_directory(study.sequence_matrix()["4A-DOWN-03"]) / "run.sbatch"
    old.write_text(old.read_text().replace("--mem-per-cpu=3800M", "--mem=16G"))  # stale script of a cancelled job
    slurm.queue.clear()
    study.resume_chain("4A", "down")
    assert "--mem-per-cpu=3800M" in old.read_text()
    assert study.submit_chain("4A", "down")[0][2] is None


def test_set_time_limit_only_reduces_pending(study, slurm):
    study.prepare_chain("4A", "up")
    rows = dict((r[0], r[1]) for r in study.submit_chain("4A", "up"))
    directory = study.sequence_directory(study.sequence_matrix()["4A-UP-04"])
    assert study.set_time_limit(directory, "03:30:00", "measured timings") == ("10:00:00", "03:30:00")
    manifest = study.load_manifest(directory)
    assert manifest["slurm"]["time_limit"] == "03:30:00" and manifest["slurm"]["job_id"] == rows["4A-UP-04"]
    assert manifest["slurm"]["time_limit_updates"][0]["from"] == "10:00:00"
    with pytest.raises(ValueError, match="would not reduce"):
        study.set_time_limit(directory, "04:00:00", "x")
    with pytest.raises(ValueError, match="at least 1 h"):
        study.set_time_limit(directory, "00:30:00", "x")
    slurm.states[rows["4A-UP-05"]] = "RUNNING"
    with pytest.raises(ValueError, match="only pending jobs"):
        study.set_time_limit(study.sequence_directory(study.sequence_matrix()["4A-UP-05"]), "02:00:00", "x")
    assert study.slurm_seconds("1-02:03:04") == 93784 and study.slurm_seconds("45:00") == 2700


# ----------------------------------------------------------------------------- reproduction of the published runs
def _published():
    import csv
    with (REPO / "calculations/calculation_summary.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def _point_dir(row):
    return REPO / "calculations" / {"ascending": "interaction_up", "descending": "interaction_down"}[row["sweep"]] / f"U{row['U_over_t']}"


def test_seed_rule_reproduces_published_seeds(study):
    """The production seed rule gives the recorded seeds. A nonzero salt means the salt-0 candidate was rejected
    because it lay within SEED_SEPARATION of a seed already in use; feeding the rejected candidates back as used
    seeds must reproduce the recorded salt and seed."""
    for row in _published():
        direction = {"ascending": "up", "descending": "down"}[row["sweep"]]
        base = f"production|4A|{direction}|U{row['U_over_t']}|b25|attempt{int(row['attempt']):02d}"
        for suffix, seed, salt, used in (("|A", row["regular_seed"], row["regular_seed_salt"], set()),
                                         ("|B", row["additional_seed"], row["additional_seed_salt"], {int(row["regular_seed"])})):
            used = set(used)
            for _ in range(int(salt)):
                used.add(study.assign_seed(base + suffix, used)[0])
            assert study.assign_seed(base + suffix, used) == (int(seed), int(salt)), (row["sequence"], suffix)


def test_generated_inputs_match_published_inputs(study):
    """build_input reproduces every published input exactly, apart from the output and checkpoint paths."""
    for row in _published():
        U = float(row["U_over_t"])
        for stage, name, seed in (("A", "regular_input.json", row["regular_seed"]), ("B", "additional_input.json", row["additional_seed"])):
            published = json.loads((_point_dir(row) / name).read_text())
            sigma = published["DCA"]["initial-self-energy"]
            data = study.build_input("4A", U, 25.0, stage, study.PRODUCTION, int(seed), "/out", sigma)
            for item in (data, published):
                item["output"].pop("directory")
            assert data == published, (row["sequence"], stage)


def test_production_seed_mode(study, monkeypatch):
    monkeypatch.setenv("DCA_SEEDS", "production")
    study.prepare_chain("4A", "down")
    recorded = {r["sequence"]: r for r in _published()}
    for sid in study.chain("4A", "down"):
        manifest = study.load_manifest(study.sequence_directory(study.sequence_matrix()[sid]))
        assert manifest["stages"]["A"]["seed"] == int(recorded[sid]["regular_seed"])
        assert manifest["stages"]["B"]["seed"] == int(recorded[sid]["additional_seed"])
        assert manifest["seed_mode"] == "production"


def test_initialization_chain(study):
    """First point of each sweep starts from zero; every later point from its parent's additional calculation."""
    for direction in ("up", "down"):
        study.prepare_chain("4A", direction)
        ids = study.chain("4A", direction)
        first = study.load_manifest(study.sequence_directory(study.sequence_matrix()[ids[0]]))
        assert first["stages"]["A"]["initial_self_energy"] == "zero"
        for parent_id, child_id in zip(ids, ids[1:]):
            parent = study.sequence_directory(study.sequence_matrix()[parent_id])
            child = study.load_manifest(study.sequence_directory(study.sequence_matrix()[child_id]))
            assert child["stages"]["A"]["initial_self_energy"] == str(parent / "additional/attempt_01/results/dca_sp.hdf5")
            regular = study.load_manifest(parent)["stages"]["A"]["directory"]
            assert study.load_manifest(parent)["stages"]["B"]["initial_self_energy"] == str(Path(regular) / "results/dca_sp.hdf5")
    order = [study.sequence_matrix()[i]["U"] for i in study.chain("4A", "up")]
    assert order == [2, 3, 4, 5, 6, 7, 8]
    assert [study.sequence_matrix()[i]["U"] for i in study.chain("4A", "down")] == [8, 7, 6, 5, 4, 3, 2]


def test_dry_run_submits_nothing(study, slurm):
    study.prepare_chain("4A", "up")
    rows = study.submit_chain("4A", "up", dry_run=True)
    assert rows == [("4A-UP-01", None, None)]
    assert not [c for c in slurm.calls if c[0] == "sbatch"]
    directory = study.sequence_directory(study.sequence_matrix()["4A-UP-01"])
    assert study.load_manifest(directory)["status"] == "prepared"


def test_index_lists_completed_points(study):
    study.prepare("4A-UP-01")
    directory = study.sequence_directory(study.sequence_matrix()["4A-UP-01"])
    manifest = study.load_manifest(directory)
    manifest["status"] = "COMPLETED_PENDING_REVIEW"
    manifest["stages"]["A"].update(m=2, stop_reason="EARLY_CONVERGED")
    study._write_manifest(study.manifest_path(directory), manifest)
    path, n = study.write_index()
    text = path.read_text().splitlines()
    assert n == 1 and text[0].split(",")[:4] == ["sequence", "U_over_t", "sweep", "iteration"]
    assert text[1].startswith("4A-UP-01,2,ascending,2,EARLY_CONVERGED,25,1.0,")

#!/usr/bin/env python3
"""Workflow B: extract the report datasets from DCA++ output files (dca_sp.hdf5).

Input: a CSV listing the calculations (one row each) with the columns
    sequence, U_over_t, sweep (ascending|descending), iteration, stop_reason, beta_t,
    expansion_parameter_K, hdf5
where `iteration` is the final regular DCA iteration m and `hdf5` the dca_sp.hdf5 of the regular calculation.
calculations/dca_sweep.py writes such a list (`results_index.csv`) for runs made with the public runner.

Output (default: data/): self_energy_matsubara.csv, greens_function_matsubara.csv, greens_function_tau.csv,
observables_vs_U.csv, cluster_geometry.csv, data_provenance.json, and validation/symmetry_checks.csv.

    python plotting/extract_observables.py --calculations results_index.csv [--out data] [--validation validation]
"""
import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import report_data as rd  # noqa: E402


def patch_fractions(K, n=600):
    """Fraction of the Brillouin zone assigned to each cluster momentum (nearest K modulo reciprocal vectors)."""
    k = (np.arange(n) + 0.5) / n * 2 * np.pi - np.pi
    KX, KY = np.meshgrid(k, k)
    d = [np.hypot(np.mod(KX - Kc[0] + np.pi, 2 * np.pi) - np.pi, np.mod(KY - Kc[1] + np.pi, 2 * np.pi) - np.pi) for Kc in K]
    lab = np.argmin(np.array(d), axis=0)
    return [float(np.mean(lab == i)) for i in range(len(K))]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calculations", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=rd.DATA)
    ap.add_argument("--validation", type=Path, default=rd.REPO / "validation")
    a = ap.parse_args()
    seqs = []
    for r in rd.read_csv(a.calculations):
        h5 = Path(r["hdf5"])
        if not h5.is_absolute():
            h5 = (a.calculations.parent / h5).resolve()
        s = {"id": r["sequence"], "U": float(r["U_over_t"]), "dir": rd.SWEEP_INV[r["sweep"]], "conv": r["stop_reason"],
             "m": int(r["iteration"]), "beta": float(r["beta_t"]), "Kexp": float(r["expansion_parameter_K"]), "h5": h5}
        rd.read_hdf5(s)
        rd.derive(s)
        s["sha"] = rd.sha256(h5)
        seqs.append(s)
    a.out.mkdir(parents=True, exist_ok=True)
    a.validation.mkdir(parents=True, exist_ok=True)

    se, gf, tau, obs, sym = [], [], [], [], []
    for s in seqs:
        base = {"sequence": s["id"], "U_over_t": s["U"], "sweep": rd.SWEEP[s["dir"]], "iteration": s["m"]}
        nw = len(s["w"])
        for k, lab in enumerate(rd.KORDER):
            for i, wn in enumerate(s["w_full"]):
                n = i - nw                                   # omega_n = (2n+1) pi / beta, n = -1024 ... 1023
                se.append({**base, "K": lab, "n": n, "omega_n": wn, "Re_Sigma": s["S_full"][i, k].real,
                           "Im_Sigma": s["S_full"][i, k].imag})
                gf.append({**base, "K": lab, "n": n, "omega_n": wn, "Re_G": s["G_full"][i, k].real,
                           "Im_G": s["G_full"][i, k].imag})
        for i, t in enumerate(s["tau"]):
            tau.append({**base, "tau_over_beta": t / s["beta"],
                        **{f"G_tau_{lab}": s["Gtau"][i, k] for k, lab in enumerate(rd.KORDER)}})
        r = {**base, "stop_reason": s["conv"], "beta_t": s["beta"], "omega_0": s["w"][0],
             "average_sign": s["loop"]["sign"], "density": s["loop"]["density"],
             "chemical_potential": s["loop"]["chemical-potential"], "L2_Sigma_difference": s["loop"]["L2_Sigma_difference"],
             "expansion_order": s["loop"]["expansion_order"], "expansion_parameter_K": s["Kexp"],
             "double_occupancy_D": s["D"], "local_moment_1_minus_2D": 1 - 2 * s["D"],
             "D_Sigma_iw0": s["Dsigma0"], "Z_X": s["Z_X"]}
        for k, lab in enumerate(rd.KORDER):
            r.update({f"W_{lab}": s["W"][k], f"n_{lab}": s["nK"][k], f"Re_Sigma_iw0_{lab}": s["S"][0, k].real,
                      f"Im_Sigma_iw0_{lab}": s["S"][0, k].imag, f"Im_Sigma_iw1_{lab}": s["S"][1, k].imag,
                      f"G_moment_c2_{lab}": s["moments"][k][0], f"G_moment_c3_{lab}": s["moments"][k][1]})
        r["source_hdf5_group"] = f"step_{s['m'] - 1}"
        r["source_hdf5_sha256"] = s["sha"]
        obs.append(r)
        sym.append(rd.symmetry_rows(s))

    rd.write_csv(a.out / "self_energy_matsubara.csv", se)
    rd.write_csv(a.out / "greens_function_matsubara.csv", gf)
    rd.write_csv(a.out / "greens_function_tau.csv", tau)
    rd.write_csv(a.out / "observables_vs_U.csv", obs)
    s0 = seqs[0]
    for s in seqs[1:]:
        assert np.allclose(s["K"], s0["K"]) and np.allclose(s["R"], s0["R"])
    frac = patch_fractions(s0["K"])
    rd.write_csv(a.out / "cluster_geometry.csv",
                 [{"kind": "K", "label": lab, "Kx_over_pi": Kc[0] / np.pi, "Ky_over_pi": Kc[1] / np.pi,
                   "patch_area_fraction": f, "x": "", "y": ""} for lab, Kc, f in zip(rd.KORDER, s0["K"], frac)] +
                 [{"kind": "R", "label": f"R{i}", "Kx_over_pi": "", "Ky_over_pi": "", "patch_area_fraction": "",
                   "x": r[0], "y": r[1]} for i, r in enumerate(s0["R"])])
    rd.write_csv(a.validation / "symmetry_checks.csv", sym, digits=6)
    prov = {"created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "extraction_script": "plotting/extract_observables.py", "definitions": "plotting/report_data.py",
            "scripts_sha256": {p: rd.sha256(rd.REPO / p) for p in ("plotting/extract_observables.py", "plotting/report_data.py")},
            "calculations": [{"sequence": s["id"], "U_over_t": s["U"], "sweep": rd.SWEEP[s["dir"]], "iteration": s["m"],
                              "stop_reason": s["conv"], "hdf5_group": f"step_{s['m'] - 1}", "hdf5_sha256": s["sha"]}
                             for s in seqs],
            "outputs_sha256": {p.name: rd.sha256(p) for p in sorted(a.out.glob("*.csv"))}}
    (a.out / "data_provenance.json").write_text(json.dumps(prov, indent=1) + "\n")
    print(f"{len(seqs)} calculations extracted to {a.out}")


if __name__ == "__main__":
    main()

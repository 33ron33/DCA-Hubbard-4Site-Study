#!/usr/bin/env python3
"""Recompute the convergence and consistency summaries quoted in the report from the compact tables in validation/.

    python validation/summarize_validation.py

Writes convergence_summary.csv and numerical_consistency_summary.csv and prints the headline numbers.
Iteration-to-iteration scatter and fit-window spreads are descriptive; they are not Monte Carlo error bars.
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

V = Path(__file__).resolve().parent
LATE = 5                                         # last five regular iterations (11-15 for the capped runs)
MAIN_FIT = ("64-1023", "c0 + c1/w^2")            # main high-frequency fit window (n) and form


def rows(name):
    with open(V / name, newline="") as f:
        return list(csv.DictReader(f))


def write(name, data):
    with open(V / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def main():
    it = defaultdict(list)
    for r in rows("iterations.csv"):
        if r["calculation"] == "regular":
            it[r["sequence"]].append(r)
    conv = []
    for seq, rs in it.items():
        rs.sort(key=lambda r: int(r["iteration"]))
        m = int(rs[0]["regular_iterations_m"])
        assert len(rs) == m and int(rs[-1]["iteration"]) == m
        last = rs[-1]
        row = {"sequence": seq, "U_over_t": last["U_over_t"], "sweep": last["sweep"], "iterations": m,
               "stop_reason": last["stop_reason"], "final_L2_native": float(last["L2_native"]),
               "final_delta_relative": float(last["delta_relative"])}
        if m >= LATE:
            late = rs[-LATE:]
            row["mean_delta_last5"] = float(np.mean([float(r["delta_relative"]) for r in late]))
            for q in ("Im_Sigma_X1_iw0", "n_Gamma", "D"):
                mean = float(np.mean([float(r[q]) for r in late]))
                row[f"{q}_final_minus_last5_mean_rel"] = (float(last[q]) - mean) / abs(mean)
        else:
            row["mean_delta_last5"] = ""
            for q in ("Im_Sigma_X1_iw0", "n_Gamma", "D"):
                row[f"{q}_final_minus_last5_mean_rel"] = ""
        conv.append(row)
    order = {"ascending": 0, "descending": 1}
    conv.sort(key=lambda r: (order[r["sweep"]], float(r["U_over_t"]) * (1 if r["sweep"] == "ascending" else -1)))
    write("convergence_summary.csv", conv)

    cons = defaultdict(dict)
    for r in rows("consistency_per_iteration.csv"):
        d = cons[r["sequence"]]
        for k, v in r.items():
            if k in ("sequence", "U_over_t", "sweep", "calculation", "iteration"):
                continue
            x = abs(float(v) - 1.0) if k.startswith("sign") else abs(float(v))
            key = k.replace("sign_hdf5", "sign_hdf5_minus_1").replace("sign_printed_full_accumulated", "sign_printed_minus_1")
            d[key] = max(d.get(key, 0.0), x)
        d["U_over_t"], d["sweep"] = r["U_over_t"], r["sweep"]
    fits = defaultdict(list)
    for r in rows("high_frequency_fits.csv"):
        if (r["fit_window_n"], r["terms"]) == MAIN_FIT:
            fits[r["sequence"]].append(float(r["c0_over_U2_4"]))
    allw = defaultdict(list)
    for r in rows("high_frequency_fits.csv"):
        allw[r["sequence"]].append(float(r["c0_over_U2_4"]))
    summ = []
    for seq, d in cons.items():
        summ.append({"sequence": seq, "U_over_t": d.pop("U_over_t"), "sweep": d.pop("sweep"),
                     **{f"max_{k}": f"{v:.3e}" for k, v in d.items()},
                     "hf_c0_over_U2_4_main_window_min": min(fits[seq]), "hf_c0_over_U2_4_main_window_max": max(fits[seq]),
                     "hf_c0_over_U2_4_all_windows_min": min(allw[seq]), "hf_c0_over_U2_4_all_windows_max": max(allw[seq])})
    summ.sort(key=lambda r: (order[r["sweep"]], float(r["U_over_t"]) * (1 if r["sweep"] == "ascending" else -1)))
    write("numerical_consistency_summary.csv", summ)

    strong = [r for r in conv if float(r["U_over_t"]) >= 5]
    print("Regular iterations:", sum(r["iterations"] for r in conv), "in", len(conv), "calculations")
    print("U/t >= 5: max |final - last-5 mean| / |mean|:",
          {q: f"{max(abs(r[f'{q}_final_minus_last5_mean_rel']) for r in strong):.2%}" for q in ("Im_Sigma_X1_iw0", "n_Gamma", "D")})
    print("U/t >= 5: mean relative change over the last five iterations:",
          ", ".join(f"{r['sweep'][:4]} U{float(r['U_over_t']):g}: {r['mean_delta_last5']:.1%}" for r in strong))
    weak = [r for r in conv if r["stop_reason"] == "EARLY_CONVERGED"]
    print("Early-converged runs, relative change at the last iteration:",
          ", ".join(f"{r['sweep'][:4]} U{float(r['U_over_t']):g}: {r['final_delta_relative']:.1%}" for r in weak))
    for lo, hi in ((2, 3), (4, 8)):
        sel = [r for r in summ if lo <= float(r["U_over_t"]) <= hi]
        print(f"High-frequency c0/(U^2/4), U/t = {lo}-{hi}, window n = {MAIN_FIT[0]}: "
              f"{min(r['hf_c0_over_U2_4_main_window_min'] for r in sel):.3f} - {max(r['hf_c0_over_U2_4_main_window_max'] for r in sel):.3f}"
              f"  (all fit windows: {min(r['hf_c0_over_U2_4_all_windows_min'] for r in sel):.3f} - "
              f"{max(r['hf_c0_over_U2_4_all_windows_max'] for r in sel):.3f})")
    keys = [k for k in summ[0] if k.startswith("max_")]
    print("Largest deviations over all 164 iterations:", {k[4:]: max(float(r[k]) for r in summ) for k in keys})


if __name__ == "__main__":
    main()

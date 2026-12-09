"""Shared definitions for the report observables (four-site DCA, half filling, beta t = 25).

Data source for every physical quantity: the final regular DCA iteration of each calculation (iteration m of the
regular calculation, HDF5 group step_{m-1} of its dca_sp.hdf5). Not used: the additional fixed-bath calculation,
averages over iterations, error bars, interpolation in U.

Two entry points:
  read_hdf5(...)   reads a DCA++ output file (used by extract_observables.py, workflow B);
  load_csv(...)    rebuilds the same arrays from the distributed CSV files in data/ (used by
                   make_report_figures.py, workflow A).
Both feed derive(), which computes every plotted quantity. The functions g_tau, w_alt, derive and
symmetry_rows are unchanged from the scripts that produced the report figures.
"""
import csv
import hashlib
import math
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data"
NC = 4
KORDER = ["Gamma", "X1", "X2", "M"]
KCOORD = {"Gamma": (0, 0), "X1": (0, 1), "X2": (1, 0), "M": (1, 1)}      # in units of pi
WMAX = 30.5                                                                  # |omega_n| <= ~30 t for Figures 6-7
SWEEP = {"up": "ascending", "down": "descending"}
SWEEP_INV = {v: k for k, v in SWEEP.items()}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def label_of(k):
    key = tuple(int(round(abs(c) / np.pi)) % 2 for c in k)
    return {v: n for n, v in KCOORD.items()}[key]


def g_tau(giw, w, tau, beta):
    """G(tau) from positive-frequency G(i w_n) (spin-diagonal, one K). Moment-corrected (validated)."""
    iw = 1j * w
    hi = w >= np.quantile(w, 0.75)
    r = giw[hi] - 1 / iw[hi]
    c2 = -np.sum(r.real * w[hi] ** -2) / np.sum(w[hi] ** -4)
    c3 = np.sum(r.imag * w[hi] ** -3) / np.sum(w[hi] ** -6)
    rem = giw - 1 / iw - c2 / iw ** 2 - c3 / iw ** 3
    phase = np.exp(-1j * np.outer(tau, w))
    g = 2 * np.real(phase @ rem) / beta - 0.5 + c2 * (2 * tau - beta) / 4 + c3 * tau * (beta - tau) / 4
    return g, c2, c3


def w_alt(img):
    """W = -beta G(beta/2) = -2 sum_n (-1)^n Im G(i w_n), last two partial sums averaged (validated)."""
    alt = (-1.0) ** np.arange(img.shape[0])
    p = np.cumsum(alt * img)
    return -2 * 0.5 * (p[-1] + p[-2])


# ------------------------------------------------------------------------------------------- workflow B: HDF5
def read_hdf5(s):
    """Fill s (keys: id, m, h5) with the final regular iteration of a DCA++ dca_sp.hdf5 file."""
    import h5py
    with h5py.File(s["h5"], "r") as f:
        steps = sorted(int(k[5:]) for k in f if k.startswith("step_"))
        assert len(steps) == s["m"] and steps[-1] == s["m"] - 1, (s["id"], steps, s["m"])
        g = f[f"step_{s['m'] - 1}"]
        K = np.vstack(g["domains/CLUSTER/MOMENTUM_SPACE/elements"][()])
        R = np.vstack(g["domains/CLUSTER/REAL_SPACE/elements"][()])
        labels = [label_of(k) for k in K]
        order = [labels.index(x) for x in KORDER]
        ph = np.exp(-1j * K @ R.T)
        fn = lambda n: np.asarray(g["functions/" + n][()])
        Sfull = fn("Self_Energy")
        S = Sfull[:, :, 0, 0, 0, 0][:, order]
        Sdn = Sfull[:, :, 1, 0, 1, 0][:, order]
        G = (fn("cluster_greens_function_G_r_w")[:, :, 0, 0, 0, 0] @ ph.T)[:, order]
        loop = {k: float(np.asarray(g["DCA-loop-functions/" + k][()], dtype=float)[s["m"] - 1]) for k in
                ("expansion_order", "sign", "density", "chemical-potential", "L2_Sigma_difference")}
        wfull = np.asarray(g["domains/frequency-domain/elements"][()])
    nw = len(wfull) // 2
    assert np.allclose(wfull[:nw], -wfull[nw:][::-1]) and np.all(wfull[nw:] > 0)
    s.update(w_full=wfull, S_full=S, G_full=G, Sdn_full=Sdn, w=wfull[nw:], S=S[nw:], G=G[nw:], loop=loop,
             K=K[order], R=R, labels_file=labels)


# ------------------------------------------------------------------------------------------- workflow A: CSV
def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def load_csv(data=DATA):
    """Rebuild the per-calculation arrays from data/*.csv (full float64 precision, exact round trip)."""
    meta = read_csv(data / "observables_vs_U.csv")
    geo = read_csv(data / "cluster_geometry.csv")
    K = np.array([[float(r["Kx_over_pi"]) * np.pi, float(r["Ky_over_pi"]) * np.pi] for r in geo if r["kind"] == "K"])
    assert [r["label"] for r in geo if r["kind"] == "K"] == KORDER
    R = np.array([[float(r["x"]), float(r["y"])] for r in geo if r["kind"] == "R"])
    funcs = {}
    for name, key in (("self_energy_matsubara.csv", "S"), ("greens_function_matsubara.csv", "G")):
        part = "Sigma" if key == "S" else "G"
        for r in read_csv(data / name):
            d = funcs.setdefault(r["sequence"], {}).setdefault(key, {})
            d.setdefault(r["K"], []).append((int(r["n"]), float(r["omega_n"]),
                                             complex(float(r[f"Re_{part}"]), float(r[f"Im_{part}"]))))
    seqs = []
    for r in meta:
        s = {"id": r["sequence"], "U": float(r["U_over_t"]), "dir": SWEEP_INV[r["sweep"]], "conv": r["stop_reason"],
             "m": int(r["iteration"]), "beta": float(r["beta_t"]), "Kexp": float(r["expansion_parameter_K"]),
             "loop": {"expansion_order": float(r["expansion_order"]), "sign": float(r["average_sign"]),
                      "density": float(r["density"])}, "K": K, "R": R, "stored": r}
        arrays = {}
        for key in ("S", "G"):
            cols, wref = [], None
            for lab in KORDER:
                rows = sorted(funcs[s["id"]][key][lab])
                w = np.array([x[1] for x in rows])
                assert wref is None or np.array_equal(w, wref)
                wref = w
                cols.append(np.array([x[2] for x in rows]))
            arrays[key] = np.column_stack(cols)
        nw = len(wref) // 2
        assert np.all(wref[nw:] > 0) and np.allclose(wref[:nw], -wref[nw:][::-1])
        s.update(w_full=wref, S_full=arrays["S"], G_full=arrays["G"], w=wref[nw:], S=arrays["S"][nw:],
                 G=arrays["G"][nw:])
        seqs.append(s)
    return seqs


def derive(s):
    beta, w = s["beta"], s["w"]
    tau = np.linspace(0, beta, 201)
    gt = np.zeros((len(tau), 4))
    mom = []
    for k in range(4):
        gt[:, k], c2, c3 = g_tau(s["G"][:, k], w, tau, beta)
        mom.append((c2, c3))
    s["tau"], s["Gtau"], s["moments"] = tau, gt, mom
    s["W"] = np.array([w_alt(s["G"][:, k].imag) for k in range(4)])
    s["W_from_tau"] = -beta * gt[100]
    s["nK"] = -2 * gt[-1]                                               # both spins
    S0 = s["S"][0]
    s["Dsigma0"] = math.sqrt(np.mean(np.abs(S0 - S0.mean()) ** 2))      # all four K, X1 and X2 included
    x = KORDER.index("X1")
    s["Z_X"] = 1 / (1 - s["S"][0, x].imag / w[0])
    s["X_fl_like"] = bool(abs(s["S"][0, x].imag) < abs(s["S"][1, x].imag) and s["W"][x] > 0.1)
    s["D"] = 0.5 - (s["loop"]["expansion_order"] - s["Kexp"]) / (beta * s["U"] * NC)


def symmetry_rows(s):
    nw = len(s["w"])
    S, G = s["S_full"], s["G_full"]
    neg = slice(nw - 1, None, -1)                       # -w_n in the same order as +w_n
    pos = slice(nw, None)
    iG, iX1, iX2, iM = range(4)
    n = s["nK"]
    return {"sequence": s["id"], "U": s["U"], "direction": s["dir"], "iteration": s["m"],
            "momenta_from_file": " ".join(f"{lab}=({k[0] / np.pi:+.0f},{k[1] / np.pi:+.0f})pi" for lab, k in zip(KORDER, s["K"])),
            "max_abs_Sigma_neg_minus_conj_pos": float(np.abs(S[neg] - np.conj(S[pos])).max()),
            "max_abs_G_neg_minus_conj_pos": float(np.abs(G[neg] - np.conj(G[pos])).max()),
            "max_abs_Sigma_Gamma_plus_conj_Sigma_M": float(np.abs(S[:, iG] + np.conj(S[:, iM])).max()),
            "max_abs_G_Gamma_plus_conj_G_M": float(np.abs(G[:, iG] + np.conj(G[:, iM])).max()),
            "max_abs_Sigma_X1_minus_X2": float(np.abs(S[:, iX1] - S[:, iX2]).max()),
            "max_abs_G_X1_minus_X2": float(np.abs(G[:, iX1] - G[:, iX2]).max()),
            "max_abs_Re_Sigma_X1": float(np.abs(S[:, iX1].real).max()),
            "max_abs_Re_G_X1": float(np.abs(G[:, iX1].real).max()),
            "max_abs_spin_up_minus_down_Sigma": float(np.abs(S - s["Sdn_full"]).max()),
            "n_Gamma_plus_n_M_minus_2": float(n[iG] + n[iM] - 2), "n_X1_minus_1": float(n[iX1] - 1),
            "n_X2_minus_1": float(n[iX2] - 1), "nK_average_minus_1": float((n[iG] + n[iX1] + n[iX2] + n[iM]) / 4 - 1),
            "density_hdf5_loop_minus_1": s["loop"]["density"] - 1,
            "W_alt_minus_W_tau_max_abs": float(np.abs(s["W"] - s["W_from_tau"]).max())}


def write_csv(path, rows, digits=17):
    """CSV writer; floats with `digits` significant digits (17 = exact float64 round trip)."""
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.{digits}g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})

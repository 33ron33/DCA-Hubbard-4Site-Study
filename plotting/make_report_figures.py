#!/usr/bin/env python3
"""Workflow A: regenerate the nine data-based figures from the CSV files in data/: report Figures 4 and 6-11 and
the supplementary Figures S1 and S2 (written to supplementary/ in the output directory).

No DCA++ build, QMC run or HDF5 file is needed. Every plotted quantity is recomputed from the full-precision
Matsubara data with the definitions in report_data.py and checked against data/observables_vs_U.csv.
Report Figures 1, 2, 3 and 5 are schematics and are supplied as files in figures/.

    python plotting/make_report_figures.py [--out plotting/output]

Requires a LaTeX installation for the Computer Modern text (matplotlib text.usetex); see plotting/README.md.
The output directory must not be figures/ (the distributed figures are never overwritten).
The plotting code and styling are those used for the report; only the data source (CSV instead of HDF5), the
output file names and the removal of figure variants not used in the report differ.
"""
import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import report_data as rd  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

plt.rcParams.update({
    "text.usetex": True, "font.family": "serif", "text.latex.preamble": r"\usepackage{amsmath}",
    "font.size": 15, "axes.labelsize": 15, "legend.fontsize": 13, "xtick.labelsize": 13.5,
    "ytick.labelsize": 13.5, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
    "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True, "axes.linewidth": 1.5,
    "lines.linewidth": 1.5, "lines.markersize": 5.5, "figure.facecolor": "white", "axes.facecolor": "white",
    "savefig.facecolor": "white", "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.fontset": "cm"})

OUT = rd.REPO / "plotting/output"
KTITLE = {"Gamma": r"$\Gamma=(0,0)$", "X1": r"$X_1=(0,\pi)$", "X2": r"$X_2=(\pi,0)$", "M": r"$M=(\pi,\pi)$"}
KCOORD_TEX = {"Gamma": r"$(0,0)$", "X1": r"$(0,\pi)$", "X2": r"$(\pi,0)$", "M": r"$(\pi,\pi)$"}
KSYM = {"Gamma": r"\Gamma", "X1": r"X_1", "X2": r"X_2", "M": "M"}
KCOL = {"Gamma": "#1f4e9c", "X1": "#c0392b", "X2": "#e67e22", "M": "#1e8449"}
# Sweep directions: both markers filled. Descending: larger red square drawn underneath; ascending: smaller blue
# circle on top, so coincident points show a red rim around the blue circle (values never shifted).
DIRS = {"up": dict(color="#1f4e9c", marker="o", ls="-", ms=6.5, lw=1.9, z=4, name="Up sweep"),
        "down": dict(color="#c0392b", marker="s", ls="--", ms=10.0, lw=1.9, z=3, name="Down sweep")}
# Fixed U/t -> (colour, marker) mapping.
U_STYLE = {2.0: ("#111111", "o"), 3.0: ("#E00000", "s"), 4.0: ("#009000", "D"), 5.0: ("#0045DE", "^"),
           6.0: ("#EF9300", "<"), 7.0: ("#00ACB5", "v"), 8.0: ("#8225A5", "h")}
INSET_U = (4.0, 5.0)                            # low-frequency insets (Figures 6, 7)
INSET_WMAX = 2.0                                # 0 < omega_n/t <= 2: n = 0..7 at beta t = 25
MARK_STEP = 24                                  # marker sampling in the full-frequency panels
TAU_U = (2.0, 4.0, 6.0)                         # U selection for Figure S1
INDEX = []

# Figure-specific typography (points on the Matplotlib canvas), chosen so that the effective size after scaling to
# the LaTeX width used in the report is ~11 pt (axis labels, panel titles) and ~10 pt (ticks, legends).
TYPOGRAPHY = {
    "geometry":  dict(label=24.0, tick=21.0, legend=21.0, title=24.0, site=20.0, kname=25.0, kcoord=21.0),
    "frequency": dict(label=19.5, tick=18.0, legend=18.0, title=19.5,
                      inset_label=16.0, inset_tick=15.0, inset_legend=15.0),
    "tau":       dict(label=20.0, tick=18.0, legend=18.0, title=20.0),
    "single":    dict(label=15.5, tick=14.0, legend=14.0, title=15.5, note=13.0),
    "nK":        dict(label=25.5, tick=23.0, legend=23.0, title=25.5),
    "double":    dict(label=23.5, tick=21.5, legend=21.5, title=23.5),
}


def rc_for(key):
    T = TYPOGRAPHY[key]
    return {"font.size": T["label"], "axes.labelsize": T["label"], "axes.titlesize": T["title"],
            "xtick.labelsize": T["tick"], "ytick.labelsize": T["tick"], "legend.fontsize": T["legend"]}


def ustyle(planned):
    missing = [U for U in planned if U not in U_STYLE]
    if missing:
        raise SystemExit(f"no fixed colour/marker defined for U/t = {missing}; extend U_STYLE")
    return {U: dict(color=U_STYLE[U][0], marker=U_STYLE[U][1]) for U in planned}


def branch_marks(n, offset, negative):
    """Marker indices for one frequency branch of n points (sorted by omega): the point closest to omega = 0 is always
    marked, then every MARK_STEP-th point with a U-dependent offset so markers of different U do not coincide."""
    idx = sorted({0} | set(range(offset, n, MARK_STEP)))
    return sorted(n - 1 - i for i in idx) if negative else idx


def save(fig, name, desc):
    path = OUT / name
    path.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(path.with_suffix("." + ext), dpi=300, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    INDEX.append((name, desc))


# ---------------------------------------------------------------------------------------------- Figure 4
def fig_geometry(seqs):
    s0 = seqs[0]
    R = s0["R"]                                          # real-space cluster sites
    K = s0["K"]                                          # Gamma, X1, X2, M
    T = TYPOGRAPHY["geometry"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 6.0))
    plt.subplots_adjust(left=0.08, right=0.99, top=0.97, bottom=0.12, wspace=0.20)
    # (a) real space
    rng = np.arange(-2, 4)
    for x in rng:
        ax1.plot([x, x], [rng[0] - 0.4, rng[-1] + 0.4], color="0.8", lw=0.8, zorder=0)
        ax1.plot([rng[0] - 0.4, rng[-1] + 0.4], [x, x], color="0.8", lw=0.8, zorder=0)
    X, Y = np.meshgrid(rng, rng)
    ax1.plot(X.ravel(), Y.ravel(), "o", color="0.55", ms=6, zorder=1)
    for ox in (-2, 0, 2):                                # periodic images of the cluster (superlattice (2,0),(0,2))
        for oy in (-2, 0, 2):
            if (ox, oy) != (0, 0):
                ax1.add_patch(Rectangle((ox - 0.3, oy - 0.3), 1.6, 1.6, fill=False, ls=":", lw=1.0, ec="0.55", zorder=1))
    ax1.add_patch(Rectangle((-0.3, -0.3), 1.6, 1.6, fill=True, fc="#1f4e9c", alpha=0.10, ec="#1f4e9c", lw=1.8, zorder=2))
    for (x, y) in R:
        ax1.plot([x], [y], "o", color="#1f4e9c", ms=12, zorder=3)
        ax1.text(x + 0.12, y + 0.14, rf"$({x:.0f},{y:.0f})$", fontsize=T["site"], zorder=4,
                 bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.85))
    ax1.set_xlim(-2.4, 3.4)
    ax1.set_ylim(-2.4, 3.4)
    ax1.set_aspect("equal")
    ax1.set_xlabel(r"$x/a$")
    ax1.set_ylabel(r"$y/a$")
    ax1.xaxis.set_major_locator(FixedLocator(list(rng)))
    ax1.yaxis.set_major_locator(FixedLocator(list(rng)))
    ax1.xaxis.set_minor_locator(NullLocator())
    ax1.yaxis.set_minor_locator(NullLocator())
    # (b) DCA patches: each k is assigned to the nearest cluster momentum modulo reciprocal lattice vectors
    # (Wigner-Seitz cells of the reciprocal superlattice), computed rather than drawn by hand.
    n = 600
    k = (np.arange(n) + 0.5) / n * 2 * np.pi - np.pi
    KX, KY = np.meshgrid(k, k)
    d = []
    for Kc in K:
        dx = np.mod(KX - Kc[0] + np.pi, 2 * np.pi) - np.pi
        dy = np.mod(KY - Kc[1] + np.pi, 2 * np.pi) - np.pi
        d.append(np.hypot(dx, dy))
    lab = np.argmin(np.array(d), axis=0)
    # Patches drawn as vector squares (side pi, centred on each K and its periodic images, clipped to the zone) in
    # opaque colours pre-blended with white; checked against the computed nearest-K assignment above.
    from matplotlib.colors import to_rgb
    zone = Rectangle((-np.pi, -np.pi), 2 * np.pi, 2 * np.pi, transform=ax2.transData)
    drawn = np.full(lab.shape, -1)
    for i, (lab_, Kc) in enumerate(zip(rd.KORDER, K)):
        fc = tuple(0.32 * c + 0.68 for c in to_rgb(KCOL[lab_]))
        for a in (-2 * np.pi, 0, 2 * np.pi):
            for b in (-2 * np.pi, 0, 2 * np.pi):
                x0, y0 = Kc[0] + a - np.pi / 2, Kc[1] + b - np.pi / 2
                sq = Rectangle((x0, y0), np.pi, np.pi, fc=fc, ec="none", zorder=0.5)
                ax2.add_patch(sq)
                sq.set_clip_path(zone)
                drawn[(KX >= x0) & (KX < x0 + np.pi) & (KY >= y0) & (KY < y0 + np.pi)] = i
    assert np.array_equal(drawn, lab), "drawn patches differ from the nearest-K assignment"
    for v in (-np.pi / 2, np.pi / 2):
        ax2.axvline(v, color="0.35", lw=1.0)
        ax2.axhline(v, color="0.35", lw=1.0)
    ax2.add_patch(Rectangle((-np.pi, -np.pi), 2 * np.pi, 2 * np.pi, fill=False, lw=1.8, ec="black"))
    names = {"Gamma": r"$\Gamma$", "X1": r"$X_1$", "X2": r"$X_2$", "M": r"$M$"}
    mk = {"Gamma": "o", "X1": "s", "X2": "D", "M": "^"}
    for lab_, Kc in zip(rd.KORDER, K):
        imgs = [(Kc[0] + a, Kc[1] + b) for a in (-2 * np.pi, 0, 2 * np.pi) for b in (-2 * np.pi, 0, 2 * np.pi)]
        imgs = [p for p in imgs if -np.pi - 1e-9 <= p[0] <= np.pi + 1e-9 and -np.pi - 1e-9 <= p[1] <= np.pi + 1e-9]
        for p in imgs:
            prim = np.allclose(p, Kc)
            ax2.plot(*p, marker=mk[lab_], color=KCOL[lab_], mfc=KCOL[lab_] if prim else "white", ms=11, mew=1.8,
                     zorder=5, clip_on=False)
        # sector name and its coordinates written inside the primary patch: name on top, coordinates below.
        cx, cy = {"Gamma": (0.0, 0.80), "X1": (0.0, 2.30), "X2": (2.30, 0.80), "M": (2.30, 2.30)}[lab_]
        ax2.text(cx, cy + 0.02, names[lab_], fontsize=T["kname"], ha="center", va="bottom", zorder=6)
        ax2.text(cx, cy - 0.02, KCOORD_TEX[lab_], fontsize=T["kcoord"], ha="center", va="top", zorder=6)
    ax2.set_xlim(-np.pi * 1.06, np.pi * 1.06)
    ax2.set_ylim(-np.pi * 1.06, np.pi * 1.06)
    ax2.set_aspect("equal")
    for axis in (ax2.xaxis, ax2.yaxis):
        axis.set_major_locator(FixedLocator([-np.pi, 0, np.pi]))
        axis.set_minor_locator(FixedLocator([-np.pi / 2, np.pi / 2]))
    ax2.set_xticklabels([r"$-\pi$", r"$0$", r"$\pi$"])
    ax2.set_yticklabels([r"$-\pi$", r"$0$", r"$\pi$"])
    ax2.set_xlabel(r"$k_x$")
    ax2.set_ylabel(r"$k_y$")
    save(fig, "Fig04_Cluster_Geometry", "4A real-space cluster and DCA momentum patches")
    return [float(np.mean(lab == i)) for i in range(4)]


# ---------------------------------------------------------------------------------------------- Figures 6, 7
def fig_frequency(seqs, us, quantity):
    ups = sorted((s for s in seqs if s["dir"] == "up"), key=lambda s: s["U"])
    key = "S_full" if quantity == "Sigma" else "G_full"
    sym = r"\Sigma" if quantity == "Sigma" else "G"
    cols = [("Gamma", 0), ("X1", 1)]
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.4), sharex=True)
    plt.subplots_adjust(left=0.115, right=0.985, top=0.95, bottom=0.09, hspace=0.24, wspace=0.34)
    for i, part in enumerate(("Im", "Re")):
        row_vals = []
        for j, (lab, k) in enumerate(cols):
            ax = axes[i, j]
            for s in ups:
                w = s["w_full"]
                v = getattr(s[key][:, k], "imag" if part == "Im" else "real")
                st = us[s["U"]]
                off = 6 + 3 * list(us).index(s["U"])
                for neg, branch in ((True, w < 0), (False, w > 0)):   # no line across omega = 0
                    m = branch & (np.abs(w) <= rd.WMAX)
                    ax.plot(w[m], v[m], color=st["color"], lw=1.6, marker=st["marker"], ms=6.5, mfc=st["color"],
                            mec=st["color"], markevery=branch_marks(int(m.sum()), off, neg),
                            label=None if neg else rf"$U/t={s['U']:g}$")
                row_vals.append(v[np.abs(w) <= rd.WMAX])
            ax.axhline(0, color="0.45", lw=0.8, ls=":", zorder=0)
            ax.set_title(KTITLE[lab])
            p = r"\mathcal{I}\mathrm{m}" if part == "Im" else r"\mathcal{R}\mathrm{e}"
            ax.set_ylabel(rf"${p}\,{sym}({KSYM[lab]},i\omega_n)$")
            if i == 1:
                ax.set_xlabel(r"$\omega_n$")
            ax.set_xlim(-31, 31)
        # y-limits: Im row per panel; Re row shared, so the symmetry-constrained Re at X1 sits at zero on the
        # same scale as Re at Gamma and its ~1e-8 residuals are not magnified.
        if part == "Re":
            v = np.concatenate(row_vals)
            for ax in axes[i]:
                lo, hi = v.min(), v.max()
                span = max(hi - lo, 1e-12)
                ax.set_ylim(lo - 0.08 * span, hi + 0.08 * span)
    low_frequency_inset(axes[0, 1], ups, us, key, sym, quantity)
    # U/t legend inside the Re X1 panel, which is identically zero by particle-hole symmetry.
    h, l = axes[0, 0].get_legend_handles_labels()
    axes[1, 1].legend(h, l, loc="lower right" if quantity == "Sigma" else "upper right", ncol=1, frameon=False,
                      handlelength=2.2, labelspacing=0.22, borderaxespad=0.3)
    if quantity == "Sigma":
        save(fig, "Fig06_Self_Energy", "Im/Re Sigma_c(K,iw_n), Gamma and X1, ascending sweep; inset U/t = 4, 5")
    else:
        save(fig, "Fig07_Greens_Function", "Im/Re G_c(K,iw_n), Gamma and X1, ascending sweep; inset U/t = 4, 5")


def low_frequency_inset(ax, ups, us, key, sym, quantity):
    """Inset in the Im X1 panel: Im of Sigma or G at every positive Matsubara frequency 0 < w_n <= 2, U/t = 4 and 5,
    linear axes, placed in the empty upper-right quadrant of the main panel."""
    k = rd.KORDER.index("X1")
    sel = [s for s in ups if s["U"] in INSET_U]
    if not sel:
        return
    ins = ax.inset_axes([0.665, 0.66, 0.29, 0.315])
    vals = []
    for s in sel:
        w = s["w_full"]
        m = (w > 0) & (w <= INSET_WMAX + 1e-9)
        v = s[key][m, k].imag
        st = us[s["U"]]
        ins.plot(w[m], v, color=st["color"], lw=1.6, marker=st["marker"], ms=7.5, mfc=st["color"], mec=st["color"],
                 label=rf"$U/t={s['U']:g}$")
        vals += list(v)
    ins.axhline(0, color="0.45", lw=0.8, ls=":", zorder=0)
    vals = np.array(vals)
    span = max(vals.max(), 0.0) - vals.min()
    ins.set_ylim(vals.min() - 1.3 * span, max(vals.max(), 0.0) + 0.08 * span)    # empty band at the bottom for the legend
    ins.set_xlim(0, INSET_WMAX + 0.08)
    ins.xaxis.set_major_locator(FixedLocator([0, 1.0, 2.0]))
    ins.xaxis.set_minor_locator(FixedLocator([0.5, 1.5]))
    T = TYPOGRAPHY["frequency"]
    ins.tick_params(labelsize=T["inset_tick"], length=3.5, width=1.0)
    ins.tick_params(which="minor", length=2)
    for sp in ins.spines.values():
        sp.set_linewidth(1.2)
    ins.set_xlabel(r"$\omega_n$", fontsize=T["inset_label"], labelpad=1)
    ins.set_ylabel(rf"$\mathcal{{I}}\mathrm{{m}}\,{sym}(X_1,i\omega_n)$", fontsize=T["inset_label"], labelpad=2)
    ins.yaxis.set_label_coords(-0.36 if quantity == "Sigma" else -0.25, 0.30)
    ins.legend(loc="lower right", ncol=1, frameon=False, fontsize=T["inset_legend"], handlelength=1.3, labelspacing=0.25, borderaxespad=0.2)
    ins.set_facecolor("white")


# ---------------------------------------------------------------------------------------------- Figure S1
def fig_tau(seqs, us):
    ups = {s["U"]: s for s in seqs if s["dir"] == "up"}
    sel = [ups[U] for U in TAU_U if U in ups]
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.6))
    plt.subplots_adjust(left=0.09, right=0.985, top=0.90, bottom=0.16, wspace=0.28)
    for ax, (lab, k) in zip(axes, [("Gamma", 0), ("X1", 1)]):
        for s in sel:
            st = us[s["U"]]
            t = s["tau"] / s["beta"]
            ax.plot(t, -s["Gtau"][:, k], color=st["color"], lw=1.9, marker=st["marker"], ms=7, mfc=st["color"],
                    mec=st["color"], markevery=slice(list(us).index(s["U"]) * 4 % 25, None, 25), label=rf"$U/t={s['U']:g}$")
        ax.set_xlim(-0.025, 1.025)
        ax.set_ylim(-0.06, 1.06)
        ax.xaxis.set_major_locator(FixedLocator([0, 0.2, 0.4, 0.6, 0.8, 1.0]))
        ax.set_xlabel(r"$\tau/\beta$")
        ax.set_ylabel(rf"$-G({KSYM[lab]},\tau)$")
        ax.set_title(KTITLE[lab])
    axes[0].legend(loc="upper left", ncol=1, frameon=False)
    save(fig, "supplementary/FigS1_Imaginary_Time_Greens_Function", "-G_c(K,tau), Gamma and X1, U/t = 2, 4, 6, ascending sweep")


# ---------------------------------------------------------------------------------------------- U-dependence helpers
def by_dir(seqs, direction):
    return sorted((s for s in seqs if s["dir"] == direction), key=lambda s: s["U"])


def dir_plot(ax, Us, y, direction):
    sty = DIRS[direction]
    ax.plot(np.asarray(Us, dtype=float), np.asarray(y, dtype=float), color=sty["color"], marker=sty["marker"],
            mfc=sty["color"], mec=sty["color"], ls=sty["ls"], ms=sty["ms"], lw=sty["lw"], label=sty["name"],
            zorder=sty["z"])


def u_axis(ax, planned):
    ax.set_xlim(min(planned) - 0.4, max(planned) + 0.4)
    ax.xaxis.set_major_locator(FixedLocator(planned))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r"$U/t$")


# ---------------------------------------------------------------------------------------------- Figure 8
def fig_W(seqs, planned):
    lab, k = "X1", 1
    fig, ax = plt.subplots(figsize=(8.6, 5.6))
    plt.subplots_adjust(left=0.13, right=0.97, top=0.95, bottom=0.15)
    for d in ("up", "down"):
        ss = by_dir(seqs, d)
        dir_plot(ax, [s["U"] for s in ss], [s["W"][k] for s in ss], d)
    u_axis(ax, planned)
    ax.set_ylabel(rf"$-\beta G({KSYM[lab]},\beta/2)$")
    vals = [s["W"][k] for s in seqs]
    top = max(vals)
    ax.set_ylim(-0.05 * top, 1.08 * top)
    ax.axhline(0, color="0.45", ls=":", lw=1.0, zorder=0)
    ax.legend(loc="upper right", ncol=1, frameon=False)
    save(fig, "Fig08_Low_Energy_Spectral_Weight_X1", "W_X1 = -beta G_c(X1,beta/2) vs U/t, both sweeps")


# ---------------------------------------------------------------------------------------------- Figures 9, 11, S2
def single_vs_U(seqs, planned, getter, ylabel, name, desc, legend_loc, zero_line=False):
    fig, ax = plt.subplots(figsize=(8.6, 5.6))
    plt.subplots_adjust(left=0.13, right=0.97, top=0.95, bottom=0.15)
    allv = []
    for d in ("up", "down"):
        ss = by_dir(seqs, d)
        y = [getter(s) for s in ss]
        allv += y
        dir_plot(ax, [s["U"] for s in ss], y, d)
    u_axis(ax, planned)
    top = max(allv)
    ax.set_ylim(-0.05 * top if zero_line else min(allv) - 0.08 * (top - min(allv)), top + 0.08 * (top - (0 if zero_line else min(allv))))
    ax.set_ylabel(ylabel)
    ax.legend(loc=legend_loc, frameon=False)
    save(fig, name, desc)


# ---------------------------------------------------------------------------------------------- Figure 10
def fig_nK(seqs, planned):
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.6))
    plt.subplots_adjust(left=0.06, right=0.99, top=0.90, bottom=0.17, wspace=0.42)
    for ax, (lab, k) in zip(axes, [("Gamma", 0), ("X1", 1), ("M", 3)]):
        v = []
        for d in ("up", "down"):
            ss = by_dir(seqs, d)
            y = [s["nK"][k] for s in ss]
            v += y
            dir_plot(ax, [s["U"] for s in ss], y, d)
        v = np.array(v)
        span = v.max() - v.min()
        if span < 1e-6 * max(1.0, np.abs(v).max()):                  # n_X = 1 by particle-hole symmetry
            c = 0.5 * (v.max() + v.min())
            ax.set_ylim(c - 0.05 * max(abs(c), 0.1), c + 0.05 * max(abs(c), 0.1))
        else:
            ax.set_ylim(v.min() - 0.08 * span, v.max() + 0.08 * span)
        ax.ticklabel_format(axis="y", useOffset=False)
        u_axis(ax, planned)
        ax.set_title(KTITLE[lab])
        ax.set_ylabel(rf"$n_{{{KSYM[lab]}}}=-2G({KSYM[lab]},\beta^-)$")
    axes[0].legend(loc="lower left", ncol=1, frameon=False)
    save(fig, "Fig10_Momentum_Occupation", "n_K = -2G_c(K,beta^-) vs U/t, Gamma, X1, M, both sweeps")


def check_against_stored(seqs):
    """Every recomputed observable must equal the value stored in data/observables_vs_U.csv."""
    worst = 0.0
    for s in seqs:
        r = s["stored"]
        pairs = [(s["Z_X"], "Z_X"), (s["Dsigma0"], "D_Sigma_iw0"), (s["D"], "double_occupancy_D")]
        pairs += [(s["W"][k], f"W_{lab}") for k, lab in enumerate(rd.KORDER)]
        pairs += [(s["nK"][k], f"n_{lab}") for k, lab in enumerate(rd.KORDER)]
        for v, col in pairs:
            ref = float(r[col])
            worst = max(worst, abs(v - ref) / max(abs(ref), 1e-12))
    # Verification only: the tolerance does not round or alter any data or plotted value. Small floating-point
    # differences occur between NumPy/BLAS versions (about 1e-12 between NumPy 1.24 and 1.26).
    if worst > 1e-9:
        raise SystemExit(f"recomputed observables differ from data/observables_vs_U.csv (max rel. diff {worst:.3e})")
    return worst


def main():
    global OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=OUT, help="output directory (default: plotting/output)")
    ap.add_argument("--data", type=Path, default=rd.DATA, help="data directory (default: data)")
    a = ap.parse_args()
    OUT = a.out.resolve()
    if OUT == (rd.REPO / "figures").resolve():
        raise SystemExit("refusing to write into figures/: choose another --out directory")
    seqs = rd.load_csv(a.data)
    for s in seqs:
        rd.derive(s)
    worst = check_against_stored(seqs)
    planned = sorted({s["U"] for s in seqs})
    us = ustyle(planned)
    with plt.rc_context(rc_for("geometry")):
        frac = fig_geometry(seqs)
    with plt.rc_context(rc_for("frequency")):
        fig_frequency(seqs, us, "Sigma")
        fig_frequency(seqs, us, "G")
    with plt.rc_context(rc_for("tau")):
        fig_tau(seqs, us)
    with plt.rc_context(rc_for("single")):
        fig_W(seqs, planned)
        single_vs_U(seqs, planned, lambda s: s["Z_X"], r"$Z_X$", "Fig09_Quasiparticle_Renormalization",
                    "Z_X from Im Sigma_c(X1,iw_0) vs U/t, both sweeps", "lower left", zero_line=True)
        single_vs_U(seqs, planned, lambda s: s["Dsigma0"], r"$D_\Sigma(i\omega_0)$", "supplementary/FigS2_Momentum_Differentiation",
                    "D_Sigma(iw_0) over all four K vs U/t, both sweeps", "upper left", zero_line=True)
    with plt.rc_context(rc_for("nK")):
        fig_nK(seqs, planned)
    with plt.rc_context(rc_for("double")):
        single_vs_U(seqs, planned, lambda s: s["D"], r"$D$", "Fig11_Double_Occupancy",
                    "D from the CT-AUX expansion order vs U/t, both sweeps", "upper right")
    rec = {"created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "data": str(a.data),
           "calculations": [s["id"] for s in seqs], "max_rel_diff_vs_stored_observables": worst,
           "patch_area_fractions": frac, "matplotlib": matplotlib.__version__, "numpy": np.__version__,
           "figures": {name: {"description": desc,
                              **{ext: hashlib.sha256((OUT / f"{name}.{ext}").read_bytes()).hexdigest()
                                 for ext in ("pdf", "png")}} for name, desc in INDEX}}
    (OUT / "run_record.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(f"{len(INDEX)} figures written to {OUT}")


if __name__ == "__main__":
    main()

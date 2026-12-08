"""SDP bounds vs noise strength (scan over p).

    .venv/bin/python scripts/plot_pscan.py [N] [TAG]       (default N = 6, TAG = pscan)

Reads results/{TAG}_N{N}_*.csv (scripts/compare_noise.jl, one file per noise
model and p) and writes two figures (PNG and PDF) to results/plots:

- {TAG}_N{N}_bands: level-2 bands vs time for a few p values, one row per
  noise model, exact density matrix as dashed line in the same colour.
- {TAG}_N{N}_widths: band width at fixed times vs p for every (level, range).
  Grey dotted: 2 λ_P, the width allowed by the noise factor alone right after a
  noise layer (|⟨P⟩| ≤ λ_P), i.e. what a trivial bound gives.
"""
import csv
import glob
import os
import re
import sys
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

N = int(sys.argv[1]) if len(sys.argv) > 1 else 6
TAG = sys.argv[2] if len(sys.argv) > 2 else "pscan"
RES, OUT = "results", os.path.join("results", "plots")
os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
RAMP = ["#a9cdf5", "#79b1ee", "#4994e6", "#257de0", "#1a5fb0", "#11427d", "#0a2a52"]
C_CFG = ["#f47230", "#257de0", "#00b894", "#9b59b6"]
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})

# data[noise][p][(level, range)][observable][layer] -> row
data = defaultdict(lambda: defaultdict(lambda: defaultdict(lambda: defaultdict(dict))))
for fn in sorted(glob.glob(os.path.join(RES, f"{TAG}_N{N}_*.csv"))):
    with open(fn) as f:
        for r in csv.DictReader(f):
            data[r["noise"]][float(r["p"])][(int(r["level"]), int(r["range"]))][r["observable"]][int(r["layer"])] = r
if not data:
    raise SystemExit("no data")
baseline = data.pop("none", {}).get(0.0)        # noiseless run, shown as p = 0
noises = [n for n in ("depolarizing", "dephasing") if n in data]
configs = sorted({cfg for nz in noises for p in data[nz] for cfg in data[nz][p]})
c = N // 2
OBS = [f"Z{c}", f"Z{c}Z{c+1}", f"X{c}X{c+1}"]
INIT = {OBS[0]: 1.0 if c % 2 == 1 else -1.0, OBS[1]: -1.0, OBS[2]: 0.0}
TEX = {OBS[0]: rf"$\langle Z_{c}\rangle$", OBS[1]: rf"$\langle Z_{c}Z_{c+1}\rangle$",
       OBS[2]: rf"$\langle X_{c}X_{c+1}\rangle$"}


def lam(noise, p, ob):
    """Pauli-transfer eigenvalue of one noise layer for a Pauli string like 'X3X4'."""
    letters = re.findall(r"[XYZ]", ob)
    if noise == "depolarizing":
        return (1 - 4 * p / 3) ** len(letters)
    return (1 - 2 * p) ** sum(l != "Z" for l in letters)      # dephasing


def series(rows, key, init):
    layers = sorted(rows)
    return [0.0] + [float(rows[l]["time"]) for l in layers], [init] + [float(rows[l][key]) for l in layers]


def width_at(rows, t):
    for r in rows.values():
        if abs(float(r["time"]) - t) < 1e-9:
            return float(r["upper"]) - float(r["lower"])
    return None


# ---- figure 1: bands vs time for a few p --------------------------------------------------
lvl2 = [cfg for cfg in configs if cfg[0] == 2]
bandcfg = lvl2[0] if lvl2 else configs[-1]
fig, axes = plt.subplots(len(noises), 3, figsize=(12.5, 2.9 * len(noises)), sharex=True, sharey=True,
                         constrained_layout=True, squeeze=False)
for i, nz in enumerate(noises):
    ps = sorted(data[nz])
    show = [p for p in ps if p in (0.02, 0.1, 0.2, 0.4, 0.6)] or ps
    if baseline is not None:
        show = [0.0] + show
    cols = {p: RAMP[round(k * (len(RAMP) - 1) / max(len(show) - 1, 1))] for k, p in enumerate(show)}
    for j, ob in enumerate(OBS):
        ax = axes[i, j]
        for p in show:
            src = baseline if p == 0.0 else data[nz][p]
            rows = src[bandcfg][ob]
            if not rows:
                continue
            t, lo = series(rows, "lower", INIT[ob])
            _, hi = series(rows, "upper", INIT[ob])
            _, de = series(rows, "density", INIT[ob])
            ax.fill_between(t, lo, hi, color=cols[p], alpha=0.35, lw=0)
            ax.plot(t, lo, color=cols[p], lw=1.0)
            ax.plot(t, hi, color=cols[p], lw=1.0)
            ax.plot(t, de, "--", color=cols[p], lw=1.2)
        ax.set_ylim(-1.05, 1.05)
        if i == 0:
            ax.set_title(TEX[ob], loc="left", fontsize=10.5, color=INK)
        if i == len(noises) - 1:
            ax.set_xlabel(r"time $t$ ($dt = 0.25$, noise after each Trotter step)")
    axes[i, 0].set_ylabel(f"{nz}\n\nexpectation value")
    axes[i, 2].legend(handles=[Line2D([], [], color=cols[p], lw=6, alpha=0.6, label=f"p = {p:g}") for p in show]
                      + [Line2D([], [], color=INK2, ls="--", label="exact density matrix")],
                      loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
fig.suptitle(f"SDP level {bandcfg[0]}, range {bandcfg[1]} bands for increasing noise strength, N = {N}, Néel state",
             color=INK, fontsize=11, x=0.01, ha="left")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"{TAG}_N{N}_bands.{ext}"), dpi=180)
print("wrote", os.path.join(OUT, f"{TAG}_N{N}_bands.png"))

# ---- figure 2: width vs p at fixed times ------------------------------------------------
TIMES = [1.0, 2.0]
fig, axes = plt.subplots(len(noises), 3, figsize=(12.5, 2.9 * len(noises)), sharey=True,
                         constrained_layout=True, squeeze=False)
for i, nz in enumerate(noises):
    ps = sorted(data[nz])
    for j, ob in enumerate(OBS):
        ax = axes[i, j]
        for k, cfg in enumerate(configs):
            for ls, t in zip(("-", ":"), TIMES):
                w = [width_at(data[nz][p][cfg][ob], t) for p in ps]
                ax.plot(ps, w, ls, marker="o", ms=3, color=C_CFG[k % len(C_CFG)], lw=1.3)
                if baseline is not None and baseline[cfg][ob]:
                    w0 = width_at(baseline[cfg][ob], t)
                    if w0 is not None:      # p = 0, drawn at the left edge
                        ax.plot([ps[0] / 2], [w0], marker="s", ms=4, color=C_CFG[k % len(C_CFG)],
                                mfc="none" if ls == ":" else C_CFG[k % len(C_CFG)])
        pp = [ps[0] * (ps[-1] / ps[0]) ** (x / 100) for x in range(101)]
        ax.plot(pp, [2 * lam(nz, p, ob) for p in pp], ":", color=INK2, lw=1.0)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(1e-6, 2.5)
        if i == 0:
            ax.set_title(TEX[ob], loc="left", fontsize=10.5, color=INK)
        if i == len(noises) - 1:
            ax.set_xlabel("p per site and step (square: p = 0)")
    axes[i, 0].set_ylabel(f"{nz}\n\nband width (upper − lower)")
handles = [Line2D([], [], color=C_CFG[k % len(C_CFG)], lw=1.3, label=f"level {cfg[0]}, range {cfg[1]}")
           for k, cfg in enumerate(configs)]
handles += [Line2D([], [], color=INK, ls=ls, lw=1.3, label=f"t = {t:g}") for ls, t in zip(("-", ":"), TIMES)]
handles += [Line2D([], [], color=INK2, ls=":", lw=1.0, label=r"$2\lambda_P$ (noise factor only)")]
axes[0, 2].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
fig.suptitle(f"SDP band width vs noise strength, N = {N}, Néel state (Mosek)",
             color=INK, fontsize=11, x=0.01, ha="left")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"{TAG}_N{N}_widths.{ext}"), dpi=180)
print("wrote", os.path.join(OUT, f"{TAG}_N{N}_widths.png"))

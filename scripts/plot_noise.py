"""SDP bounds for the noisy Trotter circuit vs density matrix and MPS trajectories.

    .venv/bin/python scripts/plot_noise.py [N] [TAG]   (default N = 4)

Reads results/noise_N{N}.csv (scripts/compare_noise.jl); writes
results/plots/noise_N{N}.{png,pdf}. With TAG, reads every
results/noise_N{N}_{TAG}*.csv and writes only results/plots/noise_N{N}_{TAG}.pdf. The first (level, range) setting in the
file is drawn as a filled band, a second one as a wide orange outline.
"""
import csv
import glob
import os
import sys
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

N = int(sys.argv[1]) if len(sys.argv) > 1 else 4
TAG = sys.argv[2] if len(sys.argv) > 2 else None
NAME = f"noise_N{N}" + (f"_{TAG}" if TAG else "")
RES, OUT = "results", os.path.join("results", "plots")
os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
C_BAND, C_L2, C_TRAJ = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})

# data[noise][(level, range)][observable] -> rows
data = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
pvals, configs = {}, []
files = sorted(glob.glob(os.path.join(RES, f"{NAME}*.csv"))) if TAG else [os.path.join(RES, f"{NAME}.csv")]
for fn in files:
    with open(fn) as f:
        for r in csv.DictReader(f):
            cfg = (int(r["level"]), int(r["range"]))
            data[r["noise"]][cfg][r["observable"]].append(r)
            pvals[r["noise"]] = float(r["p"])
            if cfg not in configs:
                configs.append(cfg)

c = N // 2
OBS = [f"Z{c}", f"Z{c}Z{c+1}", f"X{c}X{c+1}"]
INIT = {OBS[0]: 1.0 if c % 2 == 1 else -1.0, OBS[1]: -1.0, OBS[2]: 0.0}   # Néel state
TEX = {OBS[0]: rf"$\langle Z_{c}\rangle$", OBS[1]: rf"$\langle Z_{c}Z_{c+1}\rangle$",
       OBS[2]: rf"$\langle X_{c}X_{c+1}\rangle$"}
noises = [n for n in ("none", "depolarizing", "dephasing") if n in data]


def series(rows, key, init):
    rows = sorted(rows, key=lambda r: int(r["layer"]))
    return [0.0] + [float(r["time"]) for r in rows], [init] + [float(r[key]) for r in rows]


fig, axes = plt.subplots(len(noises), 3, figsize=(12.5, 2.8 * len(noises)), sharex=True, sharey=True,
                         constrained_layout=True, squeeze=False)
for i, nz in enumerate(noises):
    for j, ob in enumerate(OBS):
        ax = axes[i, j]
        for k, cfg in enumerate(configs):
            rows = data[nz][cfg][ob]
            if not rows:
                continue
            t, lo = series(rows, "lower", INIT[ob])
            _, hi = series(rows, "upper", INIT[ob])
            if k == 0:
                ax.fill_between(t, lo, hi, color=C_BAND, alpha=0.22, lw=0)
                ax.plot(t, lo, color=C_BAND, lw=1.2)
                ax.plot(t, hi, color=C_BAND, lw=1.2)
            else:   # narrow band: wide halo behind the reference
                ax.plot(t, lo, color=C_L2, lw=5, solid_capstyle="round")
                ax.plot(t, hi, color=C_L2, lw=5, solid_capstyle="round")
        rows = sorted(data[nz][configs[0]][ob], key=lambda r: int(r["layer"]))
        t, dens = series(rows, "density", INIT[ob])
        ax.plot(t, dens, "-", color=INK, lw=1.2, zorder=5)
        ax.errorbar(t[1:], [float(r["traj_mean"]) for r in rows], yerr=[float(r["traj_se"]) for r in rows],
                    fmt="o", color=C_TRAJ, ms=3, lw=1.0, capsize=0, zorder=6)
        ax.set_ylim(-1.05, 1.05)
        if i == 0:
            ax.set_title(TEX[ob], loc="left", fontsize=10.5, color=INK)
        if i == len(noises) - 1:
            ax.set_xlabel(r"time $t$ ($dt = 0.25$, noise after each Trotter step)")
    label = "no noise" if nz == "none" else f"{nz}\np = {pvals[nz]:g} per site and step"
    axes[i, 0].set_ylabel(f"{label}\n\nexpectation value")

handles = [Patch(facecolor=C_BAND, alpha=0.35, edgecolor=C_BAND,
                 label=f"SDP level {configs[0][0]}, range {configs[0][1]} (+ symmetries)")]
for cfg in configs[1:2]:
    handles.append(Line2D([], [], color=C_L2, lw=5, label=f"SDP level {cfg[0]}, range {cfg[1]} (+ symmetries)"))
handles += [Line2D([], [], color=INK, lw=1.2, label="exact density matrix"),
            Line2D([], [], color=C_TRAJ, marker="o", ms=3, ls="none", label="MPS trajectories (200), ± s.e.")]
axes[0, 2].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
fig.suptitle(f"SDP bounds for the noisy Trotter circuit, N = {N}, Néel initial state (Mosek)",
             color=INK, fontsize=11, x=0.01, ha="left")
for ext in (("pdf",) if TAG else ("png", "pdf")):
    fig.savefig(os.path.join(OUT, f"{NAME}.{ext}"), dpi=180)
print("wrote", os.path.join(OUT, f"{NAME}.pdf"))

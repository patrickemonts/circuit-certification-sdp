"""SDP bounds for the noisy Trotter circuit vs density matrix and MPS trajectories.

    .venv/bin/python scripts/plot_noise.py

Reads results/noise_N4.csv (scripts/compare_noise.jl); writes
results/plots/noise.{png,pdf}.
"""
import csv
import os
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

RES, OUT = "results", os.path.join("results", "plots")
os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
C_BAND, C_TRAJ = "#257de0", "#f47230"
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})

data = defaultdict(lambda: defaultdict(list))
meta = {}
with open(os.path.join(RES, "noise_N4.csv")) as f:
    for r in csv.DictReader(f):
        data[r["noise"]][r["observable"]].append(r)
        meta[r["noise"]] = (float(r["p"]), r["level"], r["range"])

INIT = {"Z2": -1.0, "Z2Z3": -1.0, "X2X3": 0.0}   # Néel state
TEX = {"Z2": r"$\langle Z_2\rangle$", "Z2Z3": r"$\langle Z_2Z_3\rangle$", "X2X3": r"$\langle X_2X_3\rangle$"}
noises = ["none", "depolarizing", "dephasing"]
fig, axes = plt.subplots(3, 3, figsize=(12.5, 8.4), sharex=True, sharey=True, constrained_layout=True)
for i, nz in enumerate(noises):
    p, lvl, rng = meta[nz]
    for j, ob in enumerate(["Z2", "Z2Z3", "X2X3"]):
        ax = axes[i, j]
        rs = sorted(data[nz][ob], key=lambda r: int(r["layer"]))
        t = [0.0] + [float(r["time"]) for r in rs]
        g = lambda k, init: [init] + [float(r[k]) for r in rs]
        lo, hi = g("lower", INIT[ob]), g("upper", INIT[ob])
        ax.fill_between(t, lo, hi, color=C_BAND, alpha=0.22, lw=0)
        ax.plot(t, lo, color=C_BAND, lw=1.2)
        ax.plot(t, hi, color=C_BAND, lw=1.2)
        ax.plot(t, g("density", INIT[ob]), "-", color=INK, lw=1.2, zorder=5)
        ax.errorbar(t[1:], [float(r["traj_mean"]) for r in rs], yerr=[float(r["traj_se"]) for r in rs],
                    fmt="o", color=C_TRAJ, ms=3, lw=1.0, capsize=0, zorder=6)
        ax.set_ylim(-1.05, 1.05)
        if i == 0:
            ax.set_title(TEX[ob], loc="left", fontsize=10.5, color=INK)
        if i == 2:
            ax.set_xlabel(r"time $t$ ($dt = 0.25$, noise after each Trotter step)")
    label = "no noise" if nz == "none" else f"{nz}\np = {p:g} per site and step"
    axes[i, 0].set_ylabel(f"{label}\n\nexpectation value")
handles = [Patch(facecolor=C_BAND, alpha=0.35, edgecolor=C_BAND, label=f"SDP level {lvl}, range {rng} (+ symmetries)"),
           Line2D([], [], color=INK, lw=1.2, label="exact density matrix"),
           Line2D([], [], color=C_TRAJ, marker="o", ms=3, ls="none", label="MPS trajectories (200), ± s.e.")]
axes[0, 2].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
fig.suptitle("SDP bounds for the noisy Trotter circuit, N = 4, Néel initial state (Mosek)",
             color=INK, fontsize=11, x=0.01, ha="left")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"noise.{ext}"), dpi=180)
print("wrote", OUT)

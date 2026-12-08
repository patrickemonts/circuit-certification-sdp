"""SDP bands for several (level, range) settings overlaid in one plot.

    .venv/bin/python scripts/plot_ranges.py CSV [CSV ...] [--level L] [--out NAME]

Reads CSVs written by scripts/compare_noise.jl (any number, e.g. one per range
or noise model) and draws one row per noise model, one column per observable.
Every (level, range) band is drawn in the same panel: wide bands behind, narrow
in front, coloured from light (small range) to dark (large range). The exact
density matrix and the trajectories are drawn on top. Writes
results/plots/NAME.{png,pdf} (default NAME: ranges_N{N}).
"""
import argparse
import csv
import os
import re
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ap = argparse.ArgumentParser()
ap.add_argument("csv", nargs="+")
ap.add_argument("--level", type=int, help="only this level (default: all)")
ap.add_argument("--out", help="output name in results/plots (no extension)")
args = ap.parse_args()

INK, INK2, GRID, C_TRAJ = "#191919", "#666666", "#e5e5e5", "#00b894"
# blue ramp, light -> dark
RAMP = ["#a9cdf5", "#79b1ee", "#4994e6", "#257de0", "#1a5fb0", "#11427d", "#0a2a52"]
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})

# data[noise][(level, range)][observable][layer] -> row (later files override)
data = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))
pvals = {}
for fn in args.csv:
    with open(fn) as f:
        for r in csv.DictReader(f):
            cfg = (int(r["level"]), int(r["range"]))
            if args.level is not None and cfg[0] != args.level:
                continue
            data[r["noise"]][cfg][r["observable"]][int(r["layer"])] = r
            pvals[r["noise"]] = float(r["p"])
if not data:
    raise SystemExit("no rows")

noises = [n for n in ("none", "depolarizing", "dephasing") if n in data]
configs = sorted({cfg for nz in noises for cfg in data[nz]})
obs_names = sorted({ob for nz in noises for cfg in data[nz] for ob in data[nz][cfg]})
c = int(re.search(r"\d+", obs_names[0]).group())   # central site, e.g. 3 from "Z3"
N = 2 * c
OBS = [f"Z{c}", f"Z{c}Z{c+1}", f"X{c}X{c+1}"]
INIT = {OBS[0]: 1.0 if c % 2 == 1 else -1.0, OBS[1]: -1.0, OBS[2]: 0.0}   # Néel state
TEX = {OBS[0]: rf"$\langle Z_{c}\rangle$", OBS[1]: rf"$\langle Z_{c}Z_{c+1}\rangle$",
       OBS[2]: rf"$\langle X_{c}X_{c+1}\rangle$"}
colors = {cfg: RAMP[round(k * (len(RAMP) - 1) / max(len(configs) - 1, 1))] for k, cfg in enumerate(configs)}


def series(rows, key, init):
    layers = sorted(rows)
    return [0.0] + [float(rows[l]["time"]) for l in layers], [init] + [float(rows[l][key]) for l in layers]


def mean_width(rows):
    return sum(float(r["upper"]) - float(r["lower"]) for r in rows.values()) / max(len(rows), 1)


fig, axes = plt.subplots(len(noises), 3, figsize=(12.5, 2.8 * len(noises)), sharex=True, sharey=True,
                         constrained_layout=True, squeeze=False)
for i, nz in enumerate(noises):
    for j, ob in enumerate(OBS):
        ax = axes[i, j]
        present = [cfg for cfg in configs if data[nz][cfg][ob]]
        # widest band first so narrower ones stay visible on top
        for z, cfg in enumerate(sorted(present, key=lambda cf: -mean_width(data[nz][cf][ob]))):
            rows = data[nz][cfg][ob]
            t, lo = series(rows, "lower", INIT[ob])
            _, hi = series(rows, "upper", INIT[ob])
            ax.fill_between(t, lo, hi, color=colors[cfg], alpha=0.55, lw=0, zorder=1 + z)
            ax.plot(t, lo, color=colors[cfg], lw=1.0, zorder=1 + z)
            ax.plot(t, hi, color=colors[cfg], lw=1.0, zorder=1 + z)
        # reference from the setting with the most layers
        ref = max((data[nz][cfg][ob] for cfg in present), key=len, default={})
        if ref:
            t, dens = series(ref, "density", INIT[ob])
            ax.plot(t, dens, "-", color=INK, lw=1.2, zorder=50)
            layers = sorted(ref)
            ax.errorbar(t[1:], [float(ref[l]["traj_mean"]) for l in layers],
                        yerr=[float(ref[l]["traj_se"]) for l in layers],
                        fmt="o", color=C_TRAJ, ms=2.5, lw=1.0, capsize=0, zorder=51)
        ax.set_ylim(-1.05, 1.05)
        if i == 0:
            ax.set_title(TEX[ob], loc="left", fontsize=10.5, color=INK)
        if i == len(noises) - 1:
            ax.set_xlabel(r"time $t$")
    label = "no noise" if nz == "none" else f"{nz}\np = {pvals[nz]:g} per site and step"
    axes[i, 0].set_ylabel(f"{label}\n\nexpectation value")

handles = [Patch(facecolor=colors[cfg], alpha=0.7, edgecolor=colors[cfg],
                 label=f"SDP level {cfg[0]}, range {cfg[1]}") for cfg in configs]
handles += [Line2D([], [], color=INK, lw=1.2, label="exact density matrix"),
            Line2D([], [], color=C_TRAJ, marker="o", ms=3, ls="none", label="MPS trajectories, ± s.e.")]
axes[0, 2].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
fig.suptitle(f"SDP bounds for different operator ranges, N = {N}, Néel initial state (Mosek)",
             color=INK, fontsize=11, x=0.01, ha="left")
OUT = os.path.join("results", "plots")
os.makedirs(OUT, exist_ok=True)
name = args.out or f"ranges_N{N}"
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=180)
print("wrote", os.path.join(OUT, f"{name}.png"))

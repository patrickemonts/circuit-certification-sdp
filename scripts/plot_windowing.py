"""Full program vs time cut vs light-cone windows: band widths and cost.

    .venv/bin/python scripts/plot_windowing.py [N [DIR]]    (default N = 6, DIR = results)

Reads DIR/windowing_N{N}.csv and the extra runs DIR/windowing_N{N}_*.csv
except *_nosym* (scripts/windowing.jl; duplicate rows are taken from the first
file); writes
DIR/plots/windowing_N{N}_widths.{png,pdf} and
DIR/plots/windowing_N{N}_cost.{png,pdf}.
"""
import csv
import glob
import os
import sys
from collections import defaultdict

import matplotlib.pyplot as plt

N = int(sys.argv[1]) if len(sys.argv) > 1 else 6
RES = sys.argv[2] if len(sys.argv) > 2 else "results"
OUT = os.path.join(RES, "plots")
os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
MODE_STYLE = {"full": ("#257de0", "-", "o", "full program"),
              "cut": ("#f47230", "--", "s", "cut at t (layers 1..t)"),
              "lc0": ("#00b894", ":", "^", "cut at t + light cone (margin 0)"),
              "lc1": ("#f2a600", "-.", "v", "cut at t + light cone (margin 1)"),
              "lc2": ("#ee7fac", (0, (1, 1)), "D", "cut at t + light cone (margin 2)")}
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})

# data[(noise, level, range)][mode][observable] -> rows sorted by layer
data = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
files = [f for f in [os.path.join(RES, f"windowing_N{N}.csv")] if os.path.exists(f)] + sorted(
    f for f in glob.glob(os.path.join(RES, f"windowing_N{N}_*.csv")) if "nosym" not in f)
seen = set()
for path in files:
    with open(path) as f:
        for r in csv.DictReader(f):
            key = (r["noise"], r["level"], r["range"], r["mode"], r["layer"], r["observable"])
            if key in seen:
                continue
            seen.add(key)
            data[(r["noise"], int(r["level"]), int(r["range"]))][r["mode"]][r["observable"]].append(r)
for cfg in data.values():
    for m in cfg.values():
        for rows in m.values():
            rows.sort(key=lambda r: int(r["layer"]))

keys = sorted(data, key=lambda k: (k[1], k[0] != "none", k[0]))
obsnames = list(next(iter(data[keys[0]].values())).keys())
modes = [m for m in MODE_STYLE if any(m in data[k] for k in keys)]
FLOOR = 1e-6


def label(k):
    noise, lvl, rng = k
    p = float(next(iter(next(iter(data[k].values())).values()))[0]["p"])
    nz = "no noise" if noise == "none" else f"{noise} p = {p:g}"
    return f"level {lvl}, range {rng}\n{nz}"


# ---------------------------------------------------------------- widths
fig, axes = plt.subplots(len(keys), len(obsnames), figsize=(12.5, 2.6 * len(keys)),
                         sharex=True, constrained_layout=True, squeeze=False)
for i, k in enumerate(keys):
    for j, ob in enumerate(obsnames):
        ax = axes[i, j]
        for m in modes:
            rows = data[k][m].get(ob, [])
            if not rows:
                continue
            color, ls, mk, _ = MODE_STYLE[m]
            t = [float(r["time"]) for r in rows]
            w = [max(float(r["upper"]) - float(r["lower"]), FLOOR) for r in rows]
            ax.plot(t, w, ls=ls, marker=mk, color=color, ms=3.5, lw=1.4)
        ax.set_yscale("log")
        ax.set_ylim(FLOOR / 2, 4)
        ax.axhline(2.0, color=INK2, lw=0.8, ls=":")
        if i == 0:
            ax.set_title(f"⟨{ob}⟩ band width", loc="left", fontsize=10, color=INK)
        if i == len(keys) - 1:
            ax.set_xlabel("time $t$ ($dt = 0.25$)")
    axes[i, 0].set_ylabel(label(k))
handles = [plt.Line2D([], [], color=MODE_STYLE[m][0], ls=MODE_STYLE[m][1], marker=MODE_STYLE[m][2],
                      ms=3.5, label=MODE_STYLE[m][3]) for m in modes]
axes[0, -1].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
fig.suptitle(f"Band width: full program vs cheaper programs, N = {N} (widths below 1e-6 shown at 1e-6)",
             color=INK, fontsize=11, x=0.01, ha="left")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"windowing_N{N}_widths.{ext}"), dpi=180)

# ---------------------------------------------------------------- cost
fig, axes = plt.subplots(2, len(keys), figsize=(3.2 * len(keys) + 2.5, 5.6), sharex=True,
                         constrained_layout=True, squeeze=False)
for j, k in enumerate(keys):
    for m in modes:
        color, ls, mk, _ = MODE_STYLE[m]
        per_layer = defaultdict(float)
        size = defaultdict(list)
        for ob, rows in data[k][m].items():
            for r in rows:
                L = int(r["layer"])
                per_layer[L] += float(r["build_s"]) + float(r["solve_s"])
                size[L].append(int(r["moments"]))
        layers = sorted(per_layer)
        tt = [float(data[k][m][obsnames[0]][L - 1]["time"]) for L in layers]
        cum, acc = [], 0.0
        for L in layers:
            acc += per_layer[L]
            cum.append(acc)
        axes[0, j].plot(tt, cum, ls=ls, marker=mk, color=color, ms=3.5, lw=1.4)
        axes[1, j].plot(tt, [sum(size[L]) / len(size[L]) for L in layers], ls=ls, marker=mk,
                        color=color, ms=3.5, lw=1.4)
    axes[0, j].set_title(label(k), loc="left", fontsize=9, color=INK)
    axes[1, j].set_xlabel("bounded time $t$")
axes[0, 0].set_ylabel("cumulative seconds\n(build + solve, 3 observables)")
axes[1, 0].set_ylabel("moments in the program\n(summed over layers)")
axes[0, -1].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
fig.suptitle(f"Cost of bounding every layer, N = {N} (Mosek, after a warm-up solve; the full program's one-time build sits in its first point)",
             color=INK, fontsize=10.5, x=0.01, ha="left")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"windowing_N{N}_cost.{ext}"), dpi=180)
print("wrote", os.path.join(OUT, f"windowing_N{N}_widths.png"), "and", os.path.join(OUT, f"windowing_N{N}_cost.png"))

"""Plot SDP bounds against exact diagonalisation (ED) and MPS simulation.

    .venv/bin/python scripts/plot_comparison.py

Reads results/*.csv written by compare_exact.jl and compare_itensor.jl and
writes results/plots/bounds.{png,pdf} and results/plots/widths.{png,pdf}.
"""
import csv
import os
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

RES = "results"
OUT = os.path.join(RES, "plots")
os.makedirs(OUT, exist_ok=True)

# categorical slots 1-3 of the reference palette (fixed order)
C_L1, C_L2, C_GATE = "#257de0", "#f47230", "#00b894"
C_CONT = "#6a4ce2"   # violet: continuous-time evolution
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False,
})


def load(path):
    """config (level, range) -> observable -> sorted list of row dicts"""
    data = defaultdict(lambda: defaultdict(list))
    with open(path) as f:
        for r in csv.DictReader(f):
            data[(int(r["level"]), int(r["range"]))][r["observable"]].append(r)
    for cfg in data.values():
        for rows in cfg.values():
            rows.sort(key=lambda r: int(r["layer"]))
    return data


def col(rows, key):
    return [float(r[key]) for r in rows]


def with_t0(rows, key, t0_value):
    return [0.0] + col(rows, "time"), [t0_value] + col(rows, key)


n4 = load(os.path.join(RES, "exact_N4_brick_mosek.csv"))
n4g = load(os.path.join(RES, "exact_N4_gate_mosek.csv"))
n6 = load(os.path.join(RES, "itensor_N6_full_mosek.csv"))

def load_continuous(N):
    with open(os.path.join(RES, f"continuous_N{N}.csv")) as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


cont = {N: load_continuous(N) for N in (4, 6)}

OBS = {4: ["Z2", "Z2Z3", "X2X3"], 6: ["Z3", "Z3Z4", "X3X4"]}
TEX = {"Z2": r"$\langle Z_2\rangle$", "Z2Z3": r"$\langle Z_2Z_3\rangle$", "X2X3": r"$\langle X_2X_3\rangle$",
       "Z3": r"$\langle Z_3\rangle$", "Z3Z4": r"$\langle Z_3Z_4\rangle$", "X3X4": r"$\langle X_3X_4\rangle$"}

def neel_value(name):
    """t = 0 value in the Néel state |0101…⟩ (Z_j = +1 on odd j, −1 on even j)."""
    if name[0] == "X":
        return 0.0
    if len(name) > 2:          # Z_c Z_{c+1}
        return -1.0
    return 1.0 if int(name[1:]) % 2 == 1 else -1.0


# ---------------------------------------------------------------- bounds figure
fig, axes = plt.subplots(2, 3, figsize=(12.5, 6), sharex="row", constrained_layout=True)

def band(ax, rows, color, t0, alpha=0.22, edge="-", lw=1.2):
    t, lo = with_t0(rows, "lower", t0)
    _, hi = with_t0(rows, "upper", t0)
    if alpha > 0:
        ax.fill_between(t, lo, hi, color=color, alpha=alpha, lw=0)
    ax.plot(t, lo, edge, color=color, lw=lw, solid_capstyle="round")
    ax.plot(t, hi, edge, color=color, lw=lw, solid_capstyle="round")

for row, (N, data, refkey, reflabel) in enumerate([(4, n4, "exact", "ED"), (6, n6, "mps", "MPS")]):
    cfgs = sorted(data)
    for j, name in enumerate(OBS[N]):
        ax = axes[row, j]
        ref_rows = data[cfgs[0]][name]
        t0 = neel_value(name)
        band(ax, data[cfgs[0]][name], C_L1, t0)
        if N == 4:
            band(ax, n4g[(1, 3)][name], C_GATE, t0, alpha=0.0, edge="--")
        # level-2 bands are narrower than a line: draw them as a wide halo
        band(ax, data[cfgs[1]][name], C_L2, t0, alpha=0.0, lw=5.0)
        t, ref = with_t0(ref_rows, refkey, t0)
        ax.plot(t, ref, "o-", color=INK, ms=3.2, lw=1.0, zorder=5)
        if N == 6:
            t, ed = with_t0(ref_rows, "exact", t0)
            ax.plot(t, ed, "x", color="#ffffff", ms=3.5, mew=1.0, zorder=6)
        ax.plot(cont[N]["time"], cont[N][name], color=C_CONT, lw=1.6, zorder=7)
        ax.set_ylim(-1.05, 1.05)
        ax.set_title(f"N = {N}:  {TEX[name]}", color=INK, fontsize=10, loc="left")
        if j == 0:
            ax.set_ylabel("expectation value")
        if row == 1:
            ax.set_xlabel(r"time $t$ ($J=1$, $dt=0.25$)")
    l1, l2 = cfgs
    handles = [Patch(facecolor=C_L1, alpha=0.35, edgecolor=C_L1, label=f"SDP level {l1[0]}, range {l1[1]}")]
    if N == 4:
        handles.append(Line2D([], [], color=C_GATE, ls="--", label="SDP level 1, one gate per layer"))
    handles.append(Line2D([], [], color=C_L2, lw=5, label=f"SDP level {l2[0]}, range {l2[1]} (band ≲ line width)"))
    if N == 4:
        handles.append(Line2D([], [], color=INK, marker="o", ms=3.2, label="ED, Trotter circuit"))
    else:
        handles.append(Line2D([], [], color=INK, marker="o", ms=3.2, label="MPS (ITensor)"))
        handles.append(Line2D([], [], color=INK, marker="x", mfc="none", ls="none", ms=5, label="ED, Trotter circuit (white ×)"))
    handles.append(Line2D([], [], color=C_CONT, lw=1.6, label="ED, continuous time (no Trotter error)"))
    axes[row, 2].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)

fig.suptitle("SDP bounds on the Trotter circuit (dt = 0.25) of the Heisenberg chain from a Néel state (Mosek)",
             color=INK, fontsize=11, x=0.01, ha="left")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"bounds.{ext}"), dpi=180)

# ---------------------------------------------------------------- widths figure
fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.4), sharey=True, constrained_layout=True)
FLOOR = 1e-6   # widths below solver precision are shown at the floor
styles = {(4, (1, 3)): (C_L1, "o-"), (4, (2, 1)): (C_L2, "o-"),
          (6, (1, 5)): (C_L1, "s--"), (6, (2, 1)): (C_L2, "s--")}
for j in range(3):
    ax = axes[j]
    for N, data in ((4, n4), (6, n6)):
        name = OBS[N][j]
        for cfg, rows in sorted(data.items()):
            r = rows[name]
            w = [max(h - l, FLOOR) for l, h in zip(col(r, "lower"), col(r, "upper"))]
            color, st = styles[(N, cfg)]
            ax.plot(col(r, "time"), w, st, color=color, ms=3, lw=1.1,
                    label=f"N = {N}, level {cfg[0]}, range {cfg[1]}")
    ax.set_yscale("log")
    ax.axhline(2.0, color=INK2, lw=0.8, ls=":")
    ax.set_ylim(FLOOR / 2, 4)
    ax.set_title(f"{TEX[OBS[4][j]]} (N=4),  {TEX[OBS[6][j]]} (N=6)", fontsize=9, loc="left", color=INK)
    ax.set_xlabel(r"time $t$")
axes[0].set_ylabel("band width (upper − lower)\n2 = trivial (dotted)")
fig.suptitle("Width of the SDP band", color=INK, fontsize=11, x=0.01, ha="left")
axes[2].legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.02, 1.0))
axes[0].text(0.02, 1.6 * FLOOR, "≤ 1e-6: exact to solver precision", fontsize=7.5, color=INK2,
             transform=axes[0].get_yaxis_transform())
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"widths.{ext}"), dpi=180)
print("wrote", OUT)

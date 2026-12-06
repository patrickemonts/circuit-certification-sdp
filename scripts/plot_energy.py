"""Energy drift along the Trotter circuit and the effect of conservation constraints.

    .venv/bin/python scripts/plot_energy.py

Reads results/energy_N4.csv (scripts/energy.jl) and results/conservation_N4.csv
(scripts/conservation.jl); writes results/plots/energy.{png,pdf} and
results/plots/conservation.{png,pdf}.
"""
import csv
import os
from collections import defaultdict

import matplotlib.pyplot as plt

RES, OUT = "results", os.path.join("results", "plots")
os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})

# ------------------------------------------------------------------ energy drift
E0 = -0.75  # Néel state, N = 4, J = 1
data = defaultdict(list)
with open(os.path.join(RES, "energy_N4.csv")) as f:
    for r in csv.DictReader(f):
        data[float(r["dt"])].append((float(r["time"]), float(r["energy"]), float(r["S2"])))

fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.4), constrained_layout=True)
for color, dt in zip(SERIES, sorted(data, reverse=True)):
    t, E, _ = zip(*data[dt])
    a1.plot(t, [e - E0 for e in E], color=color, lw=1.4, label=f"dt = {dt:g}")
    a2.plot(dt, max(abs(e - E0) for e in E), "o", color=color, ms=6)
a1.axhline(0, color=INK2, lw=0.8)
a1.set_xlabel("time $t$")
a1.set_ylabel(r"$\langle H\rangle_t - E_0$")
a1.set_title("Energy along the Trotter circuit (N = 4, Néel, $E_0=-0.75$)", loc="left", fontsize=10, color=INK)
a1.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.0, 1.0))
dts = sorted(data)
a2.plot(dts, [0.11 * d for d in dts], ":", color=INK2, lw=1.0, label=r"$\propto dt$")
a2.set_xscale("log"); a2.set_yscale("log")
a2.set_xticks(dts, [f"{d:g}" for d in dts])
a2.xaxis.set_minor_locator(plt.NullLocator())
a2.set_xlabel("Trotter step $dt$")
a2.set_ylabel(r"$\max_{t\leq 2} |\langle H\rangle_t - E_0|$")
a2.set_title("First-order convergence", loc="left", fontsize=10, color=INK)
a2.legend(fontsize=8)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"energy.{ext}"), dpi=180)

# ------------------------------------------------------- conservation constraints
rows = defaultdict(lambda: defaultdict(list))
with open(os.path.join(RES, "conservation_N4.csv")) as f:
    for r in csv.DictReader(f):
        rows[r["observable"]][r["variant"]].append(r)
variants = ["base", "symmetry", "energy=0.03", "symmetry+energy=0.03"]
labels = {"base": "dynamics + positivity", "symmetry": "+ SU(2) invariants, $S^z_{tot}|\\psi\\rangle=0$",
          "energy=0.03": r"+ $|\langle H\rangle-E_0|\leq 0.03$ (not rigorous)",
          "symmetry+energy=0.03": "+ both"}
TEX = {"Z2": r"$\langle Z_2\rangle$", "Z2Z3": r"$\langle Z_2Z_3\rangle$", "X2X3": r"$\langle X_2X_3\rangle$"}
fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.6), sharey=True, constrained_layout=True)
for ax, name in zip(axes, ["Z2", "Z2Z3", "X2X3"]):
    for color, v in zip(SERIES, variants):
        rs = sorted(rows[name][v], key=lambda r: int(r["layer"]))
        t = [float(r["time"]) for r in rs]
        w = [float(r["upper"]) - float(r["lower"]) for r in rs]
        ax.plot(t, w, "o-", color=color, ms=3, lw=1.3, label=labels[v])
    ax.axhline(2.0, color=INK2, lw=0.8, ls=":")
    ax.set_title(f"N = 4, level 1:  {TEX[name]}", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("time $t$ ($dt = 0.25$)")
axes[0].set_ylabel("band width (2 = trivial)")
axes[2].legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.02, 1.0))
fig.suptitle("Width of the SDP band with conservation constraints", color=INK, fontsize=11, x=0.01, ha="left")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"conservation.{ext}"), dpi=180)
print("wrote", OUT)

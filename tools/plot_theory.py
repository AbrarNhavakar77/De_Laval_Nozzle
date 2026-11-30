#!/usr/bin/env python3
"""
Quasi-1D picture of the nozzle for a range of back pressures (no CFD needed).

    python3 tools/plot_theory.py      ->  results/theory_back_pressure_sweep.png

This is the figure I wanted before running anything: where the shock sits
for a given pb/p0, and the three critical pressure ratios that separate the regimes.
"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nozzle_geometry as geo, theory as th

x = np.linspace(0, geo.L, 1401)
pbs = [0.92, 0.75, 0.62, 0.56, 0.0939]     # all choked (pb/p0 < 0.937)
cm = plt.get_cmap("viridis")
fig, ax = plt.subplots(3, 1, figsize=(9, 10), sharex=True, gridspec_kw={"height_ratios": [1, 2, 2]})
ax[0].fill_between(x, geo.height(x), color="0.8"); ax[0].fill_between(x, -geo.height(x), color="0.8")
ax[0].set(ylabel="y [m]", title="planar nozzle, A_in/A* = 2, A_exit/A* = 2 (throat at x = 0.2 m)")
ax[0].set_aspect("equal")
for i, pb in enumerate(pbs):
    M, P, T, xs = th.solution(x, pb)
    c = cm(i / (len(pbs) - 1))
    lab = f"pb/p0 = {pb:g}" + (f"  (shock at x = {xs:.3f} m)" if xs is not None else "")
    ax[1].plot(x, M, c=c, label=lab); ax[2].plot(x, P, c=c)
ax[1].set(ylabel="Mach number"); ax[1].legend(fontsize=8)
ax[2].set(ylabel="p / p0", xlabel="x [m]")
for a in ax[1:]: a.grid(alpha=0.3); a.axvline(geo.XT, c="k", lw=0.6, ls=":")
fig.tight_layout(); os.makedirs("results", exist_ok=True)
fig.savefig("results/theory_back_pressure_sweep.png", dpi=140)
print("wrote results/theory_back_pressure_sweep.png")

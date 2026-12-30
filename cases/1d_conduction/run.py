"""1D wall temperature during the PTS cooldown transient.

Run from the repo root:  python cases/1d_conduction/run.py
Output: results/1d_conduction/
"""
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from rpv_pts.conduction import SA508, SS308, Layer, solve_wall  # noqa: E402

# --- Inputs (docs/assumptions.md) ---
R_INNER = 2.2          # m
T_WALL = 0.215         # m, cladding included
T_CLAD = 0.006         # m
# Heat transfer coefficient: optional first argument, e.g.  python ... run.py 9300
# 3000 W/m2/K is the original assumption; ~9300 is the CFD plume value at 1 % loop flow
# (cases/pwr_plume, LOOP=45). Results for a non-default h go to <name>_h<value>/.
H = float(sys.argv[1]) if len(sys.argv) > 1 else 3000.0   # W/m2/K
TAU = 400.0            # s
T_END, DT = 3600.0, 1.0


def T_fluid(t):
    return 50.0 + 240.0 * math.exp(-t / TAU)


layers = [Layer(T_CLAD, SS308, 24), Layer(T_WALL - T_CLAD, SA508, 209)]
res = solve_wall(layers, 290.0, T_fluid, H, T_END, DT, R_inner=R_INNER, theta=0.5)

out = ROOT / "results" / ("1d_conduction" + (f"_h{H:.0f}" if len(sys.argv) > 1 else ""))
out.mkdir(parents=True, exist_ok=True)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
for ts in (0, 100, 300, 600, 1200, 2400, 3600):
    i = int(np.argmin(np.abs(res.t - ts)))
    a1.plot(res.x * 1000, res.T[i], label=f"{ts:.0f} s")
a1.axvline(T_CLAD * 1000, color="0.6", ls=":", lw=1)
a1.set_xlabel("Depth from inner surface [mm]")
a1.set_ylabel("Temperature [°C]")
a1.set_title("Through-wall temperature profile")
a1.legend(fontsize=8)

a2.plot(res.t, [T_fluid(t) for t in res.t], label="Fluid")
a2.plot(res.t, res.T_surface, label="Inner surface (cladding)")
a2.plot(res.t, res.T[:, -1], label="Outer surface")
a2.set_xlabel("Time [s]")
a2.set_ylabel("Temperature [°C]")
a2.set_title(f"Temperature history (h = {H:.0f} W/m²K)")
a2.legend(fontsize=8)
fig.tight_layout()
fig.savefig(out / "temperature.png", dpi=150)

np.savetxt(out / "surface_history.csv",
           np.column_stack([res.t, [T_fluid(t) for t in res.t], res.T_surface, res.T[:, -1]]),
           delimiter=",", header="t_s,T_fluid_C,T_inner_surface_C,T_outer_surface_C", comments="")

bal = np.max(np.abs(res.energy_in - res.energy_stored)) / np.max(np.abs(res.energy_stored))
dT = res.T[:, -1] - res.T_surface
print(f"Max through-wall temperature difference: {dT.max():.1f} °C at t = {res.t[np.argmax(dT)]:.0f} s")
print(f"Relative energy balance error:           {bal:.1e}")
print(f"Output: {out}")

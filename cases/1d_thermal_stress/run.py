"""Through-wall stress during the PTS transient (1D, elastic).

Run from the repo root:  python cases/1d_thermal_stress/run.py
Output: results/1d_thermal_stress/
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
from rpv_pts.stress import wall_stress  # noqa: E402

# --- Inputs (docs/assumptions.md) ---
R_INNER = 2.2          # m
T_WALL = 0.215         # m, cladding included
T_CLAD = 0.006         # m
N_CLAD, N_BASE = 24, 209
# Heat transfer coefficient: optional first argument, e.g.  python ... run.py 9300
# 3000 W/m2/K is the original assumption; ~9300 is the CFD plume value at 1 % loop flow
# (cases/pwr_plume, LOOP=45). Results for a non-default h go to <name>_h<value>/.
H = float(sys.argv[1]) if len(sys.argv) > 1 else 3000.0   # W/m2/K
TAU = 400.0            # s
T_REF = 290.0          # °C, stress-free temperature (cladding residual stress neglected)
P = 7.5e6              # Pa, constant during the transient (> p_sat(290 °C) = 7.44 MPa)
T_END, DT = 3600.0, 1.0


def T_fluid(t):
    return 50.0 + 240.0 * math.exp(-t / TAU)


layers = [Layer(T_CLAD, SS308, N_CLAD), Layer(T_WALL - T_CLAD, SA508, N_BASE)]
th = solve_wall(layers, T_REF, T_fluid, H, T_END, DT, R_inner=R_INNER, theta=0.5)
total = wall_stress(layers, R_INNER, th.T, T_ref=T_REF, p=P, ends="closed")
thermal = wall_stress(layers, R_INNER, th.T, T_ref=T_REF, p=0.0, ends="free")

out = ROOT / "results" / ("1d_thermal_stress" + (f"_h{H:.0f}" if len(sys.argv) > 1 else ""))
out.mkdir(parents=True, exist_ok=True)
mm = total.x * 1000
i_base = N_CLAD                       # first base-metal element (just below the cladding)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
for ts in (0, 100, 300, 600, 1200, 2400, 3600):
    i = int(np.argmin(np.abs(th.t - ts)))
    a1.plot(mm, total.sigma_t[i], label=f"{ts:.0f} s")
a1.axvline(T_CLAD * 1000, color="0.6", ls=":", lw=1)
a1.axhline(0, color="0.3", lw=0.6)
a1.set_xlabel("Depth from inner surface [mm]")
a1.set_ylabel("Hoop stress [MPa]")
a1.set_title(f"Hoop stress, thermal + {P/1e6:.0f} MPa pressure")
a1.legend(fontsize=8)

a2.plot(th.t, total.sigma_t[:, 0], label="Hoop, cladding surface")
a2.plot(th.t, total.sigma_t[:, i_base], label="Hoop, base metal below cladding")
a2.plot(th.t, total.sigma_z[:, i_base], label="Axial, base metal below cladding")
a2.plot(th.t, thermal.sigma_t[:, i_base], "--", label="Hoop, base metal, thermal only")
a2.axhline(0, color="0.3", lw=0.6)
a2.set_xlabel("Time [s]")
a2.set_ylabel("Stress [MPa]")
a2.set_title("Stress history")
a2.legend(fontsize=8)
fig.tight_layout()
fig.savefig(out / "stress.png", dpi=150)

np.savetxt(out / "stress_history.csv",
           np.column_stack([th.t, th.T_surface, total.sigma_t[:, 0], total.sigma_t[:, i_base],
                            total.sigma_z[:, i_base], thermal.sigma_t[:, i_base]]),
           delimiter=",", comments="",
           header="t_s,T_inner_surface_C,hoop_clad_surface_MPa,hoop_base_MPa,axial_base_MPa,hoop_base_thermal_only_MPa")

dr = np.diff(np.concatenate([[0.0], np.cumsum([l.thickness / l.n_cells for l in layers for _ in range(l.n_cells)])]))
bal = np.max(np.abs(thermal.sigma_t @ dr)) / (np.max(np.abs(thermal.sigma_t)) * T_WALL)
j = int(np.argmax(total.sigma_t[:, i_base]))
bound = SA508.E * SA508.cte * (T_REF - 50.0) / (1 - SA508.nu) / 1e6
print(f"Max hoop stress, cladding surface:     {total.sigma_t[:, 0].max():6.1f} MPa")
print(f"Max hoop stress, base metal:           {total.sigma_t[j, i_base]:6.1f} MPa at t = {th.t[j]:.0f} s")
print(f"  of which pressure ~ pR/t:            {P * R_INNER / T_WALL / 1e6:6.1f} MPa")
print(f"Upper bound E*cte*dT/(1-nu):           {bound:6.1f} MPa")
print(f"Net hoop force (thermal only), rel.:   {bal:.1e}")
print(f"Output: {out}")

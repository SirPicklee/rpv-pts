"""CFD wall map -> CSV for Ansys External Data (imported convection on the vessel inner surface).

Usage (repo root):
    python tools/cfd_to_ansys.py [wall_map.csv] [out.csv]
Defaults: results/pwr_mesh/medium/wall_map_3000-4000avg.csv -> results/ansys/cfd_wall_map.csv

Columns written (SI units):
    x, y, z [m]       points on the vessel inner surface (r = 2.2 m)
    h [W/m2K]         film coefficient: CFD value in the plume (dT > 5 K), H_BACKGROUND elsewhere
    theta [-]         plume mixing factor (290 - T_near) / (290 - 50), 0 outside the plume
    T_<t>s [°C]       fluid temperature at analysis time t:
                      T = T_b(t) - theta (T_b(t) - T_ECC),  T_b(t) = T_ECC + (290 - T_ECC) exp(-t / TAU)
Same fluid model as the 1D chain (src/rpv_pts/pts1d.py, --fluid plume), but with the local theta and h.
"""
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
R_IN, T0, T_ECC, TAU = 2.2, 290.0, 50.0, 400.0
DT_MIN = 5.0                # K, below this the CFD h is not used
H_BACKGROUND = 1000.0       # W/m2K outside the plume (ASSUMPTION, docs/assumptions.md)
H_CLIP = (500.0, 20000.0)
TIMES = [0, 10, 30, 60, 120, 180, 240, 300, 420, 600, 900, 1200, 1800, 2400, 3000, 3600]


def main(src, out):
    d = np.genfromtxt(src, delimiter=",", names=True)
    s, z, Tn, h = d["s_m"], d["z_m"], d["T_fluid_C"], d["h_W_m2K"]
    phi = s / R_IN                                   # unrolled: s = R atan2(-y, -x)
    x, y = -R_IN * np.cos(phi), -R_IN * np.sin(phi)
    valid = np.isfinite(Tn)
    dT = np.where(valid, T0 - Tn, 0.0)
    theta = np.clip(dT / (T0 - T_ECC), 0.0, 1.0)
    plume = valid & (dT > DT_MIN) & np.isfinite(h)
    hh = np.where(plume, np.clip(np.nan_to_num(h), *H_CLIP), H_BACKGROUND)
    theta = np.where(plume, theta, 0.0)

    cols = [x, y, z, hh, theta]
    names = ["x", "y", "z", "h", "theta"]
    for t in TIMES:
        Tb = T_ECC + (T0 - T_ECC) * math.exp(-t / TAU)
        cols.append(Tb - theta * (Tb - T_ECC))
        names.append(f"T_{t}s")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(out, np.column_stack(cols), delimiter=",", header=",".join(names), comments="", fmt="%.6g")

    print(f"{s.size} points -> {out}")
    print(f"  plume points (dT > {DT_MIN:g} K): {plume.sum()} ({plume.mean()*100:.1f} %), "
          f"theta max {theta.max():.3f}, h in plume median {np.median(hh[plume]):.0f} W/m2K")
    i = int(np.argmax(theta))
    print(f"  coldest point: x = {x[i]:.3f}, y = {y[i]:.3f}, z = {z[i]:.3f} m  (theta {theta[i]:.3f}, h {hh[i]:.0f})")
    print(f"  time columns (s): {', '.join(str(t) for t in TIMES)}")


if __name__ == "__main__":
    src = sys.argv[1] if len(sys.argv) > 1 else ROOT / "results/pwr_mesh/medium/wall_map_3000-4000avg.csv"
    out = sys.argv[2] if len(sys.argv) > 2 else ROOT / "results/ansys/cfd_wall_map.csv"
    main(src, out)

"""Compare the Ansys 3D wall temperature at the plume centre with the 1D model.

1. Reads the thermal result file (.rth) with Ansys DPF (no Mechanical GUI).
2. Plume centre = coldest node on the vessel inner surface at the chosen result set,
   searched only below z_max (default 1 m below the nozzle centreline). The wall model
   has no nozzle opening and the CFD map has no points there, so the band around the
   nozzle is excluded (docs/assumptions.md).
3. Takes the line of nodes through the wall at that point: cladding and base metal are
   meshed separately (bonded, not node-matched), so for each through-wall node layer the
   node nearest to the centre in (arc length, z) is used.
4. Runs the 1D solver with the local CFD h and fluid temperature history at the same
   point (nearest point of results/ansys/cfd_wall_map.csv, linear in time, as in the
   Ansys imported-convection table).

Usage (from the repo root):
    python tools/thermal_3d_vs_1d.py cad/ansys/_ProjectScratch/Scr2F1E/file.rth [set] [z_max_mm]

Outputs in results/ansys/:
    thermal_3d_vs_1d.csv   time, depth, T_3d, T_1d
    thermal_3d_vs_1d.png
Units in the .rth: mm, s, degC (N-mm-s solver units).
"""
import csv
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ansys.dpf import core as dpf

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from rpv_pts.conduction import SA508, SS308, Layer, solve_wall  # noqa: E402
from rpv_pts.pts1d import N_BASE, N_CLAD, R_INNER, T0, T_CLAD, T_WALL  # noqa: E402

CFD_MAP = os.path.join("results", "ansys", "cfd_wall_map.csv")
OUT_DIR = os.path.join("results", "ansys")
R_IN_MM = R_INNER * 1000.0
SEARCH_MM = 60.0      # through-wall line: nodes within one element size of the centre


def node_temperatures(model, n_sets, node_ids):
    """(n_sets, n_nodes) temperatures, columns in the order of node_ids."""
    op = model.results.temperature
    out = np.empty((n_sets, len(node_ids)))
    for i in range(n_sets):
        f = op(time_scoping=[i + 1]).eval()[0]
        fid = np.asarray(f.scoping.ids)
        order = np.argsort(fid)
        pos = order[np.searchsorted(fid[order], node_ids)]
        out[i] = np.asarray(f.data)[pos]
    return out


def load_cfd_point(x_m, y_m, z_m):
    with open(CFD_MAP, newline="") as fh:
        rows = list(csv.DictReader(fh))
    xyz = np.array([[float(r["x"]), float(r["y"]), float(r["z"])] for r in rows])
    k = int(np.argmin(np.sum((xyz - [x_m, y_m, z_m]) ** 2, axis=1)))
    row = rows[k]
    tcols = [c for c in row if c.startswith("T_") and c.endswith("s")]
    times = np.array([float(c[2:-1]) for c in tcols])
    temps = np.array([float(row[c]) for c in tcols])
    dist = float(np.sqrt(np.sum((xyz[k] - [x_m, y_m, z_m]) ** 2)))
    return float(row["h"]), times, temps, dist


def main(path, set_for_centre=3, z_max_mm=-1000.0):
    dpf.start_local_server()
    model = dpf.Model(path)
    mesh = model.metadata.meshed_region
    ids = np.asarray(mesh.nodes.scoping.ids)
    xyz = np.asarray(mesh.nodes.coordinates_field.data)          # mm, same order as ids
    r = np.hypot(xyz[:, 0], xyz[:, 1])
    ang = np.arctan2(xyz[:, 1], xyz[:, 0])
    times = np.asarray(model.metadata.time_freq_support.time_frequencies.data)

    # coldest inner-surface node at the chosen set
    inner = np.where((np.abs(r - R_IN_MM) < 0.5) & (xyz[:, 2] < z_max_mm))[0]
    T_inner = node_temperatures(model, set_for_centre, ids[inner])[-1]
    c = inner[int(np.argmin(T_inner))]
    ang_c, z_c = ang[c], xyz[c, 2]
    print(f"plume centre (set {set_for_centre}, t = {times[set_for_centre - 1]:.0f} s): "
          f"x {xyz[c, 0]:.0f} y {xyz[c, 1]:.0f} z {z_c:.0f} mm, T {T_inner.min():.1f} C")

    # line of nodes through the wall: nearest node to the centre in each radial layer
    d_arc = np.abs(np.angle(np.exp(1j * (ang - ang_c)))) * R_IN_MM
    d_in = np.hypot(d_arc, xyz[:, 2] - z_c)
    near = np.where(d_in < SEARCH_MM)[0]
    layer = np.round(r[near], 1)
    line = []
    for lv in np.unique(layer):
        members = near[layer == lv]
        line.append(members[int(np.argmin(d_in[members]))])
    line = np.array(line)
    line = line[np.argsort(r[line])]
    depth = (r[line] - R_IN_MM) / 1000.0                                  # m
    print(f"{len(line)} nodes through the wall, depth {depth[0]*1e3:.1f} ... {depth[-1]*1e3:.1f} mm, "
          f"max offset from the centre line {d_in[line].max():.1f} mm")
    T3 = node_temperatures(model, len(times), ids[line])                  # (nt, n_line)

    # 1D with the local CFD boundary condition
    h, tt, Tf, dist = load_cfd_point(xyz[c, 0] / 1e3, xyz[c, 1] / 1e3, z_c / 1e3)
    print(f"CFD point {dist*1e3:.0f} mm away: h {h:.0f} W/m2K, T_fluid(0) {Tf[0]:.1f} C")
    layers = [Layer(T_CLAD, SS308, N_CLAD), Layer(T_WALL - T_CLAD, SA508, N_BASE)]
    res = solve_wall(layers, T0, lambda t: float(np.interp(t, tt, Tf)), h, 3600.0, 1.0,
                     R_inner=R_INNER, theta=0.5)
    T1 = np.empty_like(T3)
    for i, t in enumerate(times):
        Ti = np.array([np.interp(t, res.t, res.T[:, j]) for j in range(res.T.shape[1])])
        T1[i] = np.interp(depth, res.x, Ti, left=None)
        T1[i, 0] = np.interp(t, res.t, res.T_surface)                      # node on the surface

    # outputs
    os.makedirs(OUT_DIR, exist_ok=True)
    out_csv = os.path.join(OUT_DIR, "thermal_3d_vs_1d.csv")
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["time_s", "depth_mm", "T_3d_C", "T_1d_C"])
        for i, t in enumerate(times):
            for j, d in enumerate(depth):
                w.writerow([f"{t:.1f}", f"{d*1e3:.2f}", f"{T3[i, j]:.3f}", f"{T1[i, j]:.3f}"])

    diff = T3 - T1
    print(f"{'time_s':>7} {'T3_in':>7} {'T1_in':>7} {'T3_25mm':>8} {'T1_25mm':>8} {'max|dT|':>8}")
    j25 = int(np.argmin(np.abs(depth - 0.025)))
    for i in range(len(times)):
        if i < 8 or i % 5 == 0 or i == len(times) - 1:
            print(f"{times[i]:7.0f} {T3[i, 0]:7.1f} {T1[i, 0]:7.1f} {T3[i, j25]:8.1f} "
                  f"{T1[i, j25]:8.1f} {np.abs(diff[i]).max():8.2f}")
    print(f"max |T_3d - T_1d| over all times and depths: {np.abs(diff).max():.2f} K")

    fig, ax = plt.subplots(figsize=(7, 4.5))
    pick = [1, 2, 3, 5, 9, len(times) - 1]
    for k, i in enumerate(pick):
        col = f"C{k}"
        ax.plot(depth * 1e3, T3[i], "-", color=col, label=f"{times[i]:.0f} s")
        ax.plot(depth * 1e3, T1[i], "--", color=col)
    ax.set_xlabel("depth from inner surface [mm]")
    ax.set_ylabel("temperature [°C]")
    ax.set_title("Plume centre: Ansys 3D (solid) vs 1D model (dashed)")
    ax.legend(title="time", fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    out_png = os.path.join(OUT_DIR, "thermal_3d_vs_1d.png")
    fig.savefig(out_png, dpi=150)
    print(f"wrote {out_csv} and {out_png}")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3, 4):
        sys.exit(__doc__)
    main(sys.argv[1],
         int(sys.argv[2]) if len(sys.argv) > 2 else 3,
         float(sys.argv[3]) if len(sys.argv) > 3 else -1000.0)

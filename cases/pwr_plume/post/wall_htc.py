"""Heat transfer coefficient map on the vessel inner surface (ParaView pvbatch).

Usage (Ubuntu, after reconstructPar):
    pvbatch post/wall_htc.py <case_dir> <time | t0:t1> <out_dir> [offset_m]
    (t0:t1 averages q and T over the written times in that range)

Method: the vessel wall is held at T_W = 290 °C. At every wall point the fluid
temperature is sampled at a distance `offset` (default 20 mm) into the downcomer,
and
    h = q_wall / (T_W - T_fluid)
with q_wall from the wallHeatFlux function object. Points where T_W - T_fluid
is below DT_MIN are not given an h (no cooling there).

Writes to out_dir:
    wall_q_<time>.png, wall_Tnear_<time>.png, wall_h_<time>.png  (unrolled maps)
    wall_map_<time>.csv   arc length s (cold leg at 0), z, T_fluid, q, h per wall point
and prints summary statistics.
"""
import math
import os
import sys

import numpy as np
from paraview.simple import *  # noqa: F401,F403
from paraview import servermanager as sm
from vtk.numpy_interface import dataset_adapter as dsa

R_IN = 2.2         # m
T_W = 563.15       # K, fixed wall temperature
DT_MIN = 5.0       # K


def reader_for(case, regions, fields):
    foam = os.path.join(case, "case.foam")
    if not os.path.exists(foam):
        open(foam, "w").close()
    r = OpenFOAMReader(FileName=foam)
    avail = list(r.MeshRegions.Available)
    pick = [a for a in avail if any(a == g or a.endswith("/" + g) for g in regions)]
    if not pick:
        sys.exit(f"none of {regions} in {avail}")
    r.MeshRegions = pick
    r.CellArrays = fields
    return r


def white(view):
    try:
        view.UseColorPaletteForBackground = 0
    except AttributeError:
        pass
    view.Background = [1, 1, 1]
    view.OrientationAxesVisibility = 0


def unrolled_map(src, array, title, vmin, vmax, path, t):
    v = CreateView("RenderView")
    v.ViewSize = [1600, 800]
    white(v)
    d = Show(src, v)
    ColorBy(d, ("POINTS", array))
    L = GetColorTransferFunction(array)
    L.ApplyPreset("Cool to Warm" if array != "h" else "Viridis (matplotlib)", True)
    L.RescaleTransferFunction(vmin, vmax)
    L.AutomaticRescaleRangeMode = "Never"
    d.SetScalarBarVisibility(v, True)
    sb = GetScalarBar(L, v)
    sb.Title = title
    sb.ComponentTitle = ""
    sb.TitleColor = [0, 0, 0]
    sb.LabelColor = [0, 0, 0]
    tx = Text(Text=f"{title}  -  vessel inner surface unrolled (cold leg at s = 0), iteration {t:g}")
    td = Show(tx, v)
    td.Color = [0, 0, 0]
    td.WindowLocation = "Upper Center"
    v.CameraPosition = [0, -40, -1.85]
    v.CameraFocalPoint = [0, 0, -1.85]
    v.CameraViewUp = [0, 0, 1]
    v.ViewTime = t
    ResetCamera(v)
    SaveScreenshot(path, v, ImageResolution=[1600, 800])


def main(case, tspec, out, offset):
    """tspec: one written time ("5000") or a range ("3000:4000") to average over."""
    os.makedirs(out, exist_ok=True)
    s = (R_IN - offset) / R_IN

    wall = reader_for(case, ["pwr_wall_vessel"], ["wallHeatFlux"])
    wallp = CellDatatoPointData(Input=MergeBlocks(Input=wall))
    shifted = Transform(Input=wallp)
    shifted.Transform = "Transform"
    shifted.Transform.Scale = [s, s, 1.0]            # same points, moved `offset` into the fluid

    vol = reader_for(case, ["internalMesh"], ["T"])
    volp = CellDatatoPointData(Input=MergeBlocks(Input=vol))
    rs = ResampleWithDataset(SourceDataArrays=volp, DestinationMesh=shifted)
    rs.PassPointArrays = 1

    calc = Calculator(Input=rs)
    calc.ResultArrayName = "Tnear_C"
    calc.Function = "T-273.15"
    q = Calculator(Input=calc)
    q.ResultArrayName = "q_kW"
    q.Function = "wallHeatFlux/1000"
    h = Calculator(Input=q)
    h.ResultArrayName = "h"
    h.Function = f"wallHeatFlux/({T_W}-T)"
    unroll = Calculator(Input=h)
    unroll.CoordinateResults = 1
    unroll.Function = f"{R_IN}*atan2(-coordsY,-coordsX)*iHat + coordsZ*kHat"
    if ":" in tspec:
        t0, t1 = (float(v) for v in tspec.split(":"))
        times = [x for x in wall.TimestepValues if t0 - 1e-6 <= x <= t1 + 1e-6 and x > 0]
        if not times:
            sys.exit(f"no written times in {tspec} (reconstructPar -time {tspec}?)")
        tag = f"{t0:g}-{t1:g}avg"
    else:
        times = [float(tspec)]
        tag = f"{times[0]:g}"
    t = times[-1]

    # Average wall heat flux and near-wall fluid temperature over the written times
    Tsum = qsum = None
    for ti in times:
        unroll.UpdatePipeline(ti)
        d = dsa.WrapDataObject(sm.Fetch(unroll))
        Ti = np.asarray(d.PointData["T"], dtype=float).copy()
        qi = np.asarray(d.PointData["wallHeatFlux"], dtype=float).copy()
        mi = np.asarray(d.PointData["vtkValidPointMask"]) > 0 if "vtkValidPointMask" in d.PointData.keys() else np.ones(Ti.size, bool)
        mi &= Ti > 200.0
        if Tsum is None:
            pts = np.asarray(d.Points).copy()
            Tsum, qsum, ok = np.zeros_like(Ti), np.zeros_like(qi), mi.copy()
        Tsum += np.where(mi, Ti, 0.0)
        qsum += qi
        ok &= mi
    T = Tsum / len(times)
    qw = qsum / len(times)
    print(f"times averaged: {', '.join(f'{x:g}' for x in times)}")
    # Points shifted outside the fluid mesh (top edge, nozzle rim) get T = 0 from the resampler
    bad = ~ok | (T < 200.0)
    ok = ~bad
    T = np.where(ok, T, np.nan)
    dT = T_W - T
    cool = ok & (dT > DT_MIN)
    hv = np.where(cool, qw / np.where(cool, dT, 1.0), np.nan)

    np.savetxt(os.path.join(out, f"wall_map_{tag}.csv"),
               np.column_stack([pts[:, 0], pts[:, 2], T - 273.15, qw, hv]),
               delimiter=",", header="s_m,z_m,T_fluid_C,q_W_m2,h_W_m2K", comments="", fmt="%.6g")

    frac = cool.mean()
    print(f"iteration {tag}, sampling offset {offset*1000:.0f} mm, {T.size} wall points ({bad.sum()} outside the fluid, skipped)")
    print(f"  q: min {qw.min()/1e3:.1f}  mean {qw.mean()/1e3:.1f}  max {qw.max()/1e3:.1f} kW/m2  (negative points: {np.mean(qw < 0)*100:.1f} %)")
    print(f"  T_fluid near wall: min {np.nanmin(T)-273.15:.1f} °C, median {np.nanmedian(T)-273.15:.1f} °C, cooled area (dT > {DT_MIN:g} K) ~ {frac*100:.1f} % of the wall (~{frac*72.9:.1f} m2)")
    if cool.any():
        hc = hv[cool]
        print(f"  h in the cooled region: median {np.median(hc):.0f}, mean {hc.mean():.0f}, "
              f"10-90 % {np.percentile(hc, 10):.0f}-{np.percentile(hc, 90):.0f}, max {hc.max():.0f} W/m2K")
        for thr in (20.0, 50.0):
            m = ok & (dT > thr)
            if m.any():
                print(f"  h where dT > {thr:g} K ({m.mean()*100:.1f} % of the wall): median {np.median(hv[m]):.0f} W/m2K")
        i = int(np.nanargmin(T))
        print(f"  coldest near-wall fluid at s = {pts[i,0]:.2f} m, z = {pts[i,2]:.2f} m: "
              f"T = {T[i]-273.15:.1f} °C, q = {qw[i]/1e3:.0f} kW/m2, h = {hv[i]:.0f} W/m2K")

    if len(times) > 1:
        print(f"written to {out} (averaged: CSV and statistics only, no pictures)")
        return
    unrolled_map(unroll, "q_kW", "q [kW/m2]", 0.0, max(1.0, float(np.percentile(qw, 99.5)) / 1e3),
                 os.path.join(out, f"wall_q_{tag}.png"), t)
    unrolled_map(unroll, "Tnear_C", f"T fluid at {offset*1000:.0f} mm [°C]", max(50.0, float(np.nanmin(T)) - 273.15), 290.0,
                 os.path.join(out, f"wall_Tnear_{tag}.png"), t)
    unrolled_map(unroll, "h", "h [W/m2K]", 0.0, 10000.0, os.path.join(out, f"wall_h_{tag}.png"), t)
    print(f"written to {out}")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(os.path.expanduser(sys.argv[1]), sys.argv[2], sys.argv[3],
         float(sys.argv[4]) if len(sys.argv) > 4 else 0.020)

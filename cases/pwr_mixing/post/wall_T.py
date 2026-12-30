"""Wall temperature pictures for the PWR mixing case (ParaView pvbatch).

Usage (Ubuntu):
    pvbatch post/wall_T.py <case_dir> <time> <out_dir>
e.g.
    pvbatch /mnt/c/.../cases/pwr_mixing/post/wall_T.py ~/run/pwr_mixing 5 /mnt/c/.../results/pwr_mixing

Writes:
    wall_T_unrolled_t<time>.png   vessel inner surface unrolled: arc length (cold leg at 0) vs height
    slice_T_t<time>.png           vertical slice y = 0 through the cold leg, ECC line and downcomer
and prints the minimum vessel-wall temperature and where it is.
The case must be reconstructed (reconstructPar).
"""
import math
import os
import sys

from paraview.simple import *  # noqa: F401,F403
from paraview import servermanager as sm
from vtk.numpy_interface import dataset_adapter as dsa

R_IN = 2.2   # m, vessel inner radius


def reader_for(case, regions):
    foam = os.path.join(case, "case.foam")
    if not os.path.exists(foam):
        open(foam, "w").close()
    r = OpenFOAMReader(FileName=foam)
    avail = list(r.MeshRegions.Available)
    pick = [a for a in avail if any(a == g or a.endswith("/" + g) for g in regions)]
    if not pick:
        sys.exit(f"none of {regions} in {avail}")
    r.MeshRegions = pick
    r.CellArrays = ["T"]
    return r


def celsius(src):
    c = Calculator(Input=src)
    c.ResultArrayName = "T_C"
    c.Function = "T-273.15"
    return c


def lut(vmin, vmax):
    L = GetColorTransferFunction("T_C")
    L.ApplyPreset("Cool to Warm", True)
    L.RescaleTransferFunction(vmin, vmax)
    L.AutomaticRescaleRangeMode = "Never"
    return L


def bar(disp, view, title):
    disp.SetScalarBarVisibility(view, True)
    sb = GetScalarBar(GetColorTransferFunction("T_C"), view)
    sb.Title = title
    sb.ComponentTitle = ""


def main(case, t, out):
    os.makedirs(out, exist_ok=True)
    tag = f"{t:g}"

    # --- vessel wall: min temperature and location ----------------------------
    wall = reader_for(case, ["pwr_wall_vessel"])
    wall.UpdatePipeline(t)
    merged = MergeBlocks(Input=wall)
    cc = CellCenters(Input=merged)
    cc.UpdatePipeline(t)
    d = dsa.WrapDataObject(sm.Fetch(cc))
    T = d.PointData["T"]
    i = int(T.argmin())
    x, y, z = d.Points[i]
    theta = math.degrees(math.atan2(-y, -x))
    print(f"t = {t} s  vessel wall: min T = {T.min() - 273.15:.1f} °C at "
          f"z = {z:.2f} m, angle from cold leg = {theta:.0f}°  (mean {T.mean() - 273.15:.2f} °C)")
    tmin = float(T.min()) - 273.15

    # --- unrolled vessel wall --------------------------------------------------
    # The reader gives cell data; the calculators need point data (and point coordinates)
    unroll = Calculator(Input=CellDatatoPointData(Input=merged))
    unroll.CoordinateResults = 1
    unroll.Function = f"{R_IN}*atan2(-coordsY,-coordsX)*iHat + coordsZ*kHat"
    wc = celsius(unroll)
    v = CreateView("RenderView")
    v.ViewSize = [1600, 800]
    v.OrientationAxesVisibility = 0
    v.Background = [1, 1, 1]
    disp = Show(wc, v)
    ColorBy(disp, ("POINTS", "T_C"))
    lut(min(tmin, 289.0), 290.0)
    bar(disp, v, "T [°C]")
    v.CameraPosition = [0, -40, -1.85]
    v.CameraFocalPoint = [0, 0, -1.85]
    v.CameraViewUp = [0, 0, 1]
    v.ViewTime = t
    ResetCamera(v)
    txt = Text(Text=f"Vessel inner surface, unrolled (cold leg at 0), t = {tag} s")
    td = Show(txt, v)
    td.Color = [0, 0, 0]
    td.WindowLocation = "Upper Center"
    SaveScreenshot(os.path.join(out, f"wall_T_unrolled_t{tag}.png"), v, ImageResolution=[1600, 800])

    # --- slice y = 0 -------------------------------------------------------------
    vol = reader_for(case, ["internalMesh"])
    sl = Slice(Input=CellDatatoPointData(Input=vol))
    sl.SliceType = "Plane"
    sl.SliceType.Origin = [0, 0, 0]
    sl.SliceType.Normal = [0, 1, 0]
    sc = celsius(sl)
    v2 = CreateView("RenderView")
    v2.ViewSize = [1800, 900]
    v2.OrientationAxesVisibility = 0
    v2.Background = [1, 1, 1]
    d2 = Show(sc, v2)
    ColorBy(d2, ("POINTS", "T_C"))
    lut(50.0, 290.0)
    bar(d2, v2, "T [°C]")
    v2.CameraPosition = [-3.5, -40, -1.5]
    v2.CameraFocalPoint = [-3.5, 0, -1.5]
    v2.CameraViewUp = [0, 0, 1]
    v2.ViewTime = t
    ResetCamera(v2)
    t2 = Text(Text=f"Slice y = 0 (cold leg, ECC line, downcomer), t = {tag} s")
    t2d = Show(t2, v2)
    t2d.Color = [0, 0, 0]
    t2d.WindowLocation = "Upper Center"
    SaveScreenshot(os.path.join(out, f"slice_T_t{tag}.png"), v2, ImageResolution=[1800, 900])
    print(f"pictures written to {out}")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(os.path.expanduser(sys.argv[1]), float(sys.argv[2]), sys.argv[3])

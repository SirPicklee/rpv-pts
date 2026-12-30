"""NXOpen Python journal: parametric PTS geometry (fluid + vessel wall).

Run in NX:  Alt+F8 (File > Execute > NX Open...) and pick this file.
It creates a new part and STEP files next to this script, in cad/<CASE>/:
    <CASE>.prt    NX part with all bodies
    fluid.stp     fluid domain: cold leg + ECC line + downcomer annulus (one body)
    wall.stp      vessel wall: CLADDING and BASE bodies (plain cylinders unless
                  NOZZLE_HOLE is True)
Units: mm. Coordinates: z up, vessel axis = z, cold leg along +x towards the
vessel (inlet at x < 0), nozzle centreline at z = 0.

Every dimension is a parameter below. Values marked ASSUMPTION are listed in
docs/assumptions.md. Developed without access to NX 2606; if a call fails,
send the error text from the NX listing / journal window.
"""
import math
import os

import NXOpen
import NXOpen.Features
import NXOpen.GeometricUtilities

CASE = "pwr"   # "pwr" or "rocom"

PARAMS = {
    # Generic Westinghouse-type 4-loop PWR (ASSUMPTION unless noted)
    "pwr": dict(
        R_IN=2200.0,        # vessel inner radius to cladding surface (matches 1D model)
        CLAD=6.0,           # cladding thickness
        WALL=215.0,         # total wall thickness, cladding included
        GAP=250.0,          # downcomer gap (vessel inner surface to core barrel)
        Z_TOP=800.0,        # top of modelled downcomer above nozzle centreline
        Z_BOT=-4500.0,      # bottom of modelled downcomer (outlet plane)
        CL_ID=698.5,        # cold leg inner diameter (27.5 in)
        CL_LEN=7000.0,      # cold leg length from vessel inner surface to inlet
        ECC_ID=216.0,       # ECC injection line inner diameter (~10 in Sch 140)
        ECC_DIST=2500.0,    # ECC axis distance from vessel inner surface along the cold leg
        ECC_LEN=1000.0,     # ECC line length above the cold-leg top
        ECC_ANGLE=0.0,      # ECC tilt from vertical, deg (0 = injects straight down)
        MAKE_WALL=True,
        NOZZLE_HOLE=False,  # False: plain wall, nozzle not modelled (see docs/assumptions.md)
    ),
    # ROCOM 1:5 (HZDR): None = unknown, waiting for HZDR geometry
    "rocom": dict(
        R_IN=500.0, CLAD=0.0, WALL=0.0, GAP=63.0,
        Z_TOP=None, Z_BOT=None,
        CL_ID=150.0, CL_LEN=None,
        ECC_ID=44.5,        # derived from 3.6 m3/h at 0.643 m/s (Carija et al. 2020)
        ECC_DIST=None, ECC_LEN=None, ECC_ANGLE=None,
        MAKE_WALL=False, NOZZLE_HOLE=False,
    ),
}

BT = NXOpen.GeometricUtilities.BooleanOperation.BooleanType
UPD = NXOpen.SmartObject.UpdateOption.WithinModeling


def cylinder(part, origin, direction, diameter, height, op=BT.Create, targets=None):
    """Cylinder from origin along direction; op Create/Unite/Subtract on targets."""
    b = part.Features.CreateCylinderBuilder(NXOpen.Features.Feature.Null)
    b.Type = NXOpen.Features.CylinderBuilder.Types.AxisDiameterAndHeight
    b.Diameter.RightHandSide = repr(float(diameter))
    b.Height.RightHandSide = repr(float(height))
    p = NXOpen.Point3d(*(float(c) for c in origin))       # NXOpen needs floats, not ints
    v = NXOpen.Vector3d(*(float(c) for c in direction))
    d = part.Directions.CreateDirection(p, v, UPD)
    axis = part.Axes.CreateAxis(part.Points.CreatePoint(p), d, UPD)
    b.Axis = axis
    b.BooleanOption.Type = op
    if targets:
        b.BooleanOption.SetTargetBodies(targets)
    feat = b.CommitFeature()
    b.Destroy()
    return feat


def first_body(feat):
    return feat.GetBodies()[0]


def export_step(session, bodies, path):
    sc = session.DexManager.CreateStepCreator()
    sc.ExportAs = NXOpen.StepCreator.ExportAsOption.Ap242
    sc.ExportFrom = NXOpen.StepCreator.ExportFromOption.DisplayPart
    sc.ObjectTypes.Solids = True
    sc.ExportSelectionBlock.SelectionScope = NXOpen.ObjectSelector.Scope.SelectedObjects
    sc.ExportSelectionBlock.SelectionComp.Add(bodies)
    sc.OutputFile = path
    sc.FileSaveFlag = False
    sc.LayerMask = "1-256"
    sc.Commit()
    sc.Destroy()


def main():
    P = PARAMS[CASE]
    missing = [k for k, v in P.items() if v is None]
    s = NXOpen.Session.GetSession()
    lw = s.ListingWindow
    lw.Open()
    if missing:
        lw.WriteLine(f"Case '{CASE}' has unknown dimensions: {', '.join(missing)}. Nothing built.")
        return

    try:
        here = os.path.dirname(os.path.abspath(__file__))
    except NameError:
        here = os.getcwd()
    out = os.path.join(here, CASE)
    os.makedirs(out, exist_ok=True)
    prt = os.path.join(out, f"{CASE}.prt")
    # Close a part of the same name left open by an earlier run (unsaved changes discarded)
    for open_part in list(s.Parts):
        try:
            same = (os.path.normcase(open_part.FullPath) == os.path.normcase(prt)
                    or open_part.Leaf == CASE)
        except Exception:
            same = False
        if same:
            open_part.Close(NXOpen.BasePart.CloseWholeTree.TrueValue,
                            NXOpen.BasePart.CloseModified.CloseModified, None)
    if os.path.exists(prt):
        os.remove(prt)
    part = s.Parts.NewDisplay(prt, NXOpen.Part.Units.Millimeters)

    R_in, gap = P["R_IN"], P["GAP"]
    R_bar = R_in - gap
    z0, z1 = P["Z_BOT"], P["Z_TOP"]
    H = z1 - z0
    up = (0.0, 0.0, 1.0)

    # --- Fluid: downcomer annulus -------------------------------------------------
    f = cylinder(part, (0, 0, z0), up, 2 * R_in, H)
    fluid = first_body(f)
    cylinder(part, (0, 0, z0 - 1), up, 2 * R_bar, H + 2, BT.Subtract, [fluid])

    # --- Fluid: cold leg (ends half-way into the downcomer gap) ---------------------
    x_in = -(R_in + P["CL_LEN"])
    x_end = -(R_in - 0.5 * gap)
    cylinder(part, (x_in, 0, 0), (1, 0, 0), P["CL_ID"], x_end - x_in, BT.Unite, [fluid])

    # --- Fluid: ECC line, from the cold-leg axis upwards (tilted in the y-z plane) --
    a = math.radians(P["ECC_ANGLE"])
    x_ecc = -(R_in + P["ECC_DIST"])
    L_ecc = 0.5 * P["CL_ID"] + P["ECC_LEN"]
    cylinder(part, (x_ecc, 0, 0), (0, math.sin(a), math.cos(a)), P["ECC_ID"], L_ecc,
             BT.Unite, [fluid])
    fluid.SetName("FLUID")

    bodies_wall = []
    if P["MAKE_WALL"]:
        R_c, R_out = R_in + P["CLAD"], R_in + P["WALL"]
        c = cylinder(part, (0, 0, z0), up, 2 * R_c, H)
        clad = first_body(c)
        cylinder(part, (0, 0, z0 - 1), up, 2 * R_in, H + 2, BT.Subtract, [clad])
        b = cylinder(part, (0, 0, z0), up, 2 * R_out, H)
        base = first_body(b)
        cylinder(part, (0, 0, z0 - 1), up, 2 * R_c, H + 2, BT.Subtract, [base])
        if P["NOZZLE_HOLE"]:
            # Hole through cladding and base metal, same diameter as the cold leg.
            # One subtract per body (one tool with two targets cut only the first one),
            # and the tool reaches past the inner surface at the hole edge
            # (x = -sqrt(R_in^2 - r^2)), so no sliver of cladding is left.
            r = 0.5 * P["CL_ID"]
            x_h = -(R_out + 200.0)
            x_e = -(math.sqrt(R_in**2 - r**2) - 50.0)
            for body in (clad, base):
                cylinder(part, (x_h, 0, 0), (1, 0, 0), P["CL_ID"], x_e - x_h,
                         BT.Subtract, [body])
        clad.SetName("CLADDING")
        base.SetName("BASE")
        bodies_wall = [clad, base]

    part.Save(NXOpen.BasePart.SaveComponents.TrueValue, NXOpen.BasePart.CloseAfterSave.FalseValue)
    export_step(s, [fluid], os.path.join(out, "fluid.stp"))
    if bodies_wall:
        export_step(s, bodies_wall, os.path.join(out, "wall.stp"))

    # Hand-check volumes (m3) to compare with Analysis > Measure Body
    mm3 = 1e-9
    v_ann = math.pi * (R_in**2 - R_bar**2) * H * mm3
    v_cl = math.pi * (P["CL_ID"] / 2) ** 2 * P["CL_LEN"] * mm3
    lw.WriteLine(f"Built case '{CASE}' in {out}")
    lw.WriteLine(f"  annulus volume   {v_ann:8.3f} m3")
    lw.WriteLine(f"  cold leg volume  ~{v_cl:7.3f} m3 (outside the vessel)")
    if bodies_wall:
        v_clad = math.pi * ((R_in + P['CLAD'])**2 - R_in**2) * H * mm3
        lw.WriteLine(f"  cladding volume  ~{v_clad:7.3f} m3 (before the nozzle hole)")
    lw.WriteLine("  STEP: fluid.stp" + (", wall.stp" if bodies_wall else ""))


if __name__ == "__main__":
    main()

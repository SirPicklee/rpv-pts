"""Convert the fluid STEP from NX into one multi-region STL for snappyHexMesh.

Usage (Ubuntu, from the case folder):
    python3 geometry/step_to_stl.py ../../cad/pwr/fluid.stp constant/geometry/pwr.stl [size_m]

Units are converted to metres. Faces are sorted into named regions by their
bounding boxes:
    inlet_cl     planar face at the minimum x (cold-leg inlet)
    inlet_ecc    planar face at the maximum z (top of the ECC line)
    outlet       planar face at the minimum z (bottom of the downcomer)
    wall_top     other horizontal planar faces (top of the annulus)
    wall_vessel  cylinder at the largest radius (vessel inner surface)
    wall_barrel  cylinder at the smaller radius (core barrel)
    wall_coldleg long faces in x (cold-leg pipe)
    wall_ecc     remaining faces (ECC pipe)
Requires: pip install gmsh
"""
import math
import sys

import gmsh

TOL = 2e-3   # m


def classify(bb, gbb, r_vessel):
    x0, y0, z0, x1, y1, z1 = bb
    X0, Y0, Z0, X1, Y1, Z1 = gbb
    if x1 - x0 < TOL and abs(x0 - X0) < TOL:
        return "inlet_cl"
    if z1 - z0 < TOL:
        if abs(z0 - Z1) < TOL:
            return "inlet_ecc"
        if abs(z0 - Z0) < TOL:
            return "outlet"
        return "wall_top"
    if abs(z0 - Z0) < TOL:           # spans down to the outlet: annulus cylinders
        r = max(abs(x0), abs(x1), abs(y0), abs(y1))
        return "wall_vessel" if abs(r - r_vessel) < TOL else "wall_barrel"
    if x1 - x0 > 1.0:
        return "wall_coldleg"
    return "wall_ecc"


def main(step, out, size=0.06):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setString("Geometry.OCCTargetUnit", "M")
    gmsh.model.occ.importShapes(step)
    gmsh.model.occ.synchronize()

    gbb = gmsh.model.getBoundingBox(-1, -1)
    surfs = [t for _, t in gmsh.model.getEntities(2)]
    bbs = {t: gmsh.model.getBoundingBox(2, t) for t in surfs}
    r_vessel = max(max(abs(b[0]), abs(b[3]), abs(b[1]), abs(b[4]))
                   for b in bbs.values() if abs(b[2] - gbb[2]) < TOL and b[5] - b[2] > TOL)
    groups = {}
    for t in surfs:
        groups.setdefault(classify(bbs[t], gbb, r_vessel), []).append(t)

    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", size / 5)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 24)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(2)

    tags, coords, _ = gmsh.model.mesh.getNodes()
    xyz = {int(n): (coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]) for i, n in enumerate(tags)}

    n_tri, lines, areas = 0, [], {}
    for name in sorted(groups):
        lines.append(f"solid {name}")
        area = 0.0
        for t in groups[name]:
            etypes, _, enodes = gmsh.model.mesh.getElements(2, t)
            for et, nodes in zip(etypes, enodes):
                if et != 2:               # 3-node triangles only
                    continue
                for k in range(0, len(nodes), 3):
                    a, b, c = (xyz[int(nodes[k + j])] for j in range(3))
                    u = [b[i] - a[i] for i in range(3)]
                    v = [c[i] - a[i] for i in range(3)]
                    nrm = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
                    L = math.sqrt(sum(q * q for q in nrm)) or 1.0
                    area += 0.5 * L
                    lines.append("  facet normal {:.6e} {:.6e} {:.6e}".format(*(q / L for q in nrm)))
                    lines.append("    outer loop")
                    for p in (a, b, c):
                        lines.append("      vertex {:.9e} {:.9e} {:.9e}".format(*p))
                    lines.append("    endloop")
                    lines.append("  endfacet")
                    n_tri += 1
        lines.append(f"endsolid {name}")
        areas[name] = area
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    gmsh.finalize()

    print(f"bounding box [m]: x {gbb[0]:.3f}..{gbb[3]:.3f}  y {gbb[1]:.3f}..{gbb[4]:.3f}  z {gbb[2]:.3f}..{gbb[5]:.3f}")
    print(f"{n_tri} triangles -> {out}")
    print(f"{'region':14s} {'faces':>5s} {'area [m2]':>10s}")
    for name in sorted(groups):
        print(f"{name:14s} {len(groups[name]):5d} {areas[name]:10.4f}")
    for need in ("inlet_cl", "inlet_ecc", "outlet", "wall_vessel"):
        if need not in groups:
            sys.exit(f"ERROR: region '{need}' not found")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 0.06)

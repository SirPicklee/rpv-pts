# Ansys 3D transient thermal model and check against the 1D model

## Model (Ansys Workbench 2025 R2, project `cad/ansys/pts_wall.wbpj`, not in the repo)
| Item | Setting |
|---|---|
| Geometry | `cad/pwr/wall.stp` from `cad/build_geometry.py` (NOZZLE_HOLE = False): CLADDING 2200–2206 mm and BASE 2206–2415 mm, z = −4.5 … 0.8 m |
| Materials | SA-508 and 308L as in the 1D model, constant properties |
| Mesh | linear hex, element size 60 mm; BASE sweep (Automatic Thin) 30 layers, CLADDING sweep 3 layers; 692 751 solid elements, 740 274 nodes (DPF lists 731 653 elements including the surface elements for the convection load) |
| Initial temperature | 290 °C |
| Inner surface | Imported Convection from External Data (`results/ansys/cfd_wall_map.csv`): film coefficient HTC1, ambient temperature Temperature1…16 at t = 0, 10, 30, 60, 120, 180, 240, 300, 420, 600, 900, 1200, 1800, 2400, 3000, 3600 s |
| Mapping | Profile Preserving, weighting **Distance Based Average** (Triangulation left nodes in the nozzle band unloaded) |
| Tabular Loading | **Ramped** (see below) |
| Outer surface, ends | adiabatic |
| Analysis settings | 3600 s, auto time stepping 1 / 0.5 / 30 s; results stored every 5th substep, thermal flux off (2 GB result file) |
| Run | 126 substeps, 71 min on 4 cores, 12 GB RAM (out-of-core sparse solver) |

## Results are read with DPF, not in Mechanical
On this PC Mechanical closed every time it drew a result contour; its graphics log
(`%TEMP%\ANSYS.tufan.252\graphics.*\errors.dbg`) shows an exception in `Graphics::IScene` at each crash.
The solver itself always finished. The result file is therefore read with Ansys DPF
(`ansys-dpf-core`): `tools/read_thermal_rth.py` and `tools/thermal_3d_vs_1d.py`.

## Imported-load time interpolation
With Tabular Loading = Program Controlled the first run held, over each interval of the table, the
fluid temperature of the **next** row (a step), so the wall cooled early. A 1D run with that stepped
boundary condition reproduced the 3D inner-surface temperature within 0.6 K at all 26 stored times;
1D with linear interpolation differed by up to 14.6 K. With Tabular Loading = **Ramped** the 3D model
interpolates linearly, as intended.

## Check against the 1D model (`tools/thermal_3d_vs_1d.py`)
Plume centre = coldest inner-surface node at t ≈ 275 s, searched below z = −1 m:
x = −2194, y = −161, z = −2654 mm. Nearest CFD point 12 mm away: h = 10 601 W/m²K,
fluid 243.7 °C at t = 0. 1D: same h and fluid history, linear in time, dt = 1 s.

| t [s] | 3D inner [°C] | 1D inner [°C] | 3D at 25 mm [°C] | 1D at 25 mm [°C] |
|---|---|---|---|---|
| 10 | 248.0 | 248.0 | 288.8 | 289.1 |
| 125 | 199.9 | 199.5 | 256.0 | 254.5 |
| 275 | 156.1 | 155.9 | 220.7 | 218.9 |
| 575 | 104.5 | 104.4 | 169.7 | 167.8 |
| 1025 | 72.2 | 72.1 | 127.2 | 125.5 |
| 2225 | 54.5 | 54.5 | 86.5 | 85.3 |
| 3600 | 51.9 | 51.9 | 69.1 | 68.2 |

Maximum |T_3d − T_1d| over all times and depths: **2.33 K**. At depth the 3D wall is up to 2 K
warmer: the base-metal nodes used are up to 27.6 mm off the centre line (cladding and base are meshed
separately), and the 3D mesh has 7 mm layers against 1 mm cells in 1D. Both make the 1D value the
colder, conservative one.

Conclusion: at the plume centre the wall temperature is one-dimensional; the 1D temperature input to
the stress and fracture chain is confirmed by the 3D model.

## Not done
3D stress. The structural system exists in the Workbench project but was not solved
(see README, Limitations).

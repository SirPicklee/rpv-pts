# Baseline assumptions

Values chosen for a generic PWR. They will be updated once the reference paper is chosen; every row will get a source.

| Quantity | Value | Source |
|---|---|---|
| Vessel inner radius R | 2.2 m | assumption |
| Wall thickness t | 215 mm (cladding included) | assumption |
| Stainless cladding | 6 mm | assumption |
| Initial temperature / pressure | 290 °C / 15.5 MPa | assumption |
| Cooldown history | T(t) = 50 + 240·exp(−t/τ) °C, τ = 400 s | assumption (to be updated by Project 12) |
| Pressure during transient | 7.5 MPa constant (above p_sat(290 °C) = 7.44 MPa, so the water stays liquid); then repressurization case | assumption |
| Crack | 5–50 mm, semi-elliptical, axial | assumption |
| RTNDT sweep | 50–150 °C | assumption |

## Material and heat transfer (1D conduction)
| Quantity | Value | Source |
|---|---|---|
| SA-508 base metal k / ρ / cp | 41 W/mK / 7850 kg/m³ / 520 J/kgK | assumption, ~290 °C, constant |
| 308L cladding k / ρ / cp | 18 W/mK / 7900 kg/m³ / 540 J/kgK | assumption, constant |
| Cladding position | inside the 215 mm total (6 mm cladding + 209 mm base metal) | assumption |
| Heat transfer coefficient h | 3000 W/m²K, constant | assumption; from OpenFOAM in week 5 |
| Outer surface | adiabatic | assumption |

## Mechanical (1D thermal stress)
| Quantity | Value | Source |
|---|---|---|
| SA-508 E / ν / α | 200 GPa / 0.3 / 1.3e-5 1/K | assumption, constant; same as hand check |
| 308L cladding E / ν / α | 180 GPa / 0.3 / 1.75e-5 1/K | assumption, constant |
| Stress-free temperature | 290 °C (cladding residual stress neglected) | assumption |
| Pressure during transient | 7.5 MPa, closed ends (end-cap load) | assumption |
| Material behaviour | linear elastic (no plasticity) | assumption; cladding exceeds yield, see README |

## Fracture (1D)
| Quantity | Value | Source |
|---|---|---|
| Crack model | baseline: infinitely long axial surface crack, edge crack in a plate free to bend (conservative). Option `--aspect 6`: semi-elliptical surface crack, length/depth 2c/a = 6, deepest point | assumption |
| Semi-elliptical KI | 2D weight-function KI × Newman–Raju (1981) / 2D ratio for the least-squares linear part of the crack-face stress; exact for uniform and linear stress; f_w = 1 | method |
| KI method | weight function (Glinka & Shen form) fitted to half-plane edge-crack solutions; Tada SENT finite-thickness factor | literature formulas |
| Crack-face loading | uncracked hoop stress + internal pressure (7.5 MPa) on the faces | assumption |
| Crack depth | measured from the cladding surface; tip inside cladding (a < 6 mm) is not assessed | assumption |
| KIc | ASME lower bound, capped at 220 MPa√m (upper shelf) | cap is an assumption |
| Warm prestress | baseline: not credited. Option `--wps`: no initiation while dKI/dt ≤ 0 (conservative WPS rule) | assumption |
| Cladding stress on the crack faces | baseline: elastic. Option `--clad-yield 250`: |σ| capped at 250 MPa in the cladding, without redistribution to the base metal | assumption; 308L yield near 290 °C |
| Wall fluid temperature | baseline (`bulk`): T_b(t) = 50 + 240·exp(−t/400) °C. Option `--fluid plume`: T_b − θ·(T_b − 50), θ = 0.56 from CFD (1 % loop flow, coldest point over three meshes) | T_b is an assumption until Project 12 (LOCA) |
| Heat transfer coefficient in the plume | baseline 3000; CFD plume 9300 W/m²K (docs/mesh_study.md) | CFD |

## PWR geometry (cad/build_geometry.py, CASE = "pwr")
Generic Westinghouse-type 4-loop PWR. All values are assumptions unless noted.

| Quantity | Value |
|---|---|
| Model scope | 360° downcomer, one cold leg with ECC injection, other loops not modelled |
| Vessel inner radius / wall / cladding | 2200 / 215 / 6 mm (same as the 1D model) |
| Downcomer gap (to core barrel) | 250 mm |
| Modelled downcomer | 800 mm above to 4500 mm below the nozzle centreline; outlet at the bottom, lower plenum not modelled |
| Cold leg inner diameter | 698.5 mm (27.5 in); straight pipe, nozzle diffuser not modelled |
| Wall model (Ansys) | Plain cylinders (cladding + base), no nozzle opening. A plain hole without the thick nozzle forging would give an unrealistic stress concentration, and nozzle-corner cracks are a separate assessment. Results within about 1 m of the nozzle are not used; the PTS check is at the plume below it |
| Cold leg length (inlet to vessel inner surface) | 7000 mm |
| ECC line inner diameter | 216 mm (~10 in Sch 140) |
| ECC position | top of the cold leg, 2500 mm from the vessel inner surface, vertical |
| Thermal shield / neutron pads | not modelled |

## PWR mixing test (cases/pwr_mixing, first setup)
| Quantity | Value |
|---|---|
| Solver | OpenFOAM 14 `foamRun`, module `fluid`, gravity −z, p_rgh formulation |
| Fluid | liquid water on the saturated-liquid line (OpenFOAM liquid H2O, or IAPWS tables from tools/make_water_properties.py); temperature-dependent only. Compressed liquid at 7.5–15.5 MPa differs by ≤ 2 % in density, ≤ 5 % in cp |
| Turbulence | RANS k-ω SST, wall functions |
| System pressure | 7.5 MPa (constant/pRef) |
| Loop flow / temperature | 450 kg/s (~10 % of nominal) at 290 °C |
| ECC flow / temperature | 40 kg/s at 50 °C, from t = 0 |
| Walls | adiabatic, no slip (first test) |
| Outlet | bottom of the downcomer, fixed p_rgh |

## Ansys input from CFD (tools/cfd_to_ansys.py)
| Quantity | Value | Source |
|---|---|---|
| Wall map | medium mesh, averaged over iterations 3000–4000 (results/pwr_mesh/medium) | CFD |
| h in the plume (ΔT > 5 K) | local CFD value, clipped to 500–20 000 W/m²K | CFD |
| h outside the plume | 1000 W/m²K | assumption (near-stagnant downcomer) |
| Fluid temperature | T_b(t) − θ(x)·(T_b(t) − 50 °C), θ(x) local from CFD, T_b as in the 1D model | CFD + assumption |
| Thermal-strain reference temperature | 290 °C | as in the 1D model |
| Time interpolation of the table | Ramped (linear between the 16 CFD times) | Program Controlled stepped to the next row, see docs/ansys_thermal.md |
| Mapping | Distance Based Average (fills the nozzle band, where the CFD wall has no points) | method |
| Outer surface and ends | adiabatic | as in the 1D model |

## Hand checks
- Pressure (hoop) stress: σ = pR/t = 15.5 × 2.2 / 0.215 ≈ **159 MPa**
- Thermal stress upper bound: σ = EαΔT/(1−ν) = 200 GPa × 1.3e-5 × 240 / 0.7 ≈ **890 MPa** (sudden, full surface quench; FEA must stay below this)
- KIc (ASME lower bound): KIc = 36.5 + 22.783·exp[0.036·(T − RTNDT)] MPa√m

## Regulatory reference lines (10 CFR 50.61)
- Plates, forgings, axial welds: 270 °F (132 °C)
- Circumferential welds: 300 °F (149 °C)

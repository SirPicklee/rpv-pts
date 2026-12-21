# Baseline assumptions

Values chosen for a generic PWR. They will be updated once the reference paper is chosen; every row will get a source.

| Quantity | Value | Source |
|---|---|---|
| Vessel inner radius R | 2.2 m | assumption |
| Wall thickness t | 215 mm (cladding included) | assumption |
| Stainless cladding | 6 mm | assumption |
| Initial temperature / pressure | 290 °C / 15.5 MPa | assumption |
| Cooldown history | T(t) = 50 + 240·exp(−t/τ) °C, τ = 400 s | assumption (to be updated by Project 12) |
| Pressure during transient | 7 MPa constant; then repressurization case | assumption |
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

## Hand checks
- Pressure (hoop) stress: σ = pR/t = 15.5 × 2.2 / 0.215 ≈ **159 MPa**
- Thermal stress upper bound: σ = EαΔT/(1−ν) = 200 GPa × 1.3e-5 × 240 / 0.7 ≈ **890 MPa** (sudden, full surface quench; FEA must stay below this)
- KIc (ASME lower bound): KIc = 36.5 + 22.783·exp[0.036·(T − RTNDT)] MPa√m

## Regulatory reference lines (10 CFR 50.61)
- Plates, forgings, axial welds: 270 °F (132 °C)
- Circumferential welds: 300 °F (149 °C)

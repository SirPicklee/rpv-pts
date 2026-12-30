# ROCOM PTS benchmark (d10m10) — what the public sources give

Source: IAEA-TECDOC-1908 (2020), `refs/IAEA-TECDOC-1908.pdf`; HZDR facility page.

## Facility
- 1:5 PMMA model of the Siemens Konvoi 4-loop PWR; room temperature, ambient pressure.
- Vessel inner diameter 1000 mm, height ~2400 mm, inlet nozzle ID 150 mm, downcomer width 63 mm (HZDR page).
- Similar to the reactor from the inlet nozzles through the downcomer to the core inlet; includes the
  downcomer widening below the nozzles, the perforated drum in the lower plenum and the core support plate.
- Nominal loop flow 185 m³/h.

## Benchmark test d10m10 (TECDOC Table 1)
| ECC flow | Cold leg flow | Density ratio | Fr (downcomer) |
|---|---|---|---|
| 3.6 m³/h | 18.5 m³/h (10 % of nominal, one loop) | 1 / 1.1 | 0.85 |
- ECC water = glucose solution, 1100 kg/m³, viscosity ~3x water. Tracer measured by wire-mesh sensors.
- Measured quantities: concentration histories in the cold leg (#0602 bottom, #0707 middle),
  upper/lower downcomer (sections 2, 3), core inlet; azimuthal profiles; vertical velocity in the downcomer.

## Derived from Carija et al. 2020 (Nucl. Eng. Technol.), Table 2
- ECC velocity 0.643 m/s at 3.6 m³/h -> ECC pipe inner diameter ≈ 44.5 mm (derived).
- Loop 1 cold-leg velocity 0.291 m/s at 18.5 m³/h -> cold-leg diameter ≈ 150 mm (consistent with nozzle ID).
- ECC density 1096.7 kg/m³; injection starts at 5 s, lasts 10 s (Höhne & Kliem 2022 use 10 s pre-flow + 10 s injection).
- Core support plate: 193 orifices, 20 mm; perforated drum: 410 orifices, 15 mm (Höhne & Kliem 2022).

## Gaps (not in the TECDOC)
- No detailed CAD dimensions (ECC injection pipe, nozzle diffuser, downcomer widening, lower plenum).
- Experimental data only as plots; no tables. Curves must be digitized or requested from HZDR.

## Participant meshes (TECDOC Table 3), for reference
3.7 M (OpenFOAM, LES) to 31 M cells; most RANS runs 5–8 M.

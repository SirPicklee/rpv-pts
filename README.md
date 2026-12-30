# rpv-pts — Pressurized thermal shock in a reactor pressure vessel

> **Main result:** for the assessed transient (ECC injection at 1 % loop flow, cold plume on the
> wall from CFD, 7.5 MPa), an axial semi-elliptical surface crack (2c/a = 6) does not initiate
> while RTNDT ≤ **100.8 °C**. The most limiting depth is a = 17 mm.
> Safe-region map: `results/1d_fracture/h9300_plume0.56_wps_clad250_ar6/safe_region_map.png`.
>
> This is the RTNDT at which a crack initiates for this one transient. It is **not** directly
> comparable with the 10 CFR 50.61 screening limit of 132 °C, which applies to RT_PTS (end-of-life
> fluence, margins) and was derived from probabilistic analyses of many transients.

## Question
When cold emergency coolant rapidly cools the inner surface of a hot, pressurized vessel,
what crack depth starts to grow in irradiated steel?

## Method
1. NX — cold leg, downcomer and vessel wall, written as an NXOpen Python journal (`cad/build_geometry.py`)
2. OpenFOAM 14 — mixing of the ECC plume, wall fluid temperature and heat transfer coefficient (`cases/`)
3. Ansys 2025 R2 — 3D transient wall temperature with the CFD wall map imported (`tools/cfd_to_ansys.py`),
   read with Ansys DPF and compared with the 1D model (`tools/thermal_3d_vs_1d.py`)
4. Python — 1D conduction, thermal stress, KI vs. KIc, sensitivity (`src/`, `tests/`)
5. Result — safe-region map over crack depth × RTNDT (`results/1d_fracture/`)

## Results
| Step (cumulative) | Critical RTNDT [°C] |
|---|---|
| Baseline: h = 3000 W/m²K, bulk fluid, long crack, elastic | 50.1 |
| + h = 9300 W/m²K (CFD) | 42.7 |
| + plume fluid temperature, θ = 0.56 (CFD) | 42.6 |
| + warm prestress | 67.6 |
| + cladding stress capped at 250 MPa | 94.2 |
| + semi-elliptical crack 2c/a = 6 (**final**) | **100.8** |

One-at-a-time from the final case: 2c/a = 2 → 120.1; 2c/a = 10 → 98.0; without WPS → 63.9;
without the cladding cap → 73.5; bulk fluid → 99.2; h = 3000 → 110.9 °C
(`results/1d_fracture/sensitivity.csv`).

## Verification
- 1D conduction: semi-infinite solid analytical solutions (step and convective)
- Thermal stress: zero net hoop and axial force; Timoshenko closed form; Lamé solution for pressure;
  sudden-quench upper bound E·α·ΔT/(1−ν)
- KI: weight function reproduces an independent half-plane solution (cubic stress) within 0.2 %;
  Newman–Raju correction exact for uniform and linear stress
- CFD mesh independence: three mesh levels (0.56 / 0.97 / 1.83 M cells), GCI 0.6 % on the wall heat
  flow (`docs/mesh_study.md`)
- **3D vs 1D wall temperature** at the plume centre (z = −2.65 m), same local CFD boundary condition:
  max difference 2.3 K over the whole wall and 3600 s, 0.4 K at the inner surface
  (`docs/ansys_thermal.md`, `results/ansys/thermal_3d_vs_1d.png`). Lateral conduction at the plume
  centre is negligible, so the 1D wall model is valid there.

## Limitations
- Inputs are assumptions for a generic PWR, not a specific plant (`docs/assumptions.md`).
- The bulk cooldown and pressure histories are assumed until Project 12 (LOCA) is complete.
- Stresses are linear elastic; cladding plasticity is represented only by capping the cladding
  crack-face stress at 250 MPa.
- **No 3D stress analysis.** The 3D model checks the wall temperature only; stresses come from the
  1D axisymmetric model. A local cold plume is restrained by the warm wall around it, so the stress
  at its centre is expected to be close to the 1D value, but this was not computed.
- **Mixing not validated against ROCOM.** The facility geometry needed for the IAEA d10m10 benchmark
  is not public; HZDR was contacted (21.12.2026) without reply (`docs/rocom.md`).
- The CFD plume is pseudo-steady (local time stepping) at a constant loop flow; on the fine mesh it
  shifted 0.7 m sideways (bistable plume), so a conservative envelope h = 9300 W/m²K, θ = 0.56 is used.
- The Ansys wall has no nozzle opening; results within about 1 m of the nozzle are not used.

## Running
```bash
python -m venv .venv
.venv\Scripts\activate          # Linux/WSL: source .venv/bin/activate
pip install -r requirements.txt
python -m pytest
python cases/1d_conduction/run.py
python cases/1d_thermal_stress/run.py
python cases/1d_fracture/run.py                       # baseline
python cases/1d_fracture/run.py --h 9300 --fluid plume --wps --clad-yield 250 --aspect 6   # final
python cases/1d_fracture/sensitivity.py
```

CFD (Ubuntu/WSL, OpenFOAM 14): `cases/pwr_mixing/Allmesh`, `cases/pwr_plume/Allrun`,
`cases/pwr_mesh/run_study.sh` (overnight runs). Ansys input and check:
```bash
python tools/cfd_to_ansys.py                         # -> results/ansys/cfd_wall_map.csv
pip install ansys-dpf-core                           # needs a local Ansys 2025 R2
python tools/read_thermal_rth.py   <path to file.rth>
python tools/thermal_3d_vs_1d.py   <path to file.rth>
```
The Ansys Workbench project (`cad/ansys/pts_wall.wbpj`) and its result files are not in the repo;
`docs/ansys_thermal.md` lists every setting needed to rebuild it.

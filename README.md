# rpv-pts — Pressurized thermal shock in a reactor pressure vessel

> **Main result:** _(safe-region map goes here in week 7)_

## Question
When cold emergency coolant rapidly cools the inner surface of a hot, pressurized vessel,
what crack depth starts to grow in irradiated steel?

## Method
1. NX — cold leg, downcomer and vessel wall (`cad/`)
2. OpenFOAM — mixing, wall temperature and heat transfer coefficient (`cases/`)
3. Ansys — through-wall temperature and stress
4. Python — stress intensity factor KI vs. fracture toughness KIc (`src/`, `tests/`)
5. Result — safe-region map over crack depth × RTNDT (`results/`)

## Verification
- 1D conduction: semi-infinite solid analytical solutions (step and convective)
- Thermal stress: zero net force through the thickness
- Mixing: ROCOM (IAEA benchmark) — validates mixing only, not wall heat transfer
- Mesh independence: three mesh levels

## Limitations
- Inputs are assumptions for a generic PWR, not a specific plant (`docs/assumptions.md`).
- The pressure history is assumed until Project 12 (LOCA) is complete.

## Running
```bash
python -m venv .venv
.venv\Scripts\activate          # Linux/WSL: source .venv/bin/activate
pip install -r requirements.txt
python -m pytest
python cases/1d_conduction/run.py
```

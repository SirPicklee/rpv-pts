"""Sensitivity of the critical RTNDT to the main assumptions (week 7).

Run from the repo root:  python cases/1d_fracture/sensitivity.py
Steps are cumulative, from the original assumptions to the CFD-informed case,
followed by one-at-a-time removals from the final case.
Output: results/1d_fracture/sensitivity.csv, sensitivity.png
"""
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from rpv_pts.pts1d import Scenario, assess, base_metal_min  # noqa: E402

CLAD_YIELD = 250.0   # MPa, ASSUMPTION (docs/assumptions.md)
base = Scenario(name="1 baseline (h 3000, bulk fluid)")
final = Scenario(name="final", h=9300.0, fluid="plume", wps=True, clad_yield=CLAD_YIELD, aspect=6.0)
STEPS = [
    base,
    base.with_(name="2 + h 9300 (CFD)", h=9300.0),
    base.with_(name="3 + plume fluid, theta 0.56 (CFD)", h=9300.0, fluid="plume"),
    base.with_(name="4 + warm prestress", h=9300.0, fluid="plume", wps=True),
    final.with_(name="5 + cladding yield 250 MPa", aspect=None),
    final.with_(name="6 + semi-elliptical, 2c/a = 6 (final)"),
    final.with_(name="final with 2c/a = 2", aspect=2.0),
    final.with_(name="final with 2c/a = 10", aspect=10.0),
    final.with_(name="final with infinitely long crack", aspect=None),
    final.with_(name="final without WPS", wps=False),
    final.with_(name="final without cladding cap", clad_yield=None),
    final.with_(name="final with bulk fluid", fluid="bulk"),
    final.with_(name="final with h 3000", h=3000.0),
]
DEPTHS = np.arange(6, 51, 1) / 1000.0       # tip in the base metal


def fmt(v):
    return "  none" if v == np.inf else (" all" if v == -np.inf else f"{v:6.1f}")


rows = []
print(f"{'scenario':38s} {'a=10':>6s} {'a=20':>6s} {'a=30':>6s} {'a=50':>6s} {'min':>6s} at  sigma_base")
for sc in STEPS:
    t0 = time.time()
    r = assess(sc, DEPTHS)
    pick = [float(r.rt_crit[np.argmin(np.abs(r.depths - a / 1000))]) for a in (10, 20, 30, 50)]
    mn, at = base_metal_min(r)
    rows.append((sc.name, *pick, mn, at * 1000, r.hoop_base_max))
    print(f"{sc.name:38s} " + " ".join(fmt(v) for v in pick) + f" {fmt(mn)} {at*1000:3.0f}  {r.hoop_base_max:6.1f}"
          f"   ({time.time() - t0:.0f} s)")

out = ROOT / "results" / "1d_fracture"
out.mkdir(parents=True, exist_ok=True)
with open(out / "sensitivity.csv", "w") as f:
    f.write("scenario,rt_a10,rt_a20,rt_a30,rt_a50,rt_min,a_min_mm,hoop_base_max_MPa\n")
    for r in rows:
        f.write(",".join([f'"{r[0]}"'] + [f"{v:.2f}" for v in r[1:]]) + "\n")

fig, ax = plt.subplots(figsize=(9.5, 6.2))
names = [r[0] for r in rows][::-1]
vals = [r[5] if np.isfinite(r[5]) else 200.0 for r in rows][::-1]
ax.barh(names, vals, color=["0.6" if n.startswith("final ") else "C0" for n in names])
for y, v in enumerate(vals):
    ax.text(v + 2, y, f"{v:.0f} °C" if v < 200 else "no initiation", va="center", fontsize=8)
for val, ls, lab in ((132, ":", "132 °C"), (149, "-.", "149 °C")):
    ax.axvline(val, color="k", ls=ls, lw=1, label=f"10 CFR 50.61 screening {lab}")
ax.set_xlim(0, 230)
ax.set_xlabel("Lowest critical RTNDT over crack depths 6-50 mm [°C]  (higher = safer)")
ax.set_title("Sensitivity of the critical RTNDT\nblue: cumulative steps, grey: one change from the final case", fontsize=10)
ax.legend(fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig(out / "sensitivity.png", dpi=150)
print(f"Output: {out / 'sensitivity.csv'}, sensitivity.png")

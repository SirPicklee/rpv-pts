"""Safe-region map (1D): crack depth x RTNDT, for one scenario.

Run from the repo root, e.g.
    python cases/1d_fracture/run.py                                  # baseline (original assumptions)
    python cases/1d_fracture/run.py --h 9300 --fluid plume --wps --clad-yield 250
Options (docs/assumptions.md):
    --h H              heat transfer coefficient [W/m2K] (baseline 3000; CFD plume 9300)
    --fluid bulk|plume wall fluid temperature: bulk cooldown, or CFD plume (theta below the bulk)
    --theta THETA      plume mixing factor (default 0.56, CFD at 1 % loop flow)
    --wps              warm prestress: no initiation while KI decreases
    --clad-yield SY    cap the cladding stress at SY [MPa]
    --aspect AR        semi-elliptical crack with length/depth 2c/a = AR (default: infinitely long)
Output: results/1d_fracture/<scenario>/
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from rpv_pts.fracture import kic_asme  # noqa: E402
from rpv_pts.pts1d import T_CLAD, Scenario, assess, base_metal_min  # noqa: E402

RTNDT = np.arange(0, 201, 2.0)              # °C
SCREENING = {"Plates, forgings, axial welds (132 °C)": 132.0,
             "Circumferential welds (149 °C)": 149.0}


def scenario_from_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h", type=float, default=3000.0)
    ap.add_argument("--fluid", choices=("bulk", "plume"), default="bulk")
    ap.add_argument("--theta", type=float, default=0.56)
    ap.add_argument("--wps", action="store_true")
    ap.add_argument("--clad-yield", type=float, default=None)
    ap.add_argument("--aspect", type=float, default=None)
    a = ap.parse_args(argv)
    parts = []
    if a.h != 3000.0:
        parts.append(f"h{a.h:.0f}")
    if a.fluid == "plume":
        parts.append(f"plume{a.theta:g}")
    if a.wps:
        parts.append("wps")
    if a.clad_yield is not None:
        parts.append(f"clad{a.clad_yield:.0f}")
    if a.aspect is not None:
        parts.append(f"ar{a.aspect:g}")
    name = "_".join(parts) or "baseline"
    return Scenario(name=name, h=a.h, fluid=a.fluid, theta=a.theta, wps=a.wps, clad_yield=a.clad_yield,
                    aspect=a.aspect)


def plot(res, out):
    mm = res.depths * 1000
    ratio = res.ratio_map(RTNDT)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 4.8))
    for a_mm in (10, 20, 30, 50):
        i = int(np.argmin(np.abs(mm - a_mm)))
        a1.plot(res.T_tip[i], res.KI[i], label=f"KI, a = {a_mm} mm")
    Tg = np.linspace(0, 300, 301)
    for rt, y in ((50, 0.93), (100, 0.86), (150, 0.79)):
        a1.plot(Tg, kic_asme(Tg, rt), "k--", lw=0.8)
        a1.text(0.98, y, f"KIc, RTNDT = {rt} °C (dashed, left to right)" if rt == 50 else f"RTNDT = {rt} °C",
                transform=a1.transAxes, ha="right", fontsize=7, color="0.3")
    a1.set_xlim(300, 40)
    a1.set_ylim(0, 240)
    a1.set_xlabel("Crack-tip temperature [°C]  (time runs to the right)")
    a1.set_ylabel("K [MPa√m]")
    a1.set_title("KI along the transient vs. KIc")
    a1.legend(fontsize=8, loc="upper left")

    cf = a2.pcolormesh(mm, RTNDT, ratio.T, cmap="RdYlGn_r", vmin=0, vmax=2, shading="auto")
    a2.contour(mm, RTNDT, ratio.T, levels=[1.0], colors="k", linewidths=1.5)
    a2.axvspan(mm[0] - 0.5, T_CLAD * 1000, color="0.85", zorder=3)
    for (label, val), ls in zip(SCREENING.items(), (":", "-.")):
        a2.axhline(val, color="0.1", ls=ls, lw=1.2, label=label)
    fig.colorbar(cf, ax=a2, label="max KI / KIc")
    a2.set_xlabel("Crack depth a [mm]  (grey: tip in cladding, not assessed)")
    a2.set_ylabel("RTNDT [°C]")
    a2.set_title("Safe region: below the black line no initiation")
    a2.legend(fontsize=7, loc="upper right", framealpha=0.9)
    fig.suptitle(f"Scenario: {res.scenario.name}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "safe_region_map.png", dpi=150)
    plt.close(fig)


def main(argv=None):
    sc = scenario_from_args(argv)
    res = assess(sc)
    out = ROOT / "results" / "1d_fracture" / sc.name
    out.mkdir(parents=True, exist_ok=True)
    plot(res, out)
    mm = res.depths * 1000
    np.savetxt(out / "critical_rtndt.csv", np.column_stack([mm, res.rt_crit, res.KI.max(axis=1)]),
               delimiter=",", header="a_mm,RTNDT_crit_C,KI_max_MPa_sqrt_m", comments="")
    print(f"Scenario {sc.name}: h = {sc.h:.0f} W/m2K, fluid = {sc.fluid}"
          + (f" (theta {sc.theta:g})" if sc.fluid == "plume" else "")
          + f", WPS = {'on' if sc.wps else 'off'}, cladding cap = {sc.clad_yield or 'none'}"
          + f", crack = {'2c/a = %g' % sc.aspect if sc.aspect else 'infinitely long'}")
    print(f"Max hoop stress: base metal {res.hoop_base_max:.1f} MPa, cladding {res.hoop_clad_max:.1f} MPa")
    print(" a [mm]   KI_max [MPa√m]   RTNDT_crit [°C]")
    for a_mm in (10, 20, 30, 40, 50):
        i = int(np.argmin(np.abs(mm - a_mm)))
        print(f"{a_mm:6d}   {res.KI[i].max():14.1f}   {res.rt_crit[i]:15.1f}")
    rt, a = base_metal_min(res)
    print(f"Most critical depth (tip in base metal): a = {a*1000:.0f} mm, RTNDT_crit = {rt:.1f} °C")
    print(f"Output: {out}")
    return res


if __name__ == "__main__":
    main()

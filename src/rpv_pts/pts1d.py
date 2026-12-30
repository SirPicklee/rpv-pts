"""1D PTS assessment chain: wall temperature -> stress -> KI vs KIc.

One `Scenario` holds every option, so the same chain gives the baseline and
the CFD-informed and sensitivity cases (docs/assumptions.md).

Fluid temperature at the wall:
    bulk   T_b(t) = T_ecc + (T0 - T_ecc) exp(-t / tau)    (original assumption)
    plume  T_b(t) - theta (T_b(t) - T_ecc)                (CFD: cold ECC plume on the wall,
                                                            theta = 0.56 at 1 % loop flow)
Crack: infinitely long (2D weight function, Tada finite thickness) or
semi-elliptical with aspect 2c/a (Newman-Raju correction of the 2D result).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Optional

import numpy as np

from .conduction import SA508, SS308, Layer, solve_wall
from .fracture import (cap_cladding_stress, critical_rtndt, ki_edge_crack, ki_semielliptical,
                       kic_asme, loading_mask, tip_temperature)
from .stress import wall_stress

R_INNER, T_WALL, T_CLAD = 2.2, 0.215, 0.006
N_CLAD, N_BASE = 24, 209
T0 = 290.0


@dataclass(frozen=True)
class Scenario:
    name: str = "baseline"
    h: float = 3000.0                 # W/m2/K
    fluid: str = "bulk"               # "bulk" or "plume"
    theta: float = 0.56               # plume mixing factor (fluid = "plume")
    t_ecc: float = 50.0               # °C
    tau: float = 400.0                # s, bulk cooldown time constant
    wps: bool = False                 # warm-prestress rule
    clad_yield: Optional[float] = None  # MPa; None = elastic cladding
    aspect: Optional[float] = None    # crack length / depth 2c/a; None = infinitely long crack
    p: float = 7.5e6                  # Pa
    t_end: float = 3600.0             # s
    dt: float = 1.0                   # s

    def with_(self, **kw):
        return replace(self, **kw)


def bulk_temperature(t, sc: Scenario):
    return sc.t_ecc + (T0 - sc.t_ecc) * math.exp(-t / sc.tau)


def wall_fluid_temperature(t, sc: Scenario):
    tb = bulk_temperature(t, sc)
    if sc.fluid == "bulk":
        return tb
    if sc.fluid == "plume":
        return tb - sc.theta * (tb - sc.t_ecc)
    raise ValueError(f"unknown fluid model {sc.fluid!r}")


@dataclass
class Assessment:
    scenario: Scenario
    t: np.ndarray
    depths: np.ndarray                # m
    KI: np.ndarray                    # (n_a, nt) MPa sqrt(m)
    T_tip: np.ndarray                 # (n_a, nt) °C
    rt_crit: np.ndarray               # (n_a,) °C
    hoop_base_max: float              # MPa, just below the cladding
    hoop_clad_max: float              # MPa, cladding surface (after the cap, if any)
    extras: dict = field(default_factory=dict)

    def ratio_map(self, rtndt):
        """max over time of KI/KIc for each depth and RTNDT (respecting WPS)."""
        out = np.empty((self.depths.size, len(rtndt)))
        for i in range(self.depths.size):
            use = loading_mask(self.KI[i]) if self.scenario.wps else np.ones(self.t.size, bool)
            for j, rt in enumerate(rtndt):
                r = self.KI[i] / kic_asme(self.T_tip[i], rt)
                out[i, j] = np.max(r[use]) if use.any() else 0.0
        return out


def assess(sc: Scenario, depths=np.arange(5, 51, 1) / 1000.0) -> Assessment:
    layers = [Layer(T_CLAD, SS308, N_CLAD), Layer(T_WALL - T_CLAD, SA508, N_BASE)]
    th = solve_wall(layers, T0, lambda t: wall_fluid_temperature(t, sc), sc.h, sc.t_end, sc.dt,
                    R_inner=R_INNER, theta=0.5)
    st = wall_stress(layers, R_INNER, th.T, T_ref=T0, p=sc.p, ends="closed")
    sig = st.sigma_t
    if sc.clad_yield is not None:
        sig = cap_cladding_stress(st.x, sig, T_CLAD, sc.clad_yield)
    depths = np.asarray(depths, float)
    if sc.aspect is None:
        KI = np.array([ki_edge_crack(st.x, sig, a, W=T_WALL, extra_face_stress=sc.p / 1e6) for a in depths])
    else:
        KI = np.array([ki_semielliptical(st.x, sig, a, T_WALL, sc.aspect, extra_face_stress=sc.p / 1e6)
                       for a in depths])
    Tt = np.array([tip_temperature(th.x, th.T, a) for a in depths])
    rt = np.array([critical_rtndt(KI[i], Tt[i], wps=sc.wps) for i in range(depths.size)])
    return Assessment(sc, th.t, depths, KI, Tt, rt,
                      hoop_base_max=float(sig[:, N_CLAD].max()),
                      hoop_clad_max=float(sig[:, 0].max()),
                      extras={"T_surface": th.T_surface,
                              "T_fluid": np.array([wall_fluid_temperature(x, sc) for x in th.t])})


def base_metal_min(a: Assessment):
    """Lowest critical RTNDT over depths with the tip in the base metal."""
    m = a.depths >= T_CLAD
    return float(np.min(a.rt_crit[m])), float(a.depths[m][np.argmin(a.rt_crit[m])])

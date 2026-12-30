import math

import numpy as np
import pytest

from rpv_pts.fracture import cap_cladding_stress, critical_rtndt, loading_mask
from rpv_pts.pts1d import Scenario, assess, wall_fluid_temperature

FAST = dict(t_end=2400.0, dt=10.0)
DEPTHS = np.array([0.01, 0.02, 0.03])


def test_plume_temperature_formula():
    sc = Scenario(fluid="plume", theta=0.56, t_ecc=50.0)
    assert wall_fluid_temperature(0.0, sc) == pytest.approx(290 - 0.56 * 240)
    assert wall_fluid_temperature(1e6, sc) == pytest.approx(50.0)
    assert wall_fluid_temperature(0.0, sc.with_(fluid="bulk")) == pytest.approx(290.0)


def test_wps_skips_unloading():
    t = np.linspace(0, 1, 201)
    KI = 100 * np.sin(math.pi * t)            # rises, then falls
    T = 200 - 150 * t                         # tip cools all the time
    no_wps = critical_rtndt(KI, T)
    wps = critical_rtndt(KI, T, wps=True)
    assert wps > no_wps                       # the cold, unloading part no longer counts
    assert critical_rtndt(KI[::-1][100:], T[100:], wps=True) == math.inf   # unloading only
    assert loading_mask(KI)[:90].all() and not loading_mask(KI)[110:].any()


def test_cladding_cap_only_inside_cladding():
    x = np.array([0.001, 0.004, 0.007, 0.05])
    sig = np.array([[700.0, -600.0, 450.0, 100.0]])
    c = cap_cladding_stress(x, sig, 0.006, 250.0)
    assert np.allclose(c, [[250.0, -250.0, 450.0, 100.0]])


def test_options_move_rtndt_in_the_expected_direction():
    base = assess(Scenario(**FAST), DEPTHS)
    hi_h = assess(Scenario(h=9300.0, **FAST), DEPTHS)
    capped = assess(Scenario(clad_yield=250.0, **FAST), DEPTHS)
    wps = assess(Scenario(wps=True, **FAST), DEPTHS)
    assert np.all(hi_h.KI.max(axis=1) > base.KI.max(axis=1))          # faster cooling, more stress
    assert np.all(capped.KI.max(axis=1) < base.KI.max(axis=1))        # less load on the crack faces
    assert np.all(wps.rt_crit >= base.rt_crit - 1e-9)                 # WPS can only help
    assert capped.hoop_clad_max <= 250.0 + 1e-9

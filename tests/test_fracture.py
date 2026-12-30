import math

import numpy as np
import pytest

from rpv_pts.conduction import SA508, SS308, Layer, solve_wall
from rpv_pts.fracture import (HALF_PLANE_F, critical_rtndt, finite_width_factor,
                              ki_edge_crack, kic_asme, sent_factor, tip_temperature)
from rpv_pts.stress import wall_stress

A, L = 2.2, 0.215
x_fine = np.linspace(0.0, 0.1, 20001)


def test_cubic_stress_independent_check():
    # Weight function was fitted to n = 0, 1, 2 only; n = 3 must still match 0.4404.
    a = 0.02
    K = ki_edge_crack(x_fine, (x_fine / a) ** 3 * 100.0, a)
    assert K / (100.0 * math.sqrt(math.pi * a)) == pytest.approx(HALF_PLANE_F[3], rel=2e-3)


@pytest.mark.parametrize("n", [0, 1, 2])
def test_fitted_cases_reproduced(n):
    a = 0.02
    K = ki_edge_crack(x_fine, (x_fine / a) ** n * 100.0, a)
    assert K / (100.0 * math.sqrt(math.pi * a)) == pytest.approx(HALF_PLANE_F[n], rel=1e-4)


def test_finite_width_uniform_matches_tada():
    a = 0.05
    K = ki_edge_crack(x_fine, np.full_like(x_fine, 100.0), a, W=L)
    assert K == pytest.approx(100.0 * math.sqrt(math.pi * a) * sent_factor(a / L), rel=1e-6)
    assert finite_width_factor(1e-9) == pytest.approx(1.0, abs=1e-3)


def test_pressure_on_crack_faces_adds_linearly():
    a, sig = 0.03, 50.0 + 200.0 * np.exp(-x_fine / 0.02)
    K1 = ki_edge_crack(x_fine, sig, a, W=L)
    K2 = ki_edge_crack(x_fine, sig, a, W=L, extra_face_stress=7.0)
    K3 = ki_edge_crack(x_fine, np.full_like(x_fine, 7.0), a, W=L)
    assert K2 == pytest.approx(K1 + K3, rel=1e-12)


def test_kic_curve():
    assert kic_asme(100.0, 100.0) == pytest.approx(36.5 + 22.783)
    assert kic_asme(400.0, 50.0) == 220.0
    assert kic_asme(400.0, 50.0, cap=None) > 220.0


def test_critical_rtndt_is_the_boundary():
    layers = [Layer(0.006, SS308, 24), Layer(L - 0.006, SA508, 209)]
    Tf = lambda t: 50.0 + 240.0 * math.exp(-t / 400.0)
    th = solve_wall(layers, 290.0, Tf, 3000.0, t_end=3600.0, dt=5.0, R_inner=A, theta=0.5)
    s = wall_stress(layers, A, th.T, T_ref=290.0, p=7e6, ends="closed")
    a = 0.02
    KI = ki_edge_crack(s.x, s.sigma_t, a, W=L, extra_face_stress=7.0)
    Tt = tip_temperature(th.x, th.T, a)
    rt = critical_rtndt(KI, Tt)
    assert np.isfinite(rt)
    assert np.max(KI / kic_asme(Tt, rt + 0.01)) >= 1.0
    assert np.max(KI / kic_asme(Tt, rt - 0.01)) < 1.0


# --- semi-elliptical crack ----------------------------------------------------
from rpv_pts.fracture import newman_raju_deepest, ki_semielliptical  # noqa: E402


def test_newman_raju_limits():
    a = 1e-4
    k0, _ = newman_raju_deepest(a, 0.215, 1.0)                   # semicircle, very shallow
    assert k0 / math.sqrt(math.pi * a) == pytest.approx(0.6625, rel=2e-3)   # ~0.66 (Raju-Newman)
    k0, k1 = newman_raju_deepest(a, 0.215, 1e-6)                 # very long and shallow
    assert k0 / math.sqrt(math.pi * a) == pytest.approx(HALF_PLANE_F[0], rel=1e-2)
    assert k1 / k0 == pytest.approx(HALF_PLANE_F[1] / HALF_PLANE_F[0], rel=1e-2)   # independent check


def test_semielliptical_exact_for_uniform_and_linear():
    a, t = 0.03, 0.215
    k0, k1 = newman_raju_deepest(a, t, 1 / 3)
    K = ki_semielliptical(x_fine, np.full_like(x_fine, 100.0), a, t, aspect=6)
    assert K == pytest.approx(100.0 * k0, rel=1e-6)
    K = ki_semielliptical(x_fine, 100.0 + 50.0 * x_fine / a, a, t, aspect=6)
    assert K == pytest.approx(100.0 * k0 + 50.0 * k1, rel=1e-6)


def test_semielliptical_below_long_crack_for_thermal_profile():
    a, t = 0.02, 0.215
    sig = 50.0 + 400.0 * np.exp(-x_fine / 0.02)                   # steep surface stress
    K_long = ki_edge_crack(x_fine, sig, a, W=t)
    K6 = ki_semielliptical(x_fine, sig, a, t, aspect=6)
    K2 = ki_semielliptical(x_fine, sig, a, t, aspect=2)
    assert K2 < K6 < K_long

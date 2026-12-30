import math

import numpy as np

from rpv_pts.conduction import SA508, SS308, Layer, solve_wall
from rpv_pts.stress import lame_closed, thermal_free_ends, wall_stress

A, L = 2.2, 0.215            # inner radius, wall thickness [m]
T0, TF = 290.0, 50.0
P = 15.5e6                   # Pa


def plain_wall(n=430):
    return [Layer(L, SA508, n)]


def clad_wall():
    return [Layer(0.006, SS308, 24), Layer(L - 0.006, SA508, 209)]


def pts_history():
    Tf = lambda t: 50.0 + 240.0 * math.exp(-t / 400.0)
    return solve_wall(clad_wall(), T0, Tf, 3000.0, t_end=3600.0, dt=5.0, R_inner=A, theta=0.5)


def test_uniform_temperature_gives_no_stress():
    s = wall_stress(plain_wall(100), A, np.full(100, 150.0), T_ref=T0, ends="free")
    for sig in (s.sigma_r, s.sigma_t, s.sigma_z):
        assert np.max(np.abs(sig)) < 1e-6


def test_pressure_matches_lame():
    s = wall_stress(plain_wall(), A, np.full(430, T0), T_ref=T0, p=P, ends="closed")
    sr, st, sz = (v / 1e6 for v in lame_closed(s.r, A, A + L, P))
    assert np.max(np.abs(s.sigma_t - st)) / np.max(st) < 1e-4
    assert np.max(np.abs(s.sigma_z - sz)) / np.max(sz) < 1e-4
    assert np.max(np.abs(s.sigma_r - sr)) / P * 1e6 < 1e-3


def test_mean_hoop_stress_equals_hand_check():
    # sum(sigma_t dr) = p a  ->  mean hoop = p R / t = 158.6 MPa
    layers = plain_wall()
    s = wall_stress(layers, A, np.full(430, T0), T_ref=T0, p=P)
    dr = L / 430
    assert abs(np.sum(s.sigma_t) * dr / L - P * A / L / 1e6) < 1e-6


def test_thermal_stress_matches_closed_form():
    layers = plain_wall()
    res = solve_wall(layers, T0, TF, 3000.0, t_end=600.0, dt=1.0, R_inner=A, theta=0.5)
    s = wall_stress(layers, A, res.T[-1], T_ref=T0, ends="free")
    sr, st, sz = thermal_free_ends(layers, A, res.T[-1], T0)
    scale = np.max(np.abs(st))
    for num, ref in ((s.sigma_r, sr), (s.sigma_t, st), (s.sigma_z, sz)):
        assert np.max(np.abs(num - ref)) / scale < 5e-3


def test_thermal_stress_is_self_equilibrated_with_cladding():
    # Thermal load alone: zero net hoop force and zero net axial force at every time.
    layers = clad_wall()
    res = pts_history()
    s = wall_stress(layers, A, res.T, T_ref=T0, p=0.0, ends="free")
    dr = np.concatenate([np.full(24, 0.006 / 24), np.full(209, (L - 0.006) / 209)])
    hoop_force = s.sigma_t @ dr
    axial_force = s.sigma_z @ (s.r * dr)
    assert np.max(np.abs(hoop_force)) / (np.max(np.abs(s.sigma_t)) * L) < 1e-9
    assert np.max(np.abs(axial_force)) / (np.max(np.abs(s.sigma_z)) * A * L) < 1e-9


def test_sudden_quench_approaches_but_stays_below_upper_bound():
    # Surface cooled instantly by 240 °C: sigma -> E*cte*dT/(1-nu) = 891 MPa at the surface.
    bound = SA508.E * SA508.cte * (T0 - TF) / (1 - SA508.nu) / 1e6
    layers = plain_wall(1075)                      # 0.2 mm cells
    res = solve_wall(layers, T0, TF, None, t_end=2.0, dt=0.01, R_inner=A)
    s = wall_stress(layers, A, res.T, T_ref=T0, ends="free")
    assert np.max(s.sigma_t) <= bound and np.max(s.sigma_z) <= bound
    assert s.sigma_t[-1, 0] > 0.95 * bound

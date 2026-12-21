import math

import numpy as np

from rpv_pts.conduction import (SA508, SS308, Layer, semi_infinite_convective,
                                semi_infinite_dirichlet, solve_wall)

L = 0.215          # wall thickness [m]
T0, TF = 290.0, 50.0


def plain_wall(n=430):
    return [Layer(L, SA508, n)]


def test_dirichlet_matches_semi_infinite():
    t = 100.0
    res = solve_wall(plain_wall(), T0, TF, None, t_end=t, dt=0.05)
    Ta = semi_infinite_dirichlet(res.x, t, T0, TF, SA508.alpha)
    assert np.max(np.abs(res.T[-1] - Ta)) < 0.5   # 0.2 % of ΔT = 240 °C


def test_convective_matches_semi_infinite():
    # at t = 100 s heat has not reached the outer surface: the wall acts as semi-infinite
    t, h = 100.0, 3000.0
    res = solve_wall(plain_wall(), T0, TF, h, t_end=t, dt=0.05, theta=0.5)
    Ta = semi_infinite_convective(res.x, t, T0, TF, h, SA508.k, SA508.alpha)
    assert np.max(np.abs(res.T[-1] - Ta)) < 0.05
    Ts_a = semi_infinite_convective([0.0], t, T0, TF, h, SA508.k, SA508.alpha)[0]
    assert abs(res.T_surface[-1] - Ts_a) < 0.05


def test_energy_balance_cylinder_with_cladding():
    layers = [Layer(0.006, SS308, 24), Layer(L - 0.006, SA508, 200)]
    Tf = lambda t: 50.0 + 240.0 * math.exp(-t / 400.0)
    res = solve_wall(layers, T0, Tf, 3000.0, t_end=1800.0, dt=1.0, R_inner=2.2, theta=0.5)
    rel = np.max(np.abs(res.energy_in - res.energy_stored)) / np.max(np.abs(res.energy_stored))
    assert rel < 1e-9


def test_large_radius_cylinder_equals_plane():
    a = solve_wall(plain_wall(200), T0, TF, 3000.0, t_end=300.0, dt=1.0)
    b = solve_wall(plain_wall(200), T0, TF, 3000.0, t_end=300.0, dt=1.0, R_inner=1e6)
    assert np.max(np.abs(a.T[-1] - b.T[-1])) < 1e-3


def test_long_time_reaches_fluid_temperature():
    res = solve_wall(plain_wall(100), T0, TF, None, t_end=1e5, dt=100.0)
    assert np.max(np.abs(res.T[-1] - TF)) < 0.01


def test_grid_convergence_second_order():
    # artificially thick (0.5 m) wall keeps the outer surface out of the comparison
    t, h, Lt = 100.0, 3000.0, 0.5
    errs = []
    for n in (50, 100, 200):
        res = solve_wall([Layer(Lt, SA508, n)], T0, TF, h, t_end=t, dt=0.01, theta=0.5)
        Ta = semi_infinite_convective(res.x, t, T0, TF, h, SA508.k, SA508.alpha)
        errs.append(np.max(np.abs(res.T[-1] - Ta)))
    order = math.log2(errs[0] / errs[1]), math.log2(errs[1] / errs[2])
    assert all(o > 1.7 for o in order), (errs, order)

"""1D transient heat conduction through a reactor vessel wall (plane or cylinder).

Finite-volume discretisation with the theta method (theta=1 backward Euler,
theta=0.5 Crank-Nicolson).
Inner surface: given fluid temperature + heat transfer coefficient h (h=None sets
the surface temperature equal to the fluid temperature). Outer surface: adiabatic.
Multiple layers (e.g. stainless cladding + base metal) are supported.
All energies and fluxes are per unit inner-surface area.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, Optional, Sequence, Union

import numpy as np

FluidTemp = Union[float, Callable[[float], float]]


@dataclass(frozen=True)
class Material:
    """Constant-property material.

    k [W/m/K], rho [kg/m3], cp [J/kg/K], E [Pa], nu [-], cte [1/K]
    (cte = coefficient of thermal expansion).
    """
    name: str
    k: float
    rho: float
    cp: float
    E: Optional[float] = None
    nu: Optional[float] = None
    cte: Optional[float] = None

    @property
    def alpha(self) -> float:
        return self.k / (self.rho * self.cp)


# ASSUMPTION: approximate values near 290 °C. Sources to be added once the
# reference paper is chosen (see docs/assumptions.md).
SA508 = Material("SA-508 low-alloy steel", k=41.0, rho=7850.0, cp=520.0,
                 E=200e9, nu=0.3, cte=1.3e-5)
SS308 = Material("308L stainless cladding", k=18.0, rho=7900.0, cp=540.0,
                 E=180e9, nu=0.3, cte=1.75e-5)


@dataclass(frozen=True)
class Layer:
    thickness: float   # m
    material: Material
    n_cells: int


@dataclass
class Result:
    x: np.ndarray              # cell centres, depth from inner surface [m]
    faces: np.ndarray          # cell faces [m]
    t: np.ndarray              # output times [s]
    T: np.ndarray              # (len(t), n) temperature [°C]
    T_surface: np.ndarray      # inner-surface temperature [°C]
    q_inner: np.ndarray        # heat flux into the wall at the inner surface [W/m2] (negative when cooling)
    energy_in: np.ndarray      # energy entered since t=0 [J/m2]
    energy_stored: np.ndarray  # change in stored energy [J/m2]


def _as_callable(T_fluid: FluidTemp) -> Callable[[float], float]:
    if callable(T_fluid):
        return T_fluid
    value = float(T_fluid)
    return lambda t: value


def solve_wall(
    layers: Sequence[Layer],
    T_initial: Union[float, np.ndarray],
    T_fluid: FluidTemp,
    h: Union[float, None],
    t_end: float,
    dt: float,
    R_inner: Union[float, None] = None,
    theta: float = 1.0,
    save_every: int = 1,
) -> Result:
    """Solve the wall temperature history.

    R_inner=None gives a plane wall; a number gives a cylinder with that inner radius [m].
    """
    dx = np.concatenate([np.full(l.n_cells, l.thickness / l.n_cells) for l in layers])
    k = np.concatenate([np.full(l.n_cells, l.material.k) for l in layers])
    rhocp = np.concatenate([np.full(l.n_cells, l.material.rho * l.material.cp) for l in layers])
    n = dx.size
    faces = np.concatenate([[0.0], np.cumsum(dx)])
    x = 0.5 * (faces[:-1] + faces[1:])

    if R_inner is None:
        wf, wc = np.ones(n + 1), np.ones(n)
    else:
        wf, wc = (R_inner + faces) / R_inner, (R_inner + x) / R_inner

    C = rhocp * dx * wc                                              # heat capacity [J/m2/K]
    G = wf[1:-1] / (dx[:-1] / (2 * k[:-1]) + dx[1:] / (2 * k[1:]))  # interior face conductance
    R_half = dx[0] / (2 * k[0])
    G0 = wf[0] / (R_half + (0.0 if h is None else 1.0 / h))

    K = np.zeros((n, n))
    idx = np.arange(n - 1)
    K[idx, idx] += G
    K[idx + 1, idx + 1] += G
    K[idx, idx + 1] -= G
    K[idx + 1, idx] -= G
    K[0, 0] += G0

    A = np.diag(C / dt) + theta * K
    B = np.diag(C / dt) - (1.0 - theta) * K
    A_inv = np.linalg.inv(A)

    Tf = _as_callable(T_fluid)
    T = np.full(n, float(T_initial)) if np.isscalar(T_initial) else np.asarray(T_initial, float).copy()
    T_init = T.copy()

    n_steps = int(round(t_end / dt))
    t_list, T_list, Ts_list, q_list, Ein_list, Est_list = [], [], [], [], [], []
    E_in = 0.0

    def record(t_now: float) -> None:
        tf = Tf(t_now)
        q = G0 * (tf - T[0]) / wf[0]
        Ts = tf if h is None else T[0] + q * R_half
        t_list.append(t_now)
        T_list.append(T.copy())
        Ts_list.append(Ts)
        q_list.append(q)
        Ein_list.append(E_in)
        Est_list.append(float(np.sum(C * (T - T_init))))

    record(0.0)
    for step in range(1, n_steps + 1):
        t_old, t_new = (step - 1) * dt, step * dt
        tf_old, tf_new = Tf(t_old), Tf(t_new)
        T_old0 = T[0]
        rhs = B @ T
        rhs[0] += G0 * (theta * tf_new + (1.0 - theta) * tf_old)
        T = A_inv @ rhs
        E_in += dt * G0 * (theta * (tf_new - T[0]) + (1.0 - theta) * (tf_old - T_old0))
        if step % save_every == 0 or step == n_steps:
            record(t_new)

    return Result(x, faces, np.array(t_list), np.array(T_list), np.array(Ts_list),
                  np.array(q_list), np.array(Ein_list), np.array(Est_list))


# --- Analytical solutions (semi-infinite solid) ------------------------------

def semi_infinite_dirichlet(x, t, T_i, T_s, alpha):
    """Surface temperature changes suddenly to T_s at t=0."""
    x = np.asarray(x, float)
    eta = x / (2.0 * math.sqrt(alpha * t))
    erfc = np.vectorize(math.erfc)
    return T_i + (T_s - T_i) * erfc(eta)


def semi_infinite_convective(x, t, T_i, T_inf, h, k, alpha):
    """Surface convection with coefficient h to a fluid at T_inf (Carslaw & Jaeger)."""
    x = np.asarray(x, float)
    s = math.sqrt(alpha * t)
    out = np.empty_like(x)
    for j, xj in enumerate(x):
        eta = xj / (2.0 * s)
        b = eta + h * s / k
        a = h * xj / k + (h * s / k) ** 2
        second = math.exp(a + math.log(math.erfc(b))) if math.erfc(b) > 0 else 0.0
        out[j] = math.erfc(eta) - second
    return T_i + (T_inf - T_i) * out

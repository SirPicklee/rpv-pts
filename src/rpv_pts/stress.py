"""1D elastic stress in a thick-walled cylinder (axisymmetric, generalized plane strain).

Linear finite elements in r; unknowns are the nodal radial displacements and
one uniform axial strain eps_z. Elements are the conduction cells, so the
temperature is constant within each element. One-point (mid-element)
quadrature is used, which makes the global equilibrium checks exact:
    sum(sigma_theta * dr)  = p * a          (hoop force per unit length)
    sum(sigma_z * r * dr)  = F_z            (axial force per radian)
Loads: thermal strain cte*(T - T_ref), inner pressure p, and an axial end
force that is either zero ("free") or the end-cap load p*pi*a^2 ("closed").
Stresses are returned in MPa at the element centres.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

from .conduction import Layer


@dataclass
class StressResult:
    x: np.ndarray        # depth from inner surface at element centres [m]
    r: np.ndarray        # radius at element centres [m]
    sigma_r: np.ndarray  # radial stress [MPa]
    sigma_t: np.ndarray  # hoop stress [MPa]
    sigma_z: np.ndarray  # axial stress [MPa]
    eps_z: np.ndarray    # uniform axial strain [-]


def wall_stress(
    layers: Sequence[Layer],
    R_inner: float,
    T: np.ndarray,
    T_ref: float,
    p: float = 0.0,
    ends: str = "closed",
) -> StressResult:
    """Stresses for one temperature profile (n,) or a history (nt, n).

    T are cell temperatures [°C] (e.g. Result.T from solve_wall), p is the
    inner pressure [Pa], ends is "closed" or "free".
    """
    if ends not in ("closed", "free"):
        raise ValueError("ends must be 'closed' or 'free'")
    dx = np.concatenate([np.full(l.n_cells, l.thickness / l.n_cells) for l in layers])
    mats = [l.material for l in layers for _ in range(l.n_cells)]
    n = dx.size
    rn = R_inner + np.concatenate([[0.0], np.cumsum(dx)])     # node radii
    rc = 0.5 * (rn[:-1] + rn[1:])                             # element centres
    a, b = rn[0], rn[-1]

    D = np.empty((n, 3, 3))
    cte = np.empty(n)
    for e, m in enumerate(mats):
        if m.E is None or m.nu is None or m.cte is None:
            raise ValueError(f"{m.name}: E, nu and cte are required for stress")
        lam = m.E * m.nu / ((1 + m.nu) * (1 - 2 * m.nu))
        mu = m.E / (2 * (1 + m.nu))
        D[e] = lam * np.ones((3, 3)) + 2 * mu * np.eye(3)
        cte[e] = m.cte

    ndof = n + 2                 # n+1 radial displacements, then eps_z
    iz = n + 1
    K = np.zeros((ndof, ndof))
    Bs = np.zeros((n, 3, ndof))  # strain-displacement matrices at element centres
    for e in range(n):
        L = dx[e]
        B = np.zeros((3, ndof))
        B[0, e], B[0, e + 1] = -1.0 / L, 1.0 / L            # eps_r
        B[1, e], B[1, e + 1] = 0.5 / rc[e], 0.5 / rc[e]     # eps_theta = u/r
        B[2, iz] = 1.0                                       # eps_z
        Bs[e] = B
        K += B.T @ D[e] @ B * rc[e] * L

    T2 = np.atleast_2d(np.asarray(T, float))
    eps_th = cte[None, :] * (T2 - T_ref)                     # (nt, n)

    F = np.zeros((ndof, T2.shape[0]))
    for e in range(n):
        load = Bs[e].T @ D[e] @ np.ones(3) * rc[e] * dx[e]   # thermal load per unit eps_th
        F += load[:, None] * eps_th[:, e][None, :]
    F[0] += p * a                                            # inner pressure
    if ends == "closed":
        F[iz] += p * a**2 / 2                                # end-cap force per radian

    U = np.linalg.solve(K, F)                                # (ndof, nt)

    eps = np.einsum("eij,jt->tei", Bs, U)                    # (nt, n, 3)
    eps_mech = eps - eps_th[:, :, None]
    sig = np.einsum("eij,tej->tei", D, eps_mech) / 1e6       # MPa

    squeeze = np.ndim(T) == 1
    pick = (lambda v: v[0]) if squeeze else (lambda v: v)
    return StressResult(rc - a, rc, pick(sig[..., 0]), pick(sig[..., 1]),
                        pick(sig[..., 2]), pick(U[iz]))


# --- Analytical solutions ----------------------------------------------------

def lame_closed(r, a, b, p):
    """Lamé thick cylinder under inner pressure p, closed ends. Returns (sr, st, sz) in p units."""
    r = np.asarray(r, float)
    c = p * a**2 / (b**2 - a**2)
    return c * (1 - b**2 / r**2), c * (1 + b**2 / r**2), np.full_like(r, c)


def thermal_free_ends(layers, R_inner, T, T_ref):
    """Closed-form thermal stress (single material, free ends; Timoshenko & Goodier).

    T is constant in each cell, so the integrals are exact. Returns (sr, st, sz) in MPa
    at the cell centres.
    """
    m = layers[0].material
    if any(l.material != m for l in layers):
        raise ValueError("closed form is for a single material")
    dx = np.concatenate([np.full(l.n_cells, l.thickness / l.n_cells) for l in layers])
    rn = R_inner + np.concatenate([[0.0], np.cumsum(dx)])
    rc = 0.5 * (rn[:-1] + rn[1:])
    a, b = rn[0], rn[-1]
    dT = np.asarray(T, float) - T_ref
    cell_int = dT * (rn[1:]**2 - rn[:-1]**2) / 2
    I_face = np.concatenate([[0.0], np.cumsum(cell_int)])
    I_c = I_face[:-1] + dT * (rc**2 - rn[:-1]**2) / 2      # ∫_a^r dT r dr at centres
    I_b = I_face[-1]
    k = m.E * m.cte / (1 - m.nu) / 1e6
    sr = k / rc**2 * ((rc**2 - a**2) / (b**2 - a**2) * I_b - I_c)
    st = k / rc**2 * ((rc**2 + a**2) / (b**2 - a**2) * I_b + I_c - dT * rc**2)
    sz = k * (2 * I_b / (b**2 - a**2) - dT)
    return sr, st, sz

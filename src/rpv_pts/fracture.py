"""Stress intensity factor KI and fracture toughness KIc for a surface crack.

Crack model (ASSUMPTION, conservative): infinitely long axial surface crack
from the inner (cladding) surface, treated as an edge crack in a plate of
thickness W free to bend. The stress acting on the crack faces is the
uncracked hoop-stress profile (plus, optionally, the internal pressure).

KI is computed with a weight function (Glinka & Shen form):
    m(x, a) = 2 / sqrt(2*pi*(a - x)) * [1 + M1*s + M2*s^2 + M3*s^3],  s = sqrt(1 - x/a)
M1..M3 are fitted to the half-plane edge-crack solutions for crack-face stress
(x/a)^n, n = 0, 1, 2 (K / (sigma0*sqrt(pi*a)) = 1.1215, 0.6820, 0.5245); the
n = 3 value (0.4404) is then an independent check (see tests).
Finite thickness: multiplied by F_SENT(a/W) / 1.1215, where F_SENT is Tada's
single-edge-notch tension solution (free bending).

KIc: ASME Section XI lower-bound curve, KIc = 36.5 + 22.783*exp[0.036*(T - RTNDT)]
MPa*sqrt(m) (T, RTNDT in °C), capped at an upper-shelf value (ASSUMPTION 220).
"""
from __future__ import annotations

import math

import numpy as np

# Half-plane edge crack, crack-face stress sigma0*(x/a)^n: K/(sigma0*sqrt(pi*a))
HALF_PLANE_F = (1.1215, 0.6820, 0.5245, 0.4404)
KIC_A, KIC_B, KIC_C = 36.5, 22.783, 0.036
KIC_CAP = 220.0  # MPa*sqrt(m), ASSUMPTION

_S, _W = np.polynomial.legendre.leggauss(64)
_S, _W = 0.5 * (_S + 1.0), 0.5 * _W
_C = 4.0 / (math.pi * math.sqrt(2.0))


def _fit_M():
    A = np.array([[_C * np.sum(_W * (1 - _S**2) ** n * _S**k) for k in (1, 2, 3)] for n in range(3)])
    b = np.array([HALF_PLANE_F[n] - _C * np.sum(_W * (1 - _S**2) ** n) for n in range(3)])
    return np.linalg.solve(A, b)


M1, M2, M3 = _fit_M()
_POLY = 1.0 + M1 * _S + M2 * _S**2 + M3 * _S**3


def sent_factor(alpha: float) -> float:
    """Tada: single-edge-notch tension, K = sigma*sqrt(pi*a)*F, alpha = a/W (< 0.6)."""
    if alpha <= 0:
        return HALF_PLANE_F[0]
    h = math.pi * alpha / 2
    return math.sqrt(math.tan(h) / h) * (0.752 + 2.02 * alpha + 0.37 * (1 - math.sin(h)) ** 3) / math.cos(h)


def finite_width_factor(alpha: float) -> float:
    return sent_factor(alpha) / HALF_PLANE_F[0]


def ki_edge_crack(x, sigma, a, W=None, extra_face_stress=0.0):
    """KI [MPa*sqrt(m)] for crack depth a [m].

    x: depths of the stress points [m], sigma: stress [MPa] with shape (n,) or (nt, n).
    W: wall thickness for the finite-thickness factor (None = half-plane).
    extra_face_stress: uniform stress added on the crack faces [MPa] (e.g. pressure).
    """
    xq = a * (1.0 - _S**2)
    sig = np.atleast_2d(np.asarray(sigma, float))
    sq = np.vstack([np.interp(xq, x, row) for row in sig]) + extra_face_stress
    K = _C * math.sqrt(math.pi * a) * (sq * _POLY) @ _W
    if W is not None:
        K = K * finite_width_factor(a / W)
    return K[0] if np.ndim(sigma) == 1 else K


def kic_asme(T, RTNDT, cap=KIC_CAP):
    """ASME lower-bound KIc [MPa*sqrt(m)], T and RTNDT in °C."""
    k = KIC_A + KIC_B * np.exp(KIC_C * (np.asarray(T, float) - RTNDT))
    return np.minimum(k, cap) if cap is not None else k


def loading_mask(KI):
    """True where KI is increasing (dKI/dt > 0). Used for the warm-prestress rule."""
    KI = np.asarray(KI, float)
    return np.gradient(KI) > 0


def critical_rtndt(KI, T_tip, cap=KIC_CAP, wps=False):
    """Lowest RTNDT [°C] at which KI(t) >= KIc(T_tip(t)) at some time.

    wps=True applies the (conservative) warm-prestress rule: initiation is only
    possible while KI is increasing, so times with dKI/dt <= 0 are skipped.
    Returns -inf if KI reaches the upper shelf cap (initiation for any RTNDT)
    and +inf if KI never exceeds the lower-shelf value 36.5 (no initiation).
    """
    KI, T_tip = np.asarray(KI, float), np.asarray(T_tip, float)
    use = loading_mask(KI) if wps else np.ones(KI.shape, bool)
    if cap is not None and np.any((KI >= cap) & use):
        return -math.inf
    ok = (KI > KIC_A) & use
    if not np.any(ok):
        return math.inf
    rt = T_tip[ok] - np.log((KI[ok] - KIC_A) / KIC_B) / KIC_C
    return float(np.min(rt))


def tip_temperature(x, T, a):
    """Temperature at depth a, interpolated from cell values. T: (n,) or (nt, n)."""
    T2 = np.atleast_2d(np.asarray(T, float))
    out = np.array([np.interp(a, x, row) for row in T2])
    return out[0] if np.ndim(T) == 1 else out


def cap_cladding_stress(x, sigma, t_clad, yield_stress):
    """Elastic-perfectly-plastic cap on the cladding stress [MPa] (|sigma| <= yield).

    Simplification: the stress is clipped where x < t_clad; the load the
    cladding cannot carry is not redistributed to the base metal.
    """
    sig = np.array(sigma, float, copy=True)
    inside = np.asarray(x) < t_clad
    sig[..., inside] = np.clip(sig[..., inside], -yield_stress, yield_stress)
    return sig


# --- Semi-elliptical surface crack (deepest point) ------------------------------

def newman_raju_deepest(a, t, a_over_c):
    """Newman & Raju (1981), surface crack in a plate, deepest point (phi = 90°).

    Returns (k0, k1): KI per unit stress [MPa sqrt(m) per MPa] for crack-face
    stress sigma0 (uniform) and sigma0 * x/a (linear). k1 follows from the
    bending solution, sigma_b (1 - 2x/t) = sigma_b - (2a/t) sigma_b (x/a).
    Width correction f_w = 1 (the vessel circumference is very wide).
    Valid for 0 < a/c <= 1 and a/t < 0.8.
    """
    ac, at = float(a_over_c), a / t
    if not (0 < ac <= 1 and at < 0.8):
        raise ValueError(f"Newman-Raju needs 0 < a/c <= 1, a/t < 0.8 (a/c = {ac}, a/t = {at:.3f})")
    Q = 1 + 1.464 * ac**1.65
    M1 = 1.13 - 0.09 * ac
    M2 = -0.54 + 0.89 / (0.2 + ac)
    M3 = 0.5 - 1 / (0.65 + ac) + 14 * (1 - ac) ** 24
    F = M1 + M2 * at**2 + M3 * at**4
    G21 = -1.22 - 0.12 * ac
    G22 = 0.55 - 1.05 * ac**0.75 + 0.47 * ac**1.5
    k0 = math.sqrt(math.pi * a / Q) * F
    k1 = k0 * (-G21 - G22 * at) / 2
    return k0, k1


def _linear_fit(x, sigma, a, n=64):
    """Least-squares fit sigma(x) ~ A + B x/a over 0 <= x <= a. sigma: (nt, n)."""
    xs = np.linspace(0.0, a, n)
    S = np.vstack([np.interp(xs, x, row) for row in np.atleast_2d(sigma)])
    X = np.vstack([np.ones(n), xs / a]).T
    coef, *_ = np.linalg.lstsq(X, S.T, rcond=None)
    return coef[0], coef[1]


def ki_semielliptical(x, sigma, a, t, aspect, extra_face_stress=0.0):
    """KI [MPa sqrt(m)] at the deepest point of a semi-elliptical surface crack.

    aspect = 2c/a (crack length over depth, e.g. 6). Method:
        KI = KI_2D(sigma) * KI_NR(linear part) / KI_2D(linear part)
    KI_2D is the half-plane weight function (exact for any profile in 2D);
    the ratio carries the 3D shape and finite-thickness effect from
    Newman-Raju for the linear part of the profile. Exact for uniform and
    linear profiles.
    """
    sig = np.atleast_2d(np.asarray(sigma, float)) + extra_face_stress
    k2d = ki_edge_crack(x, sig, a)                                    # half-plane, (nt,)
    A, B = _linear_fit(x, sig, a)
    k0, k1 = newman_raju_deepest(a, t, 2.0 / aspect)
    s = math.sqrt(math.pi * a)
    lin_nr = A * k0 + B * k1
    lin_2d = s * (HALF_PLANE_F[0] * A + HALF_PLANE_F[1] * B)
    uniform_ratio = k0 / (s * HALF_PLANE_F[0])
    ok = np.abs(lin_2d) > 1e-6 * np.maximum(np.abs(k2d), 1e-12)
    ratio = np.where(ok, lin_nr / np.where(ok, lin_2d, 1.0), uniform_ratio)
    K = k2d * ratio
    return K[0] if np.ndim(sigma) == 1 else K

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .shape_models import sphere_form_factor

HARD_SPHERE_ID = "hard_sphere_sq"
STICKY_SPHERE_ID = "sticky_hard_sphere_sq"
SQUARE_WELL_ID = "square_well_sq"
SCREENED_CHARGE_ID = "screened_charge_rpa_sq"
HARD_SPHERE_DISPLAY = "Hard-Sphere Structure Factor"
STICKY_SPHERE_DISPLAY = "Sticky-Hard-Sphere Structure Factor"
SQUARE_WELL_DISPLAY = "Square-Well Structure Factor"
SCREENED_CHARGE_DISPLAY = "Screened-Charge Reference-RPA"


@dataclass(frozen=True)
class InteractionParameters:
    radius_nm: float = 10.0
    volume_fraction: float = 0.10
    stickiness: float = 0.20
    perturbation: float = 0.05
    well_depth_kbt: float = 0.50
    well_width_ratio: float = 1.20
    charge_e: float = 5.0
    screening_length_nm: float = 5.0
    temperature_k: float = 298.15
    dielectric_relative: float = 78.3
    scale_cm1: float = 1.0
    background_cm1: float = 0.0
    radius_polydispersity: float = 0.0


MAX_RADIUS_POLYDISPERSITY = 0.5


def _validate_common(p: InteractionParameters) -> None:
    if p.radius_nm <= 0:
        raise ValueError("Effective interaction radius must be positive.")
    if not 0.0 <= p.volume_fraction < 0.60:
        raise ValueError("Volume fraction must satisfy 0 <= value < 0.60.")
    if p.scale_cm1 < 0:
        raise ValueError("Model scale cannot be negative.")
    if not 0.0 <= p.radius_polydispersity <= MAX_RADIUS_POLYDISPERSITY:
        raise ValueError(
            f"Radius polydispersity must satisfy 0 <= value <= {MAX_RADIUS_POLYDISPERSITY}."
        )


def polydisperse_sphere_form_factor(
    q_a_inv: np.ndarray, radius_nm: float, relative_width: float, nodes: int = 61
) -> np.ndarray:
    """Volume-squared weighted sphere form factor for a Schulz radius distribution.

    ``relative_width`` is the standard deviation divided by the mean radius. The result
    keeps the normalisation P(0) = 1, so ``relative_width = 0`` reproduces the
    monodisperse form factor exactly.
    """
    q = np.asarray(q_a_inv, dtype=float)
    if relative_width <= 1.0e-6:
        return sphere_form_factor(q, np.array([radius_nm * 10.0]))[:, 0]
    z = 1.0 / relative_width**2 - 1.0
    lo = max(radius_nm * (1.0 - 5.0 * relative_width), radius_nm * 1.0e-3)
    hi = radius_nm * (1.0 + 6.0 * relative_width)
    r = np.linspace(lo, hi, nodes)
    x = r / radius_nm
    # Schulz number distribution with mean radius_nm and relative width relative_width.
    log_pdf = z * np.log(x) - (z + 1.0) * x
    log_w = log_pdf + 6.0 * np.log(r)  # V(r)^2 weighting for the scattered intensity
    w = np.exp(log_w - log_w.max())
    w /= w.sum()
    form = sphere_form_factor(q, r * 10.0)
    return form @ w


def hard_sphere_sq(
    q_a_inv: np.ndarray, radius_nm: float, volume_fraction: float
) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    if radius_nm <= 0 or not 0.0 <= volume_fraction < 0.60:
        raise ValueError("Hard-sphere inputs are outside the qualified domain.")
    if volume_fraction <= 1.0e-14:
        return np.ones_like(q)
    x = 2.0 * q * (radius_nm * 10.0)
    phi = float(volume_fraction)
    d = 1.0 / (1.0 - phi) ** 2
    a = ((1.0 + 2.0 * phi) * d) ** 2
    b = -6.0 * phi * ((1.0 + 0.5 * phi) * d) ** 2
    g = 0.5 * phi * a
    out = np.empty_like(x)
    tiny = np.abs(x) < 5.0e-6
    out[tiny] = 1.0 / a
    small = (~tiny) & (np.abs(x) < 0.05)
    xs = x[small]
    ff = (
        8.0 * a
        + 6.0 * b
        + 4.0 * g
        + (-0.8 * a - b / 1.5 - 0.5 * g + (a / 35.0 + 0.0125 * b + 0.02 * g) * xs**2)
        * xs**2
    )
    out[small] = 1.0 / (1.0 + phi * ff)
    reg = ~(tiny | small)
    xr = x[reg]
    s = np.sin(xr)
    c = np.cos(xr)
    ff = (
        (
            g
            * ((4.0 * xr**2 - 24.0) * xr * s - (xr**4 - 12.0 * xr**2 + 24.0) * c + 24.0)
            / xr**2
            + b * (2.0 * xr * s - (xr**2 - 2.0) * c - 2.0)
        )
        / xr
        + a * (s - xr * c)
    ) / xr
    out[reg] = 1.0 / (1.0 + 24.0 * phi * ff / xr**2)
    if np.any(~np.isfinite(out)) or np.any(out <= 0):
        raise ValueError("Hard-sphere calculation left the qualified positive domain.")
    return out


def sticky_hard_sphere_sq(q_a_inv: np.ndarray, p: InteractionParameters) -> np.ndarray:
    _validate_common(p)
    if p.volume_fraction <= 1.0e-14:
        return np.ones_like(np.asarray(q_a_inv, dtype=float))
    if not 0.01 <= p.perturbation <= 0.10 or p.stickiness <= 0:
        raise ValueError(
            "Sticky-sphere perturbation or stickiness is outside the qualified domain."
        )
    one = 1.0 - p.perturbation
    eta = p.volume_fraction / one**3
    if eta >= 0.60:
        raise ValueError("Perturbed packing fraction is outside the qualified domain.")
    aa = 2.0 * p.radius_nm / one
    em = 1.0 - eta
    qa = eta / 6.0
    qb = p.stickiness + eta / em
    qc = (1.0 + eta / 2.0) / em**2
    radic = qb**2 - 2.0 * qa * qc
    if radic < 0:
        raise ValueError("Sticky-sphere quadratic has no real physical root.")
    lam = (qb - math.sqrt(radic)) / qa
    mu = lam * eta * em
    if mu > 1.0 + 2.0 * eta:
        raise ValueError("Sticky-sphere root violates the physical branch constraint.")
    alpha = (1.0 + 2.0 * eta - mu) / em**2
    beta = (mu - 3.0 * eta) / (2.0 * em**2)
    k = np.asarray(q_a_inv, dtype=float) * 10.0 * aa
    ks = np.where(np.abs(k) < 1.0e-5, 1.0e-5, k)
    s = np.sin(ks)
    c = np.cos(ks)
    aq1 = ((s - ks * c) * alpha) / ks**3
    aq2 = beta * (1.0 - c) / ks**2
    aq3 = lam * s / (12.0 * ks)
    aq = 1.0 + 12.0 * eta * (aq1 + aq2 - aq3)
    bq1 = alpha * (0.5 / ks - s / ks**2 + (1.0 - c) / ks**3)
    bq2 = beta * (1.0 / ks - s / ks**2)
    bq3 = (lam / 12.0) * (1.0 - c) / ks
    bq = 12.0 * eta * (bq1 + bq2 - bq3)
    out = 1.0 / (aq**2 + bq**2)
    if np.any(~np.isfinite(out)) or np.any(out <= 0):
        raise ValueError(
            "Sticky-sphere calculation left the qualified positive domain."
        )
    return out


def square_well_sq(q_a_inv: np.ndarray, p: InteractionParameters) -> np.ndarray:
    _validate_common(p)
    if p.volume_fraction <= 1.0e-14:
        return np.ones_like(np.asarray(q_a_inv, dtype=float))
    if (
        not 0 < p.volume_fraction < 0.08
        or not 0 <= p.well_depth_kbt < 1.5
        or not 1.0 < p.well_width_ratio <= 1.50
    ):
        raise ValueError(
            "Square-well inputs are outside the qualified low-density domain."
        )
    eta = p.volume_fraction
    em = 1.0 - eta
    alpha = ((1.0 + 2.0 * eta) ** 2 + eta**3 * (eta - 4.0)) / em**4
    beta = -(eta / 3.0) * (18.0 + 20.0 * eta - 12.0 * eta**2 + eta**4) / em**4
    gamma = 0.5 * eta * ((1.0 + 2.0 * eta) ** 2 + eta**3 * (eta - 4.0)) / em**4
    sk = np.asarray(q_a_inv, dtype=float) * 10.0 * (2.0 * p.radius_nm)
    x = np.where(np.abs(sk) < 2.0e-3, 2.0e-3, sk)
    s, c = np.sin(x), np.cos(x)
    lam = p.well_width_ratio
    sl, cl = np.sin(lam * x), np.cos(lam * x)
    t1 = alpha * x**3 * (s - x * c)
    t2 = beta * x**2 * 2.0 * (x * s - (0.5 * x**2 - 1.0) * c - 1.0)
    t3 = gamma * ((4.0 * x**3 - 24.0 * x) * s - (x**4 - 12.0 * x**2 + 24.0) * c + 24.0)
    t4 = -p.well_depth_kbt * x**3 * (sl + x * (c - lam * cl) - s)
    ck = -24.0 * eta * (t1 + t2 + t3 + t4) / x**6
    out = 1.0 / (1.0 - ck)
    if np.any(~np.isfinite(out)) or np.any(out <= 0):
        raise ValueError("Square-well calculation left the qualified positive domain.")
    return out


def _bjerrum_nm(temperature_k: float, dielectric_relative: float) -> float:
    if temperature_k <= 0 or dielectric_relative <= 1:
        raise ValueError(
            "Temperature and relative dielectric constant must be physical."
        )
    e = 1.602176634e-19
    eps0 = 8.8541878128e-12
    kb = 1.380649e-23
    return (
        e**2 / (4.0 * math.pi * eps0 * dielectric_relative * kb * temperature_k) * 1.0e9
    )


def screened_charge_sq(q_a_inv: np.ndarray, p: InteractionParameters) -> np.ndarray:
    _validate_common(p)
    if p.charge_e < 0 or p.screening_length_nm <= 0:
        raise ValueError(
            "Charge magnitude must be non-negative and screening length positive."
        )
    hs = hard_sphere_sq(q_a_inv, p.radius_nm, p.volume_fraction)
    if p.volume_fraction <= 1.0e-14 or p.charge_e == 0:
        return hs
    kappa = 1.0 / p.screening_length_nm
    if 2.0 * p.radius_nm * kappa > 50.0:
        raise ValueError("Screening ratio is outside the numerically qualified domain.")
    rho = 3.0 * p.volume_fraction / (4.0 * math.pi * p.radius_nm**3)
    lb = _bjerrum_nm(p.temperature_k, p.dielectric_relative)
    coupling = (
        p.charge_e**2
        * lb
        * math.exp(2.0 * p.radius_nm * kappa)
        / (1.0 + p.radius_nm * kappa) ** 2
    )
    q_nm_inv = np.asarray(q_a_inv, dtype=float) * 10.0
    repulsion = rho * 4.0 * math.pi * coupling / (q_nm_inv**2 + kappa**2)
    out = 1.0 / (1.0 / hs + repulsion)
    if np.any(~np.isfinite(out)) or np.any(out <= 0):
        raise ValueError(
            "Screened-charge calculation left the qualified positive domain."
        )
    return out


def structure_factor(
    q_a_inv: np.ndarray, model_id: str, p: InteractionParameters
) -> np.ndarray:
    if model_id == HARD_SPHERE_ID:
        return hard_sphere_sq(q_a_inv, p.radius_nm, p.volume_fraction)
    if model_id == STICKY_SPHERE_ID:
        return sticky_hard_sphere_sq(q_a_inv, p)
    if model_id == SQUARE_WELL_ID:
        return square_well_sq(q_a_inv, p)
    if model_id == SCREENED_CHARGE_ID:
        return screened_charge_sq(q_a_inv, p)
    raise ValueError(f"Unknown interaction model: {model_id}")


def coupled_intensity(
    q_a_inv: np.ndarray, model_id: str, p: InteractionParameters
) -> tuple[np.ndarray, dict[str, object]]:
    _validate_common(p)
    q = np.asarray(q_a_inv, dtype=float)
    form = polydisperse_sphere_form_factor(q, p.radius_nm, p.radius_polydispersity)
    sq = structure_factor(q, model_id, p)
    total = p.scale_cm1 * form * sq + p.background_cm1
    peak_index = int(np.argmax(sq)) if sq.size else 0
    peak_q = float(q[peak_index]) if q.size else float("nan")
    compressibility = float(structure_factor(np.array([1.0e-10]), model_id, p)[0])
    spacing_nm = (
        (4.0 * math.pi * p.radius_nm**3 / max(3.0 * p.volume_fraction, 1.0e-30))
        ** (1.0 / 3.0)
        if p.volume_fraction > 0
        else float("inf")
    )
    return total, {
        "form_factor": form,
        "structure_factor": sq,
        "interaction_peak_q_a_inv": peak_q,
        "compressibility_limit": compressibility,
        "effective_spacing_nm": spacing_nm,
        "coupling_convention": (
            "I(q) = scale * P(q) * S(q) + background; P(q) is the sealed homogeneous-sphere form factor and is not renormalized."
            if p.radius_polydispersity <= 1.0e-6
            else "I(q) = scale * <P(q)> * S(q) + background; <P(q)> is the V^2-weighted Schulz-averaged sphere form factor "
            f"(relative width {p.radius_polydispersity:.3g}, P(0) = 1) and S(q) is evaluated at the mean radius "
            "(monodisperse-structure-factor approximation)."
        ),
    }


def interaction_warnings(
    q_a_inv: np.ndarray, model_id: str, p: InteractionParameters
) -> list[str]:
    q = np.asarray(q_a_inv, dtype=float)
    warnings: list[str] = []
    if q.size and q.min() * p.radius_nm * 10.0 > 0.5:
        warnings.append(
            "The measured Q range does not constrain the compressibility/low-Q interaction limit."
        )
    if q.size and q.max() * p.radius_nm * 10.0 < 5.0:
        warnings.append(
            "The measured Q range does not establish the high-Q approach of the structure factor to unity."
        )
    if p.volume_fraction < 0.01:
        warnings.append(
            "Interaction parameters are weakly identifiable because the fitted volume fraction is near the dilute limit."
        )
    if model_id == SQUARE_WELL_ID:
        warnings.append(
            "The square-well expression is validity-restricted to low volume fraction and shallow attraction."
        )
    if model_id == SCREENED_CHARGE_ID:
        warnings.append(
            "The screened-charge reference-RPA model is not Hayter-MSA; charge and screening can be strongly correlated over restricted Q windows."
        )
    return warnings


COMPATIBILITY_MATRIX = {
    "ra_pdsp": (HARD_SPHERE_ID, STICKY_SPHERE_ID, SQUARE_WELL_ID, SCREENED_CHARGE_ID),
    "pdsp": (HARD_SPHERE_ID, STICKY_SPHERE_ID, SQUARE_WELL_ID, SCREENED_CHARGE_ID),
    "polydisperse_spheroid": (HARD_SPHERE_ID, STICKY_SPHERE_ID, SCREENED_CHARGE_ID),
    "polydisperse_cylinder": (HARD_SPHERE_ID, STICKY_SPHERE_ID, SCREENED_CHARGE_ID),
    "polydisperse_triaxial_ellipsoid": (HARD_SPHERE_ID, SCREENED_CHARGE_ID),
    "finite_shale_pore": (),
    "core_shell_sphere": (HARD_SPHERE_ID, STICKY_SPHERE_ID, SCREENED_CHARGE_ID),
    "core_shell_spheroid": (HARD_SPHERE_ID, SCREENED_CHARGE_ID),
    "core_shell_cylinder": (HARD_SPHERE_ID, SCREENED_CHARGE_ID),
}


def compatible_interactions(model_id: str) -> tuple[str, ...]:
    return COMPATIBILITY_MATRIX.get(model_id, ())

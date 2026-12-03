from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

MASS_FRACTAL_ID = "mass_fractal"
MASS_FRACTAL_DISPLAY = "Mass Fractal"
COMBINED_FRACTAL_ID = "combined_mass_surface_fractal"
COMBINED_FRACTAL_DISPLAY = "Combined Mass-Surface Fractal"


@dataclass(frozen=True)
class MassFractalParameters:
    mass_dimension: float = 2.2
    primary_unit_nm: float = 1.0
    correlation_length_nm: float = 50.0
    amplitude_cm1: float = 1.0
    background_cm1: float = 0.0


@dataclass(frozen=True)
class CombinedFractalParameters:
    mass_dimension: float = 2.2
    surface_dimension: float = 2.5
    primary_unit_rg_nm: float = 1.0
    aggregate_rg_nm: float = 50.0
    amplitude_cm1: float = 1.0
    background_cm1: float = 0.0


def _sphere_amplitude(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    result = np.empty_like(x)
    small = np.abs(x) < 1e-4
    xs = x[small]
    result[small] = 1 - xs * xs / 10 + xs**4 / 280 - xs**6 / 15120
    xl = x[~small]
    result[~small] = 3 * (np.sin(xl) - xl * np.cos(xl)) / xl**3
    return result


def _validate_mass(p: MassFractalParameters) -> None:
    if not 1.0 < p.mass_dimension < 3.0:
        raise ValueError("Mass-fractal dimension must satisfy 1 < Dm < 3.")
    if (
        not np.isfinite(p.primary_unit_nm)
        or not np.isfinite(p.correlation_length_nm)
        or p.primary_unit_nm <= 0
        or p.correlation_length_nm <= p.primary_unit_nm
    ):
        raise ValueError("Require 0 < primary-unit size < correlation length.")
    if (
        p.amplitude_cm1 < 0
        or not np.isfinite(p.amplitude_cm1)
        or not np.isfinite(p.background_cm1)
    ):
        raise ValueError("Amplitude must be non-negative and intensities finite.")


def mass_fractal_intensity(q_a_inv: np.ndarray, p: MassFractalParameters) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    if np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be finite and non-negative.")
    _validate_mass(p)
    r = 10 * p.primary_unit_nm
    xi = 10 * p.correlation_length_nm
    dm = p.mass_dimension
    order = dm - 1.0
    form = _sphere_amplitude(q * r) ** 2
    corr = np.empty_like(q)
    zero = q == 0
    pos = ~zero
    corr[zero] = math.gamma(order) * order * xi**dm
    qp = q[pos]
    corr[pos] = (
        math.gamma(order)
        * xi**order
        * (1 + (qp * xi) ** 2) ** (-0.5 * order)
        * np.sin(order * np.arctan(qp * xi))
        / qp
    )
    corr0 = math.gamma(order) * order * xi**dm
    return p.amplitude_cm1 * form * np.maximum(corr, 0) / corr0 + p.background_cm1


def _validate_combined(p: CombinedFractalParameters) -> None:
    if not 1.0 < p.mass_dimension < 3.0:
        raise ValueError("Mass-fractal dimension must satisfy 1 < Dm < 3.")
    if not 2.0 <= p.surface_dimension < 3.0:
        raise ValueError("Surface-fractal dimension must satisfy 2 <= Ds < 3.")
    if p.mass_dimension + p.surface_dimension >= 6.0:
        raise ValueError("Combined dimensions must satisfy Dm + Ds < 6.")
    if (
        not np.isfinite(p.primary_unit_rg_nm)
        or not np.isfinite(p.aggregate_rg_nm)
        or p.primary_unit_rg_nm <= 0
        or p.aggregate_rg_nm <= p.primary_unit_rg_nm
    ):
        raise ValueError("Require 0 < primary-unit Rg < aggregate Rg.")
    if (
        p.amplitude_cm1 < 0
        or not np.isfinite(p.amplitude_cm1)
        or not np.isfinite(p.background_cm1)
    ):
        raise ValueError("Amplitude must be non-negative and intensities finite.")


def combined_fractal_components(
    q_a_inv: np.ndarray, p: CombinedFractalParameters
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    q = np.asarray(q_a_inv, dtype=float)
    if np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be finite and non-negative.")
    _validate_combined(p)
    dm = p.mass_dimension
    ds = p.surface_dimension
    rg = 10 * p.primary_unit_rg_nm
    big = 10 * p.aggregate_rg_nm
    a = big * big / (1.5 * dm)
    b = rg * rg / (1.5 * (6.0 - ds - dm))
    mass = (1 + q * q * a) ** (-0.5 * dm)
    surface = (1 + q * q * b) ** (-0.5 * (6.0 - ds - dm))
    total = p.amplitude_cm1 * mass * surface + p.background_cm1
    return mass, surface, total


def combined_fractal_intensity(
    q_a_inv: np.ndarray, p: CombinedFractalParameters
) -> np.ndarray:
    return combined_fractal_components(q_a_inv, p)[2]


def aggregate_support_warnings(
    model_id: str, q_a_inv: np.ndarray, pars: dict[str, float]
) -> list[str]:
    q = np.asarray(q_a_inv, dtype=float)
    warnings = []
    if model_id == MASS_FRACTAL_ID:
        lo = 1 / (10 * pars["correlation_length_nm"])
        hi = 1 / (10 * pars["primary_unit_nm"])
        decades = (
            math.log10(min(float(q.max()), hi) / max(float(q.min()), lo))
            if min(float(q.max()), hi) > max(float(q.min()), lo)
            else 0
        )
        if decades < 1:
            warnings.append(
                "The retained Q range contains less than one decade of mass-fractal scaling support."
            )
        if pars["mass_dimension"] < 1.05 or pars["mass_dimension"] > 2.95:
            warnings.append(
                "The fitted mass-fractal dimension lies close to a validity boundary."
            )
    else:
        q_mass = 1 / (10 * pars["aggregate_rg_nm"])
        q_surface = 1 / (10 * pars["primary_unit_rg_nm"])
        if q_surface / q_mass < 10:
            warnings.append(
                "The two structural scales are too close to support well-separated mass and surface regimes."
            )
        if not (float(q.min()) < q_mass * 1.5 and float(q.max()) > q_surface / 1.5):
            warnings.append(
                "The retained Q range does not strongly support both combined-fractal crossovers."
            )
    return warnings

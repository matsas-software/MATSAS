from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

SURFACE_FRACTAL_ID = "finite_surface_fractal"
SURFACE_FRACTAL_DISPLAY = "Finite-Domain Surface Fractal"
DIFFUSE_INTERFACE_ID = "diffuse_interface_porod"
DIFFUSE_INTERFACE_DISPLAY = "Diffuse-Interface Porod"


@dataclass(frozen=True)
class SurfaceFractalParameters:
    surface_dimension: float = 2.5
    lower_cutoff_nm: float = 1.0
    upper_cutoff_nm: float = 50.0
    amplitude_cm1: float = 1.0
    background_cm1: float = 0.0


@dataclass(frozen=True)
class DiffuseInterfaceParameters:
    domain_scale_nm: float = 50.0
    interface_width_nm: float = 0.5
    amplitude_cm1: float = 1.0
    background_cm1: float = 0.0


def _sphere_amplitude(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    result = np.empty_like(x)
    small = np.abs(x) < 1.0e-4
    xs = x[small]
    result[small] = 1.0 - xs * xs / 10.0 + xs**4 / 280.0 - xs**6 / 15120.0
    xl = x[~small]
    result[~small] = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / xl**3
    return result


def _surface_fractal_raw(
    q_a_inv: np.ndarray, p: SurfaceFractalParameters
) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    radius_a = 10.0 * p.lower_cutoff_nm
    cutoff_a = 10.0 * p.upper_cutoff_nm
    form = _sphere_amplitude(q * radius_a) ** 2
    order = 5.0 - p.surface_dimension
    correlation = np.zeros_like(q)
    positive = q > 0.0
    qp = q[positive]
    correlation[positive] = (
        math.gamma(order)
        * cutoff_a**order
        * (1.0 + (qp * cutoff_a) ** 2) ** (-0.5 * order)
        * np.sin(-order * np.arctan(qp * cutoff_a))
        / qp
    )
    return np.maximum(form * correlation, 0.0)


def _surface_reference_q(p: SurfaceFractalParameters) -> float:
    radius_a = 10.0 * p.lower_cutoff_nm
    cutoff_a = 10.0 * p.upper_cutoff_nm
    lower = 5.0 / ((3.0 - p.surface_dimension) * cutoff_a)
    upper = 1.0 / radius_a
    if lower >= upper:
        raise ValueError(
            "The selected surface-fractal dimension and cutoffs leave no published validity window."
        )
    return float(math.sqrt(lower * upper))


def surface_fractal_validity_window(p: SurfaceFractalParameters) -> tuple[float, float]:
    _validate_surface(p)
    radius_a = 10.0 * p.lower_cutoff_nm
    cutoff_a = 10.0 * p.upper_cutoff_nm
    return 5.0 / ((3.0 - p.surface_dimension) * cutoff_a), 1.0 / radius_a


def _validate_surface(p: SurfaceFractalParameters) -> None:
    if not 2.0 <= p.surface_dimension < 3.0:
        raise ValueError("Surface-fractal dimension must satisfy 2 <= Ds < 3.")
    if (
        not np.isfinite(p.lower_cutoff_nm)
        or not np.isfinite(p.upper_cutoff_nm)
        or p.lower_cutoff_nm <= 0
        or p.upper_cutoff_nm <= p.lower_cutoff_nm
    ):
        raise ValueError("Cutoff scales must satisfy 0 < lower cutoff < upper cutoff.")
    if (
        p.amplitude_cm1 < 0
        or not np.isfinite(p.amplitude_cm1)
        or not np.isfinite(p.background_cm1)
    ):
        raise ValueError(
            "Amplitude must be non-negative and all intensity parameters finite."
        )
    _surface_reference_q(p)


def surface_fractal_intensity(
    q_a_inv: np.ndarray, p: SurfaceFractalParameters
) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    if np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be finite and non-negative.")
    _validate_surface(p)
    raw = _surface_fractal_raw(q, p)
    q_reference = _surface_reference_q(p)
    reference = float(_surface_fractal_raw(np.array([q_reference]), p)[0])
    if not np.isfinite(reference) or reference <= 0.0:
        raise ValueError(
            "The selected surface-fractal parameters do not yield a usable validity window."
        )
    return p.amplitude_cm1 * raw / reference + p.background_cm1


def diffuse_interface_intensity(
    q_a_inv: np.ndarray, p: DiffuseInterfaceParameters
) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    if np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be finite and non-negative.")
    if not np.isfinite(p.domain_scale_nm) or p.domain_scale_nm <= 0:
        raise ValueError("Domain scale must be positive and finite.")
    if not np.isfinite(p.interface_width_nm) or p.interface_width_nm < 0:
        raise ValueError("Interface width must be non-negative and finite.")
    if (
        p.amplitude_cm1 < 0
        or not np.isfinite(p.amplitude_cm1)
        or not np.isfinite(p.background_cm1)
    ):
        raise ValueError(
            "Amplitude must be non-negative and all intensity parameters finite."
        )
    x = q * (10.0 * p.domain_scale_nm)
    smear = np.exp(-((q * (10.0 * p.interface_width_nm)) ** 2))
    return p.amplitude_cm1 * smear / (1.0 + x**4) + p.background_cm1


def local_log_slope(
    q_a_inv: np.ndarray, intensity: np.ndarray, background_cm1: float = 0.0
) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    y = np.asarray(intensity, dtype=float) - float(background_cm1)
    safe = np.maximum(y, np.finfo(float).tiny)
    return np.gradient(np.log(safe), np.log(np.maximum(q, np.finfo(float).tiny)))


def support_warnings(
    model_id: str, q_a_inv: np.ndarray, parameters: dict[str, float]
) -> list[str]:
    q = np.asarray(q_a_inv, dtype=float)
    warnings: list[str] = []
    if model_id == SURFACE_FRACTAL_ID:
        p = SurfaceFractalParameters(
            **{k: parameters[k] for k in SurfaceFractalParameters.__dataclass_fields__}
        )
        q_lo, q_hi = surface_fractal_validity_window(p)
        covered_lo = max(float(np.min(q)), q_lo)
        covered_hi = min(float(np.max(q)), q_hi)
        decades = (
            math.log10(covered_hi / covered_lo) if covered_hi > covered_lo else 0.0
        )
        if decades < 1.0:
            warnings.append(
                "The retained Q range contains less than one decade inside the published surface-fractal validity window."
            )
        if float(np.min(q)) < q_lo or float(np.max(q)) > q_hi:
            warnings.append(
                "Part of the retained Q range lies outside the published surface-fractal validity window; interpretation is restricted to the supported interval."
            )
        d = parameters["surface_dimension"]
        if d < 2.05 or d > 2.95:
            warnings.append(
                "The fitted surface-fractal dimension lies close to a validity boundary."
            )
    else:
        width = parameters["interface_width_nm"]
        if width > 0 and np.max(q) * 10 * width < 0.7:
            warnings.append(
                "The retained Q range does not strongly resolve diffuse-interface damping."
            )
    return warnings

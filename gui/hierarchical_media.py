from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from ._lazy import lazy_callable

# SciPy/pandas load on first use to keep application start-up fast.
erf = lazy_callable("scipy.special", "erf")

UNIFIED_ID = "multilevel_unified"
UNIFIED_DISPLAY = "Multilevel Unified Scattering"
TEUBNER_STREY_ID = "teubner_strey"
TEUBNER_STREY_DISPLAY = "Teubner-Strey"
BROAD_PEAK_ID = "broad_correlation_peak"
BROAD_PEAK_DISPLAY = "Broad Correlation Peak"


@dataclass(frozen=True)
class UnifiedLevel:
    rg_nm: float
    power: float
    guinier_cm1: float
    power_scale: float


@dataclass(frozen=True)
class TeubnerStreyParameters:
    periodicity_nm: float = 30.0
    correlation_length_nm: float = 8.0
    amplitude_cm1: float = 1.0
    background_cm1: float = 0.0


@dataclass(frozen=True)
class BroadPeakParameters:
    peak_q_a_inv: float = 0.05
    correlation_length_nm: float = 10.0
    peak_scale_cm1: float = 1.0
    porod_scale: float = 1e-6
    background_cm1: float = 0.0


def validate_levels(levels: tuple[UnifiedLevel, ...]) -> None:
    if not 1 <= len(levels) <= 3:
        raise ValueError("Unified scattering requires one to three levels.")
    radii = []
    for level in levels:
        if not np.isfinite(level.rg_nm) or level.rg_nm <= 0:
            raise ValueError("Each level Rg must be positive and finite.")
        if not np.isfinite(level.power) or not 1.0 <= level.power <= 4.0:
            raise ValueError("Each level power must lie between 1 and 4.")
        if (
            level.guinier_cm1 < 0
            or level.power_scale < 0
            or not np.isfinite(level.guinier_cm1)
            or not np.isfinite(level.power_scale)
        ):
            raise ValueError("Unified level scales must be non-negative and finite.")
        radii.append(level.rg_nm)
    if any(a <= b for a, b in zip(radii, radii[1:])):  # noqa: RUF007
        raise ValueError("Unified level Rg values must be strictly descending.")


def unified_intensity(
    q_a_inv: np.ndarray, levels: tuple[UnifiedLevel, ...], background_cm1: float = 0.0
) -> tuple[np.ndarray, list[np.ndarray]]:
    q = np.asarray(q_a_inv, dtype=float)
    if np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be finite and non-negative.")
    validate_levels(levels)
    if not np.isfinite(background_cm1):
        raise ValueError("Background must be finite.")
    terms = []
    qsafe = np.maximum(q, np.finfo(float).tiny)
    for i, level in enumerate(levels):
        rg = 10.0 * level.rg_nm
        next_rg = 10.0 * levels[i + 1].rg_nm if i + 1 < len(levels) else 0.0
        arg = q * rg / math.sqrt(6.0)
        e = erf(arg)
        inv_qstar = np.zeros_like(q)
        positive = q > 0
        inv_qstar[positive] = np.maximum(e[positive], 0.0) ** 3 / qsafe[positive]
        guinier = level.guinier_cm1 * np.exp(-((q * rg) ** 2) / 3.0)
        power = (
            level.power_scale
            * np.exp(-((q * next_rg) ** 2) / 3.0)
            * inv_qstar**level.power
        )
        terms.append(guinier + power)
    return np.sum(terms, axis=0) + background_cm1, terms


def _validate_ts(p: TeubnerStreyParameters) -> tuple[float, float, float]:
    if (
        p.periodicity_nm <= 0
        or p.correlation_length_nm <= 0
        or not np.isfinite(p.periodicity_nm)
        or not np.isfinite(p.correlation_length_nm)
    ):
        raise ValueError(
            "Periodicity and correlation length must be positive and finite."
        )
    if (
        p.amplitude_cm1 < 0
        or not np.isfinite(p.amplitude_cm1)
        or not np.isfinite(p.background_cm1)
    ):
        raise ValueError("Intensity parameters are invalid.")
    d = 10 * p.periodicity_nm
    xi = 10 * p.correlation_length_nm
    ratio = 2 * math.pi * xi / d
    a2 = (1 + ratio * ratio) ** 2
    c1 = 2 * xi * xi * (1 - ratio * ratio)
    c2 = xi**4
    if c1 >= 0:
        raise ValueError(
            "Teubner-Strey peak operation requires the qualified c1 < 0 coefficient domain."
        )
    return a2, c1, c2


def teubner_strey_intensity(
    q_a_inv: np.ndarray, p: TeubnerStreyParameters
) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    if np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be finite and non-negative.")
    a2, c1, c2 = _validate_ts(p)
    den = a2 + c1 * q * q + c2 * q**4
    if np.any(den <= 0):
        raise ValueError(
            "Teubner-Strey denominator is non-positive in the requested Q domain."
        )
    return p.amplitude_cm1 * a2 / den + p.background_cm1


def teubner_strey_metrics(p: TeubnerStreyParameters) -> dict[str, float]:
    a2, c1, c2 = _validate_ts(p)
    qpeak = math.sqrt(max(-c1 / (2 * c2), 0.0))
    return {
        "a2": a2,
        "c1_A2": c1,
        "c2_A4": c2,
        "peak_q_a_inv": qpeak,
        "effective_spacing_nm": (2 * math.pi / qpeak / 10 if qpeak > 0 else math.inf),
    }


def broad_peak_intensity(q_a_inv: np.ndarray, p: BroadPeakParameters) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    if np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be finite and non-negative.")
    if (
        p.peak_q_a_inv <= 0
        or p.correlation_length_nm <= 0
        or p.peak_scale_cm1 < 0
        or p.porod_scale < 0
        or not all(
            np.isfinite(x)
            for x in (
                p.peak_q_a_inv,
                p.correlation_length_nm,
                p.peak_scale_cm1,
                p.porod_scale,
                p.background_cm1,
            )
        )
    ):
        raise ValueError("Broad-peak parameters are outside the qualified domain.")
    xi = 10 * p.correlation_length_nm
    peak = p.peak_scale_cm1 / (1 + (np.abs(q - p.peak_q_a_inv) * xi) ** 2)
    tail = np.zeros_like(q)
    positive = q > 0
    tail[positive] = p.porod_scale / q[positive] ** 4
    return peak + tail + p.background_cm1


def hierarchy_warnings(
    model_id: str, q: np.ndarray, pars: dict[str, float]
) -> list[str]:
    q = np.asarray(q, float)
    warnings = []
    if model_id == UNIFIED_ID:
        n = int(pars["level_count"])
        r = [pars[f"rg{i}_nm"] for i in range(1, n + 1)]
        if any(a / b < 2.0 for a, b in zip(r, r[1:])):  # noqa: RUF007
            warnings.append(
                "Adjacent unified levels are weakly separated and may merge statistically."
            )
        for x in r:
            if not (float(q.min()) < 1 / (10 * x) < float(q.max())):
                warnings.append(
                    "At least one level crossover lies outside the retained Q range."
                )
                break
    elif model_id == TEUBNER_STREY_ID:
        m = teubner_strey_metrics(TeubnerStreyParameters(**pars))
        if not float(q.min()) < m["peak_q_a_inv"] < float(q.max()):
            warnings.append("The Teubner-Strey peak lies outside the retained Q range.")
    else:
        if not float(q.min()) < pars["peak_q_a_inv"] < float(q.max()):
            warnings.append(
                "The empirical correlation peak lies outside the retained Q range."
            )
    return warnings

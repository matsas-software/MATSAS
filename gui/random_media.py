from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

ANGSTROM_INV_TO_CM_INV = 1.0e8
DAB_MODEL_ID = "dab_random_correlation"
GAUSSIAN_MODEL_ID = "gaussian_random_correlation"
DAB_DISPLAY = "Random Two-Phase Correlation — DAB"
GAUSSIAN_DISPLAY = "Gaussian Random Correlation"
RELATIVE_MODE = "Relative amplitude"
ABSOLUTE_MODE = "Absolute contrast"
NORMALIZATION_MODES = (RELATIVE_MODE, ABSOLUTE_MODE)


@dataclass(frozen=True)
class RandomMediumParameters:
    correlation_length_nm: float
    amplitude_cm1: float = 1.0
    background_cm1: float = 0.0
    volume_fraction: float = 0.25
    contrast_1e6_a2: float = 2.0


def _validate(params: RandomMediumParameters) -> None:
    if (
        not np.isfinite(params.correlation_length_nm)
        or params.correlation_length_nm <= 0
    ):
        raise ValueError("Correlation length must be positive and finite.")
    if not np.isfinite(params.background_cm1):
        raise ValueError("Background must be finite.")
    if not np.isfinite(params.amplitude_cm1) or params.amplitude_cm1 < 0:
        raise ValueError("Relative amplitude must be non-negative and finite.")
    if (
        not np.isfinite(params.volume_fraction)
        or not 0.0 <= params.volume_fraction <= 1.0
    ):
        raise ValueError("Volume fraction must lie between zero and one.")
    if not np.isfinite(params.contrast_1e6_a2):
        raise ValueError("SLD contrast must be finite.")


def absolute_zero_intensity(model_id: str, params: RandomMediumParameters) -> float:
    _validate(params)
    length_a = 10.0 * params.correlation_length_nm
    contrast_a2 = params.contrast_1e6_a2 * 1.0e-6
    variance = params.volume_fraction * (1.0 - params.volume_fraction) * contrast_a2**2
    if model_id == DAB_MODEL_ID:
        transform_zero = 8.0 * math.pi * length_a**3
    elif model_id == GAUSSIAN_MODEL_ID:
        transform_zero = math.pi**1.5 * length_a**3
    else:
        raise KeyError(model_id)
    return variance * transform_zero * ANGSTROM_INV_TO_CM_INV


def random_medium_intensity(
    model_id: str,
    q_a_inv: np.ndarray,
    params: RandomMediumParameters,
    normalization_mode: str = RELATIVE_MODE,
) -> np.ndarray:
    _validate(params)
    q = np.asarray(q_a_inv, dtype=float)
    if np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be finite and non-negative.")
    x = q * (10.0 * params.correlation_length_nm)
    if normalization_mode == RELATIVE_MODE:
        amplitude = params.amplitude_cm1
    elif normalization_mode == ABSOLUTE_MODE:
        amplitude = absolute_zero_intensity(model_id, params)
    else:
        raise ValueError(f"Unknown normalization mode: {normalization_mode}")
    if model_id == DAB_MODEL_ID:
        shape = 1.0 / (1.0 + x * x) ** 2
    elif model_id == GAUSSIAN_MODEL_ID:
        shape = np.exp(-0.25 * x * x)
    else:
        raise KeyError(model_id)
    return amplitude * shape + params.background_cm1


def random_medium_correlation(
    model_id: str, r_nm: np.ndarray, correlation_length_nm: float
) -> np.ndarray:
    r = np.asarray(r_nm, dtype=float)
    if np.any(~np.isfinite(r)) or np.any(r < 0):
        raise ValueError("Real-space distance must be finite and non-negative.")
    if not np.isfinite(correlation_length_nm) or correlation_length_nm <= 0:
        raise ValueError("Correlation length must be positive and finite.")
    x = r / correlation_length_nm
    if model_id == DAB_MODEL_ID:
        return np.exp(-x)
    if model_id == GAUSSIAN_MODEL_ID:
        return np.exp(-(x * x))
    raise KeyError(model_id)


def q_support_warnings(q_a_inv: np.ndarray, correlation_length_nm: float) -> list[str]:
    q = np.asarray(q_a_inv, dtype=float)
    x = q * 10.0 * correlation_length_nm
    warnings = []
    if np.min(x) > 0.35:
        warnings.append(
            "The retained Q range does not resolve the low-Q plateau for the fitted correlation length."
        )
    if np.max(x) < 3.0:
        warnings.append(
            "The retained Q range does not extend well beyond the correlation crossover."
        )
    return warnings

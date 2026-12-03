from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .contrast import signed_contrast_1e6_a2

LAMELLA_ID = "single_lamella"
FINITE_STACK_ID = "finite_slit_pore_stack"
PARACRYSTAL_ID = "paracrystalline_stack"
CAILLE_ID = "caille_stack"
LAMELLA_DISPLAY = "Single Lamella"
FINITE_STACK_DISPLAY = "Finite Lamellar / Slit-Pore Stack"
PARACRYSTAL_DISPLAY = "Paracrystalline Stack"
CAILLE_DISPLAY = "Caille-Type Fluctuating Stack"


@dataclass(frozen=True)
class LayeredParameters:
    thickness_nm: float
    gap_nm: float = 5.0
    n_layers: int = 10
    disorder: float = 0.0
    caille_parameter: float = 0.05
    layer_sld_1e6_a2: float = 4.0
    gap_sld_1e6_a2: float = 6.0
    scale: float = 0.1
    background_cm1: float = 0.0
    thickness_width: float = 0.0


def _validate(model_id: str, p: LayeredParameters) -> None:
    if model_id not in (LAMELLA_ID, FINITE_STACK_ID, PARACRYSTAL_ID, CAILLE_ID):
        raise KeyError(model_id)
    if p.thickness_nm <= 0 or p.gap_nm < 0:
        raise ValueError("Layer thickness must be positive and pore gap non-negative.")
    if not 1 <= int(p.n_layers) <= 500:
        raise ValueError("Layer count must be between 1 and 500.")
    if p.disorder < 0 or p.disorder > 0.5:
        raise ValueError("Stack disorder must lie between 0 and 0.5.")
    if not 0 <= p.caille_parameter <= 0.8:
        raise ValueError("Caille parameter must lie in the qualified range 0 to 0.8.")
    if p.scale < 0 or p.thickness_width < 0 or p.thickness_width > 0.5:
        raise ValueError("Scale or thickness width is outside the qualified range.")


def _gh(mean: float, cv: float, order: int = 17) -> tuple[np.ndarray, np.ndarray]:
    if cv == 0:
        return np.array([mean]), np.array([1.0])
    x, w = np.polynomial.hermite.hermgauss(order)
    v = mean + math.sqrt(2) * mean * cv * x
    keep = v > 1e-10
    v = v[keep]
    w = w[keep] / math.sqrt(math.pi)
    w /= w.sum()
    return v, w


def lamella_intensity(
    q_a_inv: np.ndarray, thickness_nm: float, contrast_1e6_a2: float, scale: float
) -> np.ndarray:
    q = np.asarray(q_a_inv, float)
    t = 10 * float(thickness_nm)
    if np.any(q <= 0):
        raise ValueError("Lamellar infinite-plane normalization requires Q > 0.")
    x = q * t / 2
    sinc = np.sinc(x / np.pi)
    # Equivalent to SasView: 2*pi*P(q)/(q^2*t), P=4*drho^2*sin^2(qt/2)/q^2.
    return scale * 1e-4 * 2 * math.pi * (contrast_1e6_a2**2) * t * sinc * sinc / (q * q)


def finite_stack_factor(
    q_a_inv: np.ndarray, spacing_nm: float, n_layers: int, disorder: float = 0.0
) -> np.ndarray:
    q = np.asarray(q_a_inv, float)
    d = 10 * float(spacing_nm)
    n = int(n_layers)
    if d <= 0 or n < 1 or disorder < 0:
        raise ValueError("Invalid finite-stack parameters.")
    if n == 1:
        return np.ones_like(q)
    k = np.arange(1, n, dtype=float)
    # Pair-correlation form; independent Gaussian spacing fluctuations accumulate with separation k.
    damping = np.exp(-0.5 * (q[:, None] * d * disorder) ** 2 * k[None, :])
    terms = (1 - k / n)[None, :] * np.cos(q[:, None] * d * k[None, :]) * damping
    return 1 + 2 * np.sum(terms, axis=1)


def finite_coherent_factor(
    q_a_inv: np.ndarray, spacing_nm: float, n_layers: int, disorder: float = 0.0
) -> np.ndarray:
    q = np.asarray(q_a_inv, float)
    d = 10 * float(spacing_nm)
    n = int(n_layers)
    if d <= 0 or n < 1 or disorder < 0:
        raise ValueError("Invalid finite-stack parameters.")
    if n == 1:
        return np.ones_like(q)
    k = np.arange(1, n, dtype=float)
    damping = np.exp(-0.5 * (q[:, None] * d * disorder * k[None, :]) ** 2)
    return 1 + 2 * np.sum(
        (1 - k / n)[None, :] * np.cos(q[:, None] * d * k[None, :]) * damping, axis=1
    )


def caille_factor(
    q_a_inv: np.ndarray, spacing_nm: float, n_layers: int, eta: float
) -> np.ndarray:
    if not 0 <= eta <= 0.8:
        raise ValueError("Caille parameter is outside the qualified range.")
    q = np.asarray(q_a_inv, float)
    d = 10 * float(spacing_nm)
    n = int(n_layers)
    if n == 1:
        return np.ones_like(q)
    k = np.arange(1, n, dtype=float)
    gamma = 0.5772156649015329
    alpha = eta / (4 * math.pi**2) * (np.log(math.pi * k) + gamma)
    return 1 + 2 * np.sum(
        (1 - k / n)[None, :]
        * np.cos(q[:, None] * d * k[None, :])
        * np.exp(-((q[:, None] * d) ** 2) * alpha[None, :]),
        axis=1,
    )


def layered_intensity(
    q_a_inv: np.ndarray, model_id: str, p: LayeredParameters
) -> tuple[np.ndarray, dict[str, object]]:
    q = np.asarray(q_a_inv, float)
    if q.ndim != 1 or np.any(~np.isfinite(q)) or np.any(q <= 0):
        raise ValueError(
            "Q must be finite, one-dimensional, and strictly positive for layered models."
        )
    _validate(model_id, p)
    contrast = signed_contrast_1e6_a2(p.layer_sld_1e6_a2, p.gap_sld_1e6_a2)
    if model_id == LAMELLA_ID:
        values, weights = _gh(p.thickness_nm, p.thickness_width)
        y = np.zeros_like(q)
        for t, w in zip(values, weights, strict=True):
            y += w * lamella_intensity(q, float(t), contrast, p.scale)
        spacing = None
        sf = np.ones_like(q)
    else:
        spacing = p.thickness_nm + p.gap_nm
        base = lamella_intensity(q, p.thickness_nm, contrast, p.scale)
        if model_id == CAILLE_ID:
            sf = caille_factor(q, spacing, p.n_layers, p.caille_parameter)
        elif model_id == PARACRYSTAL_ID:
            sf = finite_stack_factor(q, spacing, p.n_layers, p.disorder)
        else:
            sf = finite_coherent_factor(q, spacing, p.n_layers, p.disorder)
        y = base * sf
        values = np.array([p.thickness_nm])
        weights = np.array([1.0])
    result = y + p.background_cm1
    details = {
        "layer_thickness_nm": float(p.thickness_nm),
        "pore_aperture_nm": float(p.gap_nm),
        "repeat_spacing_nm": None if spacing is None else float(spacing),
        "stack_thickness_nm": float(
            p.n_layers * p.thickness_nm + max(p.n_layers - 1, 0) * p.gap_nm
        ),
        "layer_count": int(p.n_layers),
        "disorder": float(p.disorder),
        "caille_parameter": float(p.caille_parameter),
        "thickness_distribution_nm": values.tolist(),
        "thickness_weights": weights.tolist(),
        "structure_factor": sf.tolist(),
        "first_order_peak_q_a_inv": (
            None if spacing is None else float(2 * math.pi / (10 * spacing))
        ),
        "contrast_1e6_a2": float(contrast),
    }
    return result, details


def layered_warnings(
    q_a_inv: np.ndarray, model_id: str, p: LayeredParameters
) -> list[str]:
    q = np.asarray(q_a_inv, float)
    w = []
    if model_id != LAMELLA_ID:
        spacing = p.thickness_nm + p.gap_nm
        q1 = 2 * math.pi / (10 * spacing)
        orders = int(q.max() / q1) if q1 > 0 else 0
        if orders < 2:
            w.append(
                "Fewer than two repeat peaks lie inside the measured Q range; layer thickness, aperture, repeat spacing, and disorder may not be separable."
            )
        if q.min() > 0.6 * q1:
            w.append("The low-Q side of the first repeat peak is poorly covered.")
        if p.n_layers > 200:
            w.append(
                "Very large stack counts may be weakly distinguishable from the infinite-stack limit over the measured Q range."
            )
    if model_id == CAILLE_ID and p.caille_parameter > 0.6:
        w.append(
            "The Caille parameter is near the upper qualified range; fluctuation-model assumptions are fragile."
        )
    if abs(signed_contrast_1e6_a2(p.layer_sld_1e6_a2, p.gap_sld_1e6_a2)) < 1e-8:
        w.append(
            "Layer and pore-gap SLDs are contrast matched; structural dimensions are not identifiable."
        )
    if model_id == LAMELLA_ID:
        w.append(
            "Single-lamella normalization assumes laterally infinite randomly oriented sheets; scale is sheet material volume fraction, not pore volume fraction."
        )
    return w


def select_layer_count(
    q: np.ndarray,
    intensity: np.ndarray,
    sigma: np.ndarray,
    base: LayeredParameters,
    model_id: str,
    counts: range,
) -> tuple[int, dict[int, float]]:
    scores = {}
    for n in counts:
        p = LayeredParameters(**{**base.__dict__, "n_layers": n})
        pred = layered_intensity(q, model_id, p)[0]
        r = (np.asarray(intensity) - pred) / np.maximum(np.asarray(sigma), 1e-12)
        scores[n] = float(r @ r)
    return min(scores, key=scores.get), scores

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .contrast import squared_contrast_matrix_a4

REFERENCE_COMPONENT_ID = "reference_multicomponent_correlation"
REFERENCE_COMPONENT_DISPLAY = "Reference-Assisted Three-Component Correlation"
JOINT_CONTRAST_ID = "joint_contrast_correlation"
JOINT_CONTRAST_DISPLAY = "Joint Contrast-Series Correlation"


@dataclass(frozen=True)
class ComponentState:
    solid_fraction: float = 0.70
    third_fraction: float = 0.10
    correlation_length_nm: float = 10.0
    calibration_scale: float = 1.0
    background_cm1: float = 0.0
    sld_uncertainty_1e6_a2: float = 0.0

    @property
    def fractions(self) -> tuple[float, float, float]:
        second = 1.0 - self.solid_fraction - self.third_fraction
        return self.solid_fraction, second, self.third_fraction


def _check_fractions(fractions: tuple[float, float, float]) -> None:
    if any(x < -1e-12 or x > 1 + 1e-12 for x in fractions) or not math.isclose(
        sum(fractions), 1.0, rel_tol=0, abs_tol=1e-9
    ):
        raise ValueError("Component fractions must be non-negative and sum to one.")


def contrast_matrix(slds_1e6_a2: tuple[float, float, float]) -> np.ndarray:
    return squared_contrast_matrix_a4(slds_1e6_a2)


def contrast_variance(
    fractions: tuple[float, float, float], slds_1e6_a2: tuple[float, float, float]
) -> tuple[float, np.ndarray]:
    _check_fractions(fractions)
    phi = np.asarray(fractions, float)
    matrix = contrast_matrix(slds_1e6_a2)
    value = float(
        sum(phi[i] * phi[j] * matrix[i, j] for i in range(3) for j in range(i + 1, 3))
    )
    return value, matrix


def invariant_from_components(
    fractions: tuple[float, float, float], slds_1e6_a2: tuple[float, float, float]
) -> float:
    value, _ = contrast_variance(fractions, slds_1e6_a2)
    return 2.0 * math.pi**2 * value


def fraction_roots(
    observed_invariant_a4: float,
    pore_fraction: float,
    slds_1e6_a2: tuple[float, float, float],
    preferred_third: float | None = None,
) -> dict[str, object]:
    if not 0 <= pore_fraction <= 1:
        raise ValueError("Reference pore fraction must lie in [0, 1].")
    phi1 = 1 - pore_fraction
    r1, r2, r3 = np.asarray(slds_1e6_a2, float) * 1e-6
    a = (r1 - r2) ** 2
    b = (r1 - r3) ** 2
    c = (r2 - r3) ** 2
    if c <= np.finfo(float).eps:
        raise ValueError("The second and third component SLDs are indistinguishable.")
    k = observed_invariant_a4 / (2 * math.pi**2)
    baseline = phi1 * pore_fraction * a
    delta = k - baseline
    linear = phi1 * (b - a) + pore_fraction * c
    disc = linear**2 - 4 * c * delta
    scale = max(linear**2, abs(4 * c * delta), 1e-30)
    if disc < -1e-10 * scale:
        raise ValueError(
            "The invariant and supplied contrast/reference constraints have no real admissible solution."
        )
    disc = max(disc, 0.0)
    candidates = [
        (linear - math.sqrt(disc)) / (2 * c),
        (linear + math.sqrt(disc)) / (2 * c),
    ]
    admissible = sorted(
        min(max(x, 0.0), pore_fraction)
        for x in candidates
        if -1e-8 <= x <= pore_fraction + 1e-8
    )
    if not admissible:
        raise ValueError(
            "No physical third-component fraction lies within the reference pore fraction."
        )
    selected = (
        min(admissible, key=lambda x: abs(x - preferred_third))
        if preferred_third is not None
        else admissible[0]
    )
    return {
        "candidate_third_fractions": admissible,
        "selected_third_fraction": selected,
        "second_fraction": pore_fraction - selected,
        "solid_fraction": phi1,
        "discriminant": disc,
        "reference_two_component_invariant_a4": 2 * math.pi**2 * baseline,
        "delta_invariant_a4": 2 * math.pi**2 * delta,
    }


def dab_component_intensity(
    q_a_inv: np.ndarray, state: ComponentState, slds_1e6_a2: tuple[float, float, float]
) -> tuple[np.ndarray, dict[str, object]]:
    fractions = state.fractions
    _check_fractions(fractions)
    if (
        state.correlation_length_nm <= 0
        or state.calibration_scale < 0
        or state.sld_uncertainty_1e6_a2 < 0
    ):
        raise ValueError(
            "Correlation length, calibration scale, or SLD uncertainty is outside its qualified range."
        )
    q = np.asarray(q_a_inv, float)
    xi_a = state.correlation_length_nm * 10
    k, matrix = contrast_variance(fractions, slds_1e6_a2)
    spectral = 8 * math.pi * k * xi_a**3 / (1 + (q * xi_a) ** 2) ** 2 * 1e8
    intensity = state.calibration_scale * spectral + state.background_cm1
    phi = np.asarray(fractions, float)
    rho = np.asarray(slds_1e6_a2, float) * 1e-6
    derivatives = np.array(
        [
            2 * phi[i] * sum(phi[j] * (rho[i] - rho[j]) for j in range(3) if j != i)
            for i in range(3)
        ]
    )
    sigma_rho = state.sld_uncertainty_1e6_a2 * 1e-6
    sigma_k = float(np.sqrt(np.sum((derivatives * sigma_rho) ** 2)))
    prop = np.abs(state.calibration_scale * spectral) * sigma_k / max(abs(k), 1e-30)
    return intensity, {
        "contrast_matrix_a4": matrix,
        "contrast_variance_a4": k,
        "theoretical_invariant_a4": 2 * math.pi**2 * k,
        "sld_property_sigma_cm1": prop,
        "fractions": fractions,
        "spectral_component_cm1": spectral,
    }


def component_warnings(
    q_a_inv: np.ndarray, state: ComponentState, slds: tuple[float, float, float]
) -> list[str]:
    warnings = []
    q = np.asarray(q_a_inv, float)
    k, _ = contrast_variance(state.fractions, slds)
    if k <= 1e-20:
        warnings.append(
            "The contrast matrix is nearly singular for the supplied component SLDs."
        )
    if q.size and q.min() * state.correlation_length_nm * 10 > 0.5:
        warnings.append(
            "The Q range does not constrain the low-Q plateau of the shared correlation model."
        )
    if q.size and q.max() * state.correlation_length_nm * 10 < 3:
        warnings.append(
            "The Q range does not constrain the correlation crossover and high-Q decay."
        )
    return warnings


def permuted_invariant(
    fractions: tuple[float, float, float],
    slds: tuple[float, float, float],
    order: tuple[int, int, int],
) -> float:
    return invariant_from_components(
        tuple(fractions[i] for i in order), tuple(slds[i] for i in order)
    )

from __future__ import annotations

# ruff: noqa: B023  # Loop-local closures are consumed synchronously before loop variables advance.
import csv
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np
from ._lazy import lazy_callable

from .analysis import _local_polynomial_denoise, estimate_background
from .models import AnalysisSettings, PDSPAnalysis, SANSProfile
from .reduced_data import validate_reduced_profile
from .sas import IntensityScale, intensity_scale_warning
from .reports import safe_stem
from .report_schema import REPORT_TITLE, sas_report_metadata
from .shape_models import (
    ANALYTICAL_SPHERE,
    CLASSIC_SPHERE,
    CYLINDER,
    MODEL_OPTIONS,
    MODEL_PROVENANCE,
    SHALE_PORE,
    SPHEROID,
    TRIAXIAL,
    analytical_sphere_bin_kernel,
    geometry_arrays,
    midpoint_kernel,
    normalize_model_name,
    orientation_order_warning,
    pore_width_nm,
)

# SciPy/pandas load on first use to keep application start-up fast.
least_squares = lazy_callable("scipy.optimize", "least_squares")
minimize = lazy_callable("scipy.optimize", "minimize")
minimize_scalar = lazy_callable("scipy.optimize", "minimize_scalar")

ANGSTROM_TO_NM = 0.1
NM_TO_ANGSTROM = 10.0
ANGSTROM_INV_TO_CM_INV = 1.0e8
ANGSTROM3_TO_CM3 = 1.0e-24
LN10 = math.log(10.0)

DISTRIBUTION_BASIS_RADIUS = "Equivalent-volume radius"
DISTRIBUTION_BASIS_DIAMETER = "Equivalent-volume diameter"
DISTRIBUTION_BASIS_OPTIONS = (
    DISTRIBUTION_BASIS_RADIUS,
    DISTRIBUTION_BASIS_DIAMETER,
)
INITIAL_DISTRIBUTION_OPTIONS = ("Automatic", "Fractal-based")

# The automatic real-space window is expressed in the dimensionless product qR.
# Q is supplied in A^-1 and is explicitly converted to nm^-1 before resolving R in nm.
_AUTO_QR_MIN = 0.5
_AUTO_QR_MAX = 4.493409457909064  # first zero of the spherical amplitude


@dataclass
class PDSPPreprocessingSettings:
    cutoff_enabled: bool = False
    cutoff_qmin: float | None = None
    cutoff_qmax: float | None = None
    background_enabled: bool = True
    background_method: str = "porod_plus_constant"
    manual_background: float = 0.0
    background_qmin: float | None = None
    background_qmax: float | None = None
    smoothing_enabled: bool = False
    smoothing_qmin: float | None = None
    smoothing_qmax: float | None = None
    smoothing_strength: float = 35.0


@dataclass
class PDSPModelSettings:
    model_name: str = ANALYTICAL_SPHERE
    radius_min_nm: float | None = None
    radius_max_nm: float | None = None
    bins: int = 72
    basis_functions: int = 12
    smoothness: float = 0.08
    initial_distribution_mode: str = "Fractal-based"
    initial_fractal_dimension: float = 2.8
    resolution_iterations: int = 3
    maximum_porosity_warning: float = 0.60
    distribution_basis: str = "Equivalent-volume radius"
    aspect_ratio: float = 1.0
    secondary_aspect_ratio: float = 1.0
    aspect_ratio_mode: str = "Fixed"
    orientation_order: int = 32
    azimuth_order: int = 48


@dataclass
class PDSPFitSettings:
    algorithm: str = "Trust-region least squares"
    max_iterations: int = 2500
    tolerance: float = 1.0e-7
    use_d_intensity: bool = True
    use_d_q: bool = True
    robust_loss: str = "soft_l1"
    posterior_draws: int = 400
    random_seed: int = 1729


@dataclass
class PreparedPDSPData:
    q: np.ndarray
    measured_intensity: np.ndarray
    processed_intensity: np.ndarray
    processed_uncertainty: np.ndarray
    d_q: np.ndarray
    background: float
    background_uncertainty: float
    details: dict[str, Any]
    warnings: list[str]


def _finite_positive_or_none(value: float | None) -> float | None:
    if value is None:
        return None
    number = float(value)
    if not np.isfinite(number) or number <= 0:
        return None
    return number


def _validate_range(qmin: float | None, qmax: float | None, label: str) -> None:
    if qmin is not None and qmax is not None and qmin >= qmax:
        raise ValueError(f"{label} minimum must be smaller than its maximum.")


def _fallback_uncertainty(intensity: np.ndarray) -> np.ndarray:
    positive = np.abs(np.asarray(intensity, dtype=float))
    finite = positive[np.isfinite(positive) & (positive > 0)]
    floor = float(np.median(finite) * 0.01) if finite.size else 1.0e-12
    floor = max(floor, 1.0e-12)
    return np.maximum(positive * 0.05, floor)


def prepare_pdsp_data(
    profile: SANSProfile,
    settings: PDSPPreprocessingSettings,
) -> PreparedPDSPData:
    """Apply the model pre-processing chain in the declared order.

    Cut-off is applied first, then a constant/high-Q background is removed, and
    local polynomial smoothing is applied last. The returned uncertainty includes
    the fitted-background uncertainty in quadrature.
    """

    reduced_validation = validate_reduced_profile(profile)
    reduced_validation.require_valid()
    _validate_range(settings.cutoff_qmin, settings.cutoff_qmax, "Cut-off Q")
    _validate_range(settings.background_qmin, settings.background_qmax, "Background Q")
    _validate_range(settings.smoothing_qmin, settings.smoothing_qmax, "Smoothing Q")

    q = np.asarray(profile.q, dtype=float)
    intensity = np.asarray(profile.intensity, dtype=float)
    d_intensity = np.asarray(profile.d_intensity, dtype=float)
    d_q = np.asarray(profile.d_q, dtype=float)
    mask = np.isfinite(q) & (q > 0) & np.isfinite(intensity)
    if settings.cutoff_enabled:
        if settings.cutoff_qmin is not None:
            mask &= q >= float(settings.cutoff_qmin)
        if settings.cutoff_qmax is not None:
            mask &= q <= float(settings.cutoff_qmax)
    q = q[mask]
    intensity = intensity[mask]
    d_intensity = d_intensity[mask]
    d_q = d_q[mask]
    if q.size < 8:
        raise ValueError(
            "At least eight valid points are required after the cut-off operation."
        )

    order = np.argsort(q)
    q = q[order]
    intensity = intensity[order]
    d_intensity = d_intensity[order]
    d_q = d_q[order]

    warnings: list[str] = list(reduced_validation.warnings)
    valid_di = np.isfinite(d_intensity) & (d_intensity > 0)
    if np.count_nonzero(valid_di) < 3:
        d_intensity = _fallback_uncertainty(intensity)
        warnings.append(
            "Measured dI values were missing or invalid; a 5% intensity uncertainty model was used."
        )
    else:
        fallback = _fallback_uncertainty(intensity)
        d_intensity = np.where(valid_di, d_intensity, fallback)

    temporary = SANSProfile(
        name=profile.name,
        q=q,
        intensity=intensity,
        d_intensity=d_intensity,
        d_q=d_q,
    )
    background = 0.0
    background_uncertainty = 0.0
    background_detail = "Background subtraction disabled."
    background_statistics: dict[str, Any] = {"method": "none"}
    if settings.background_enabled:
        invariant_settings = AnalysisSettings(
            background_method=settings.background_method,
            manual_background=float(settings.manual_background),
            background_qmin=settings.background_qmin,
            background_qmax=settings.background_qmax,
        )
        estimate = estimate_background(temporary, invariant_settings)
        background = float(estimate.value)
        background_uncertainty = float(estimate.uncertainty)
        background_detail = estimate.detail
        background_statistics = dict(estimate.statistics)

    processed = intensity - background
    processed_uncertainty = np.sqrt(
        np.maximum(d_intensity, 0.0) ** 2
        + (background_uncertainty if np.isfinite(background_uncertainty) else 0.0) ** 2
    )

    smoothing_statistics: dict[str, Any] = {"enabled": False}
    if settings.smoothing_enabled:
        processed, smoothed_uncertainty, smoothing_statistics = (
            _local_polynomial_denoise(
                q,
                processed,
                processed_uncertainty,
                settings.smoothing_qmin,
                settings.smoothing_qmax,
                settings.smoothing_strength,
            )
        )
        processed_uncertainty = np.where(
            np.isfinite(smoothed_uncertainty) & (smoothed_uncertainty > 0),
            smoothed_uncertainty,
            processed_uncertainty,
        )
        smoothing_statistics = dict(smoothing_statistics)
        smoothing_statistics["enabled"] = True

    positive = np.isfinite(processed) & (processed > 0)
    if np.count_nonzero(positive) < 8:
        raise ValueError(
            "Fewer than eight positive processed intensities remain. Check the background and cut-off settings."
        )
    if np.count_nonzero(~positive):
        warnings.append(
            f"{np.count_nonzero(~positive)} non-positive processed points were excluded from PDSP fitting."
        )
    q = q[positive]
    intensity = intensity[positive]
    processed = processed[positive]
    processed_uncertainty = processed_uncertainty[positive]
    d_q = d_q[positive]

    details = {
        "reduced_data_validation": "passed",
        "upstream_reduction_provenance": reduced_validation.metadata.get("reduction_provenance", "unverified"),
        "processing_scope": "MATSAS model preprocessing after upstream reduced-data corrections",
        "cutoff_enabled": bool(settings.cutoff_enabled),
        "qmin_A-1": float(np.min(q)),
        "qmax_A-1": float(np.max(q)),
        "background_enabled": bool(settings.background_enabled),
        "background_detail": background_detail,
        "background_statistics": background_statistics,
        "smoothing_statistics": smoothing_statistics,
        "n_points": int(q.size),
    }
    return PreparedPDSPData(
        q=q,
        measured_intensity=intensity,
        processed_intensity=processed,
        processed_uncertainty=processed_uncertainty,
        d_q=d_q,
        background=background,
        background_uncertainty=background_uncertainty,
        details=details,
        warnings=warnings,
    )


def sphere_form_factor(q_A_inv: np.ndarray, radius_A: np.ndarray) -> np.ndarray:
    q = np.asarray(q_A_inv, dtype=float)[:, None]
    r = np.asarray(radius_A, dtype=float)[None, :]
    x = q * r
    amplitude = np.ones_like(x)
    regular = np.abs(x) > 1.0e-5
    xr = x[regular]
    amplitude[regular] = 3.0 * (np.sin(xr) - xr * np.cos(xr)) / xr**3
    if np.any(~regular):
        xs = x[~regular]
        amplitude[~regular] = 1.0 - xs**2 / 10.0 + xs**4 / 280.0
    return amplitude**2


def _basis_scale(distribution_basis: str) -> float:
    if distribution_basis == DISTRIBUTION_BASIS_RADIUS:
        return 1.0
    if distribution_basis == DISTRIBUTION_BASIS_DIAMETER:
        return 2.0
    raise ValueError(
        "Distribution basis must be Equivalent-volume radius or Equivalent-volume diameter."
    )


def _resolve_size_range(
    q: np.ndarray,
    settings: PDSPModelSettings,
) -> dict[str, Any]:
    q_values = np.asarray(q, dtype=float)
    finite = q_values[np.isfinite(q_values) & (q_values > 0)]
    if finite.size < 2:
        raise ValueError(
            "At least two positive Q values are required to estimate the size range."
        )
    q_nm_inv = finite * NM_TO_ANGSTROM  # 1 A^-1 = 10 nm^-1
    automatic_radius_min_nm = _AUTO_QR_MIN / float(np.max(q_nm_inv))
    automatic_radius_max_nm = _AUTO_QR_MAX / float(np.min(q_nm_inv))
    scale = _basis_scale(settings.distribution_basis)
    entered_min = _finite_positive_or_none(settings.radius_min_nm)
    entered_max = _finite_positive_or_none(settings.radius_max_nm)
    radius_min_nm = (
        (entered_min / scale) if entered_min is not None else automatic_radius_min_nm
    )
    radius_max_nm = (
        (entered_max / scale) if entered_max is not None else automatic_radius_max_nm
    )
    if radius_max_nm <= radius_min_nm:
        noun = "diameter" if scale == 2.0 else "radius"
        raise ValueError(
            f"Maximum equivalent-volume {noun} must be larger than its minimum."
        )
    return {
        "distribution_basis": settings.distribution_basis,
        "basis_scale_from_radius": scale,
        "minimum_is_automatic": entered_min is None,
        "maximum_is_automatic": entered_max is None,
        "entered_minimum_nm": entered_min,
        "entered_maximum_nm": entered_max,
        "resolved_radius_minimum_nm": radius_min_nm,
        "resolved_radius_maximum_nm": radius_max_nm,
        "resolved_selected_minimum_nm": radius_min_nm * scale,
        "resolved_selected_maximum_nm": radius_max_nm * scale,
        "automatic_radius_minimum_nm": automatic_radius_min_nm,
        "automatic_radius_maximum_nm": automatic_radius_max_nm,
        "automatic_selected_minimum_nm": automatic_radius_min_nm * scale,
        "automatic_selected_maximum_nm": automatic_radius_max_nm * scale,
        "q_min_A-1": float(np.min(finite)),
        "q_max_A-1": float(np.max(finite)),
        "q_min_nm-1": float(np.min(q_nm_inv)),
        "q_max_nm-1": float(np.max(q_nm_inv)),
        "automatic_rule": (
            f"q_nm^-1 = 10 q_A^-1; Rv,min = {_AUTO_QR_MIN:g}/qmax_nm^-1; "
            f"Rv,max = {_AUTO_QR_MAX:.12g}/qmin_nm^-1"
        ),
    }


def _radius_grid(
    q: np.ndarray,
    settings: PDSPModelSettings,
) -> tuple[np.ndarray, np.ndarray]:
    details = _resolve_size_range(q, settings)
    rmin = float(details["resolved_radius_minimum_nm"])
    rmax = float(details["resolved_radius_maximum_nm"])
    if settings.bins < 12 or settings.bins > 400:
        raise ValueError("PDSP size bins must be between 12 and 400.")
    edges = np.geomspace(rmin, rmax, int(settings.bins) + 1)
    centres = np.sqrt(edges[:-1] * edges[1:])
    return centres, edges


def distribution_size_centres_nm(analysis: PDSPAnalysis) -> np.ndarray:
    model = (
        analysis.settings.get("model", {})
        if isinstance(analysis.settings, dict)
        else {}
    )
    basis = str(model.get("distribution_basis", DISTRIBUTION_BASIS_RADIUS))
    return np.asarray(analysis.radius_nm, dtype=float) * _basis_scale(basis)


def distribution_size_edges_nm(analysis: PDSPAnalysis) -> np.ndarray:
    model = (
        analysis.settings.get("model", {})
        if isinstance(analysis.settings, dict)
        else {}
    )
    basis = str(model.get("distribution_basis", DISTRIBUTION_BASIS_RADIUS))
    return np.asarray(analysis.radius_edges_nm, dtype=float) * _basis_scale(basis)


def distribution_differential_volume_per_nm(analysis: PDSPAnalysis) -> np.ndarray:
    model = (
        analysis.settings.get("model", {})
        if isinstance(analysis.settings, dict)
        else {}
    )
    basis = str(model.get("distribution_basis", DISTRIBUTION_BASIS_RADIUS))
    return np.asarray(
        analysis.differential_volume_fraction_per_nm, dtype=float
    ) / _basis_scale(basis)


def distribution_area_density_per_nm(analysis: PDSPAnalysis) -> np.ndarray:
    model = (
        analysis.settings.get("model", {})
        if isinstance(analysis.settings, dict)
        else {}
    )
    basis = str(model.get("distribution_basis", DISTRIBUTION_BASIS_RADIUS))
    return np.asarray(analysis.area_density_per_nm, dtype=float) / _basis_scale(basis)


def _hat_basis(log_radius: np.ndarray, count: int) -> np.ndarray:
    n_bins = int(log_radius.size)
    count = min(max(4, int(count)), min(40, n_bins))
    knots = np.linspace(float(log_radius[0]), float(log_radius[-1]), count)
    basis = np.zeros((n_bins, count), dtype=float)
    for row, value in enumerate(log_radius):
        if value <= knots[0]:
            basis[row, 0] = 1.0
            continue
        if value >= knots[-1]:
            basis[row, -1] = 1.0
            continue
        right = int(np.searchsorted(knots, value, side="right"))
        left = right - 1
        fraction = (value - knots[left]) / (knots[right] - knots[left])
        basis[row, left] = 1.0 - fraction
        basis[row, right] = fraction
    column_sums = np.sum(basis, axis=0)
    column_sums[column_sums <= 0] = 1.0
    return basis / column_sums[None, :]


def _second_difference(count: int) -> np.ndarray:
    if count < 3:
        return np.zeros((0, count), dtype=float)
    matrix = np.zeros((count - 2, count), dtype=float)
    for row in range(count - 2):
        matrix[row, row : row + 3] = (1.0, -2.0, 1.0)
    return matrix


def _initial_coefficients(
    model_matrix: np.ndarray,
    processed: np.ndarray,
    radius_nm: np.ndarray,
    basis: np.ndarray,
    fractal_dimension: float,
) -> np.ndarray:
    # For f_N(r) ~ r^-(1+Df), volume per logarithmic interval is ~ r^(3-Df).
    phi_shape = np.maximum(radius_nm, 1.0e-12) ** (3.0 - float(fractal_dimension))
    phi_shape /= max(float(np.sum(phi_shape)), np.finfo(float).eps)
    coefficients, *_ = np.linalg.lstsq(basis, phi_shape, rcond=None)
    coefficients = np.maximum(coefficients, 1.0e-12)
    unit_prediction = model_matrix @ coefficients
    denominator = float(np.dot(unit_prediction, unit_prediction))
    scale = (
        float(np.dot(unit_prediction, processed) / denominator)
        if denominator > 0
        else 0.05
    )
    scale = min(max(scale, 1.0e-8), 0.5 / max(float(np.sum(coefficients)), 1.0e-12))
    return np.maximum(coefficients * scale, 1.0e-12)


def _initial_distribution_candidates(
    model_matrix: np.ndarray,
    processed: np.ndarray,
    radius_nm: np.ndarray,
    basis: np.ndarray,
    settings: PDSPModelSettings,
) -> list[tuple[float, np.ndarray, float]]:
    mode = str(settings.initial_distribution_mode)
    if mode not in INITIAL_DISTRIBUTION_OPTIONS:
        raise ValueError("Initialisation must be Automatic or Fractal-based.")
    requested = float(settings.initial_fractal_dimension)
    if not np.isfinite(requested) or not 0.0 < requested < 6.0:
        raise ValueError("Initial distribution exponent D0 must lie between 0 and 6.")
    exponents = [requested]
    if mode == "Automatic":
        exponents.extend((1.2, 1.8, 2.3, 2.8, 3.2, 3.7, 4.2))
    unique: list[float] = []
    for value in exponents:
        value = float(value)
        if not any(abs(value - existing) < 1.0e-10 for existing in unique):
            unique.append(value)
    candidates: list[tuple[float, np.ndarray, float]] = []
    scale = max(float(np.linalg.norm(processed)), np.finfo(float).eps)
    for exponent in unique:
        coefficients = _initial_coefficients(
            model_matrix, processed, radius_nm, basis, exponent
        )
        prediction = model_matrix @ coefficients
        score = float(np.linalg.norm(prediction - processed) / scale)
        candidates.append((exponent, coefficients, score))
    candidates.sort(key=lambda item: item[2])
    return candidates


def _fit_distribution_with_initialisation(
    q: np.ndarray,
    processed: np.ndarray,
    measured_sigma: np.ndarray,
    d_q: np.ndarray,
    model_matrix: np.ndarray,
    radius_nm: np.ndarray,
    basis: np.ndarray,
    settings: PDSPModelSettings,
    fit_settings: PDSPFitSettings,
    warnings: list[str],
    *,
    qualify_sensitivity: bool,
) -> tuple[
    np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray, dict[str, Any]
]:
    candidates = _initial_distribution_candidates(
        model_matrix, processed, radius_nm, basis, settings
    )
    selected_candidates = candidates[:1]
    if qualify_sensitivity and settings.initial_distribution_mode == "Automatic":
        selected_candidates = candidates[: min(3, len(candidates))]
    fits: list[dict[str, Any]] = []
    for exponent, initial, initial_score in selected_candidates:
        local_warnings: list[str] = []
        amplitudes, theta, covariance, statistics, sigma = _fit_coefficients(
            q,
            processed,
            measured_sigma,
            d_q,
            model_matrix,
            initial,
            settings,
            fit_settings,
            local_warnings,
        )
        phi = basis @ amplitudes
        prediction = model_matrix @ amplitudes
        fits.append(
            {
                "exponent": exponent,
                "initial_score": initial_score,
                "amplitudes": amplitudes,
                "theta": theta,
                "covariance": covariance,
                "statistics": statistics,
                "sigma": sigma,
                "phi": phi,
                "prediction": prediction,
                "warnings": local_warnings,
            }
        )
    best = min(fits, key=lambda item: float(item["statistics"]["chi_square"]))
    warnings.extend(str(item) for item in best["warnings"] if str(item) not in warnings)
    sensitivity_warning = False
    comparisons: list[dict[str, float]] = []
    best_phi = np.asarray(best["phi"], dtype=float)
    best_total = max(float(np.sum(best_phi)), np.finfo(float).eps)
    best_mode = float(radius_nm[int(np.argmax(best_phi))])
    best_objective = float(best["statistics"]["chi_square"])
    for fit in fits:
        phi = np.asarray(fit["phi"], dtype=float)
        total = max(float(np.sum(phi)), np.finfo(float).eps)
        mode_radius = float(radius_nm[int(np.argmax(phi))])
        distribution_difference = float(
            np.sum(np.abs(phi / total - best_phi / best_total)) / 2.0
        )
        porosity_difference = abs(total - best_total) / best_total
        mode_difference = abs(mode_radius - best_mode) / max(
            best_mode, np.finfo(float).eps
        )
        objective_difference = (
            float(fit["statistics"]["chi_square"]) - best_objective
        ) / max(best_objective, 1.0)
        comparisons.append(
            {
                "D0": float(fit["exponent"]),
                "initial_score": float(fit["initial_score"]),
                "chi_square": float(fit["statistics"]["chi_square"]),
                "relative_objective_difference": float(objective_difference),
                "distribution_total_variation": distribution_difference,
                "relative_porosity_difference": porosity_difference,
                "relative_mode_difference": mode_difference,
            }
        )
        if objective_difference <= 0.03 and (
            distribution_difference > 0.15
            or porosity_difference > 0.10
            or mode_difference > 0.20
        ):
            sensitivity_warning = True
    if sensitivity_warning:
        warnings.append(
            "The fitted size distribution depends materially on the initial distribution exponent; "
            "inspect the multistart diagnostic and identifiability before interpretation."
        )
    details = {
        "mode": settings.initial_distribution_mode,
        "requested_initial_exponent_D0": float(settings.initial_fractal_dimension),
        "selected_initial_exponent_D0": float(best["exponent"]),
        "candidate_count": len(candidates),
        "qualified_multistart_count": len(fits),
        "solution_sensitive_to_initialisation": sensitivity_warning,
        "candidate_fits": comparisons,
    }
    statistics = dict(best["statistics"])
    statistics["initialisation"] = details
    return (
        np.asarray(best["amplitudes"], dtype=float),
        np.asarray(best["theta"], dtype=float),
        np.asarray(best["covariance"], dtype=float),
        statistics,
        np.asarray(best["sigma"], dtype=float),
        details,
    )


def _effective_sigma(
    q: np.ndarray,
    prediction: np.ndarray,
    measured_sigma: np.ndarray,
    d_q: np.ndarray,
    use_d_intensity: bool,
    use_d_q: bool,
    warnings: list[str],
) -> np.ndarray:
    if use_d_intensity:
        sigma_i = np.asarray(measured_sigma, dtype=float)
        valid = np.isfinite(sigma_i) & (sigma_i > 0)
        if not np.all(valid):
            fallback = _fallback_uncertainty(prediction)
            sigma_i = np.where(valid, sigma_i, fallback)
    else:
        sigma_i = np.ones_like(prediction)

    sigma_q = np.zeros_like(prediction)
    if use_d_q:
        valid_q = np.isfinite(d_q) & (d_q > 0)
        if np.count_nonzero(valid_q) >= 3:
            derivative = np.gradient(prediction, q, edge_order=1)
            sigma_q = np.where(valid_q, np.abs(derivative) * d_q, 0.0)
        elif (
            "dQ weighting requested but valid dQ values were unavailable."
            not in warnings
        ):
            warnings.append(
                "dQ weighting requested but valid dQ values were unavailable."
            )
    combined = np.sqrt(sigma_i**2 + sigma_q**2)
    floor = max(float(np.nanmedian(np.abs(prediction))) * 1.0e-9, 1.0e-14)
    return np.maximum(combined, floor)


def _fit_coefficients(
    q: np.ndarray,
    processed: np.ndarray,
    measured_sigma: np.ndarray,
    d_q: np.ndarray,
    model_matrix: np.ndarray,
    initial: np.ndarray,
    settings: PDSPModelSettings,
    fit_settings: PDSPFitSettings,
    warnings: list[str],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any], np.ndarray]:
    algorithm = fit_settings.algorithm
    p = initial.size
    d2 = _second_difference(p)
    theta = np.log(np.maximum(initial, 1.0e-14))
    prediction = model_matrix @ np.exp(theta)
    sigma = _effective_sigma(
        q,
        prediction,
        measured_sigma,
        d_q,
        fit_settings.use_d_intensity,
        fit_settings.use_d_q,
        warnings,
    )
    smoothness = max(float(settings.smoothness), 0.0)
    resolution_iterations = min(max(int(settings.resolution_iterations), 1), 8)
    fit_result: Any = None

    for _outer in range(resolution_iterations):
        scale = max(float(np.median(np.abs(processed / sigma))), 1.0)
        regularization = math.sqrt(smoothness) * scale

        def residual_vector(
            candidate: np.ndarray, *, bayesian: bool = False
        ) -> np.ndarray:
            amplitudes = np.exp(np.clip(candidate, -40.0, 2.0))
            prediction_local = model_matrix @ amplitudes
            data_residual = (prediction_local - processed) / sigma
            smooth = regularization * (d2 @ candidate) if d2.size else np.empty(0)
            if bayesian:
                prior = 0.05 * (candidate - theta)
                return np.concatenate((data_residual, smooth, prior))
            return np.concatenate((data_residual, smooth))

        if algorithm == "Trust-region least squares":
            fit_result = least_squares(
                residual_vector,
                theta,
                bounds=(-40.0, 2.0),
                method="trf",
                loss=fit_settings.robust_loss,
                ftol=fit_settings.tolerance,
                xtol=fit_settings.tolerance,
                gtol=fit_settings.tolerance,
                max_nfev=int(fit_settings.max_iterations),
            )
            theta = np.asarray(fit_result.x, dtype=float)
            success = bool(fit_result.success)
            message = str(fit_result.message)
            evaluations = int(fit_result.nfev)
        elif algorithm == "Nelder–Mead":

            def objective(candidate: np.ndarray) -> float:
                residual = residual_vector(candidate)
                return float(np.dot(residual, residual))

            fit_result = minimize(
                objective,
                theta,
                method="Nelder-Mead",
                options={
                    "maxiter": int(fit_settings.max_iterations),
                    "xatol": float(fit_settings.tolerance),
                    "fatol": float(fit_settings.tolerance),
                    "adaptive": True,
                },
            )
            theta = np.asarray(fit_result.x, dtype=float)
            success = bool(fit_result.success)
            message = str(fit_result.message)
            evaluations = int(getattr(fit_result, "nfev", 0))
        elif algorithm == "Bayesian MAP":

            def negative_log_posterior(candidate: np.ndarray) -> float:
                residual = residual_vector(candidate, bayesian=True)
                return 0.5 * float(np.dot(residual, residual))

            fit_result = minimize(
                negative_log_posterior,
                theta,
                method="L-BFGS-B",
                bounds=[(-40.0, 2.0)] * p,
                options={
                    "maxiter": int(fit_settings.max_iterations),
                    "ftol": float(fit_settings.tolerance),
                    "gtol": float(fit_settings.tolerance),
                    "maxls": 50,
                },
            )
            theta = np.asarray(fit_result.x, dtype=float)
            success = bool(fit_result.success)
            message = str(fit_result.message)
            evaluations = int(getattr(fit_result, "nfev", 0))
        else:
            raise ValueError(f"Unknown PDSP fitting algorithm: {algorithm}")

        amplitudes = np.exp(np.clip(theta, -40.0, 2.0))
        prediction = model_matrix @ amplitudes
        sigma_new = _effective_sigma(
            q,
            prediction,
            measured_sigma,
            d_q,
            fit_settings.use_d_intensity,
            fit_settings.use_d_q,
            warnings,
        )
        relative = float(
            np.linalg.norm(sigma_new - sigma) / max(np.linalg.norm(sigma), 1.0e-30)
        )
        sigma = sigma_new
        if relative < 1.0e-3:
            break

    amplitudes = np.exp(np.clip(theta, -40.0, 2.0))
    prediction = model_matrix @ amplitudes
    weighted = (processed - prediction) / sigma
    jacobian = (model_matrix * amplitudes[None, :]) / sigma[:, None]
    if d2.size and smoothness > 0:
        jacobian_augmented = np.vstack((jacobian, math.sqrt(smoothness) * d2))
    else:
        jacobian_augmented = jacobian
    hessian = jacobian_augmented.T @ jacobian_augmented
    if algorithm == "Bayesian MAP":
        hessian += np.eye(p) * 0.05**2
    covariance = np.linalg.pinv(hessian, rcond=1.0e-12)
    dof = max(int(q.size - p), 1)
    chi_square = float(np.sum(weighted**2))
    reduced = chi_square / dof
    if algorithm != "Bayesian MAP":
        covariance *= max(reduced, 1.0e-12)

    statistics = {
        "success": bool(success),
        "message": message,
        "function_evaluations": evaluations,
        "parameters": int(p),
        "degrees_of_freedom": int(dof),
        "chi_square": chi_square,
        "reduced_chi_squared": reduced,
        "resolution_weight_iterations": int(_outer + 1),
    }
    return amplitudes, theta, covariance, statistics, sigma


def _fit_statistics(
    observed: np.ndarray,
    predicted: np.ndarray,
    sigma: np.ndarray,
    n_parameters: int,
) -> dict[str, float]:
    residual = observed - predicted
    n = int(observed.size)
    rss = float(np.sum(residual**2))
    weighted_rss = float(np.sum((residual / sigma) ** 2))
    tss = float(np.sum((observed - np.mean(observed)) ** 2))
    r2 = 1.0 - rss / tss if tss > np.finfo(float).eps else float("nan")
    dof = max(n - n_parameters, 1)
    adjusted = 1.0 - (1.0 - r2) * (n - 1) / dof if np.isfinite(r2) else float("nan")
    safe_rss = max(rss / max(n, 1), np.finfo(float).tiny)
    aic = n * math.log(safe_rss) + 2 * n_parameters
    bic = n * math.log(safe_rss) + n_parameters * math.log(max(n, 1))
    differences = np.diff(residual)
    durbin_watson = float(np.sum(differences**2) / rss) if rss > 0 else float("nan")
    return {
        "n_observations": float(n),
        "degrees_of_freedom": float(dof),
        "rss": rss,
        "weighted_rss": weighted_rss,
        "rmse_cm-1": float(math.sqrt(rss / max(n, 1))),
        "mae_cm-1": float(np.mean(np.abs(residual))),
        "r_squared": r2,
        "adjusted_r_squared": adjusted,
        "chi_square": weighted_rss,
        "reduced_chi_squared": weighted_rss / dof,
        "aic": float(aic),
        "bic": float(bic),
        "durbin_watson": durbin_watson,
    }


def _summary_from_distribution(
    radius_nm: np.ndarray,
    radius_edges_nm: np.ndarray,
    phi_bin: np.ndarray,
    contrast_A2: float,
    density1: float,
    density2: float,
    *,
    model_name: str = CLASSIC_SPHERE,
    aspect_ratio: float = 1.0,
    secondary_aspect_ratio: float = 1.0,
    distribution_basis: str = DISTRIBUTION_BASIS_RADIUS,
) -> tuple[dict[str, float | str], dict[str, np.ndarray]]:
    geometry = geometry_arrays(
        model_name,
        radius_nm,
        aspect_ratio,
        secondary_aspect_ratio,
    )
    volume_A3 = geometry.volume_A3
    surface_A2 = geometry.surface_A2
    number_density_A3 = np.divide(
        phi_bin, volume_A3, out=np.zeros_like(phi_bin), where=volume_A3 > 0
    )
    number_density_cm3 = number_density_A3 / ANGSTROM3_TO_CM3
    number_probability = number_density_A3 / max(
        float(np.sum(number_density_A3)), np.finfo(float).eps
    )
    total_phi = float(np.sum(phi_bin))
    basis_scale = _basis_scale(distribution_basis)
    selected_size_nm = np.asarray(radius_nm, dtype=float) * basis_scale
    selected_edges_nm = np.asarray(radius_edges_nm, dtype=float) * basis_scale

    widths_nm = np.diff(radius_edges_nm)
    log_widths = np.diff(np.log10(radius_edges_nm))
    differential_volume = np.divide(
        phi_bin, widths_nm, out=np.zeros_like(phi_bin), where=widths_nm > 0
    )
    logarithmic_volume = np.divide(
        phi_bin, log_widths, out=np.zeros_like(phi_bin), where=log_widths > 0
    )
    cumulative_volume = np.cumsum(phi_bin)

    area_density_bin_A_inv = number_density_A3 * surface_A2
    area_total_A_inv = float(np.sum(area_density_bin_A_inv))
    area_distribution = np.divide(
        area_density_bin_A_inv,
        widths_nm,
        out=np.zeros_like(phi_bin),
        where=widths_nm > 0,
    )
    log_area_distribution = np.divide(
        area_density_bin_A_inv,
        log_widths,
        out=np.zeros_like(phi_bin),
        where=log_widths > 0,
    )
    selected_differential_volume = differential_volume / basis_scale
    selected_area_distribution = area_distribution / basis_scale
    cumulative_area = np.cumsum(area_density_bin_A_inv)
    cumulative_area_fraction = (
        cumulative_area / cumulative_area[-1]
        if cumulative_area.size and cumulative_area[-1] > 0
        else cumulative_area
    )

    iq0_bin = contrast_A2**2 * phi_bin * volume_A3 * ANGSTROM_INV_TO_CM_INV
    iq0_total = float(np.sum(iq0_bin))
    volume_weight = phi_bin / max(total_phi, np.finfo(float).eps)
    area_weight = area_density_bin_A_inv / max(area_total_A_inv, np.finfo(float).eps)
    mean_radius_number = float(np.sum(radius_nm * number_probability))
    mean_radius_volume = float(np.sum(radius_nm * volume_weight))
    mean_radius_area = float(np.sum(radius_nm * area_weight))
    mode_radius_number = float(radius_nm[int(np.argmax(number_probability))])
    mode_radius_volume = float(radius_nm[int(np.argmax(logarithmic_volume))])
    mode_radius_area = float(radius_nm[int(np.argmax(log_area_distribution))])
    mean_particle_volume_A3 = float(np.sum(number_probability * volume_A3))
    mean_particle_area_A2 = float(np.sum(number_probability * surface_A2))

    one_minus_phi = max(1.0 - total_phi, np.finfo(float).eps)
    pore_volume_cm3_g = total_phi / (density1 * one_minus_phi)
    area_per_bulk_volume_m2_cm3 = area_total_A_inv * 1.0e4
    ssa_phase1 = area_total_A_inv * 1.0e4 / (density1 * one_minus_phi)
    ssa_phase2 = (
        area_total_A_inv * 1.0e4 / max(density2 * total_phi, np.finfo(float).eps)
    )
    bulk_density = density1 * one_minus_phi + density2 * total_phi
    phase2_mass_fraction = density2 * total_phi / max(bulk_density, np.finfo(float).eps)
    phase2_mass_per_phase1_mass = density2 * total_phi / (density1 * one_minus_phi)

    # IUPAC micro/meso/macro classes refer to pore width, i.e. the smallest pore
    # dimension, which for non-spherical shapes is smaller than the equivalent-sphere
    # diameter.
    width_nm = pore_width_nm(model_name, radius_nm, aspect_ratio, secondary_aspect_ratio)
    micro = width_nm < 2.0
    meso = (width_nm >= 2.0) & (width_nm <= 50.0)
    macro = width_nm > 50.0

    def portion(values: np.ndarray, selected: np.ndarray) -> float:
        denominator = float(np.sum(values))
        return float(np.sum(values[selected]) / denominator) if denominator > 0 else 0.0

    def weighted_quantile(
        values: np.ndarray, weights: np.ndarray, probability: float
    ) -> float:
        valid = np.isfinite(values) & np.isfinite(weights) & (weights >= 0)
        if not np.any(valid):
            return float("nan")
        ordered = np.argsort(values[valid])
        x = np.asarray(values[valid][ordered], dtype=float)
        w = np.asarray(weights[valid][ordered], dtype=float)
        total = float(np.sum(w))
        if total <= 0:
            return float("nan")
        cumulative = np.cumsum(w) / total
        return float(np.interp(float(probability), cumulative, x))

    results: dict[str, float | str] = {
        "model_name": model_name,
        "model_provenance": MODEL_PROVENANCE.get(model_name, ""),
        "distribution_basis": distribution_basis,
        "geometry_surface_area_method": geometry.geometry_note,
        "aspect_ratio": float(aspect_ratio),
        "secondary_aspect_ratio": float(secondary_aspect_ratio),
        "phase2_volume_fraction": total_phi,
        "porosity": total_phi,
        "phase1_volume_fraction": 1.0 - total_phi,
        "pore_volume_cm3_g_phase1": pore_volume_cm3_g,
        "interfacial_area_density_m2_cm3_bulk": area_per_bulk_volume_m2_cm3,
        "specific_surface_area_m2_g_phase1": ssa_phase1,
        "specific_surface_area_m2_g_phase2": ssa_phase2,
        "bulk_density_g_cm3": bulk_density,
        "phase2_mass_fraction": phase2_mass_fraction,
        "phase2_mass_per_phase1_mass_g_g": phase2_mass_per_phase1_mass,
        "IQ0_cm-1": iq0_total,
        "mean_equivalent_radius_number_nm": mean_radius_number,
        "mean_equivalent_radius_volume_nm": mean_radius_volume,
        "mean_equivalent_radius_area_nm": mean_radius_area,
        "mean_equivalent_diameter_number_nm": 2.0 * mean_radius_number,
        "mean_equivalent_diameter_volume_nm": 2.0 * mean_radius_volume,
        "mean_equivalent_diameter_area_nm": 2.0 * mean_radius_area,
        "mean_selected_size_number_nm": basis_scale * mean_radius_number,
        "mean_selected_size_volume_nm": basis_scale * mean_radius_volume,
        "mean_selected_size_area_nm": basis_scale * mean_radius_area,
        "mean_radius_number_nm": mean_radius_number,
        "mean_radius_volume_nm": mean_radius_volume,
        "mean_radius_area_nm": mean_radius_area,
        "mode_equivalent_radius_number_nm": mode_radius_number,
        "mode_equivalent_radius_volume_nm": mode_radius_volume,
        "mode_equivalent_radius_area_nm": mode_radius_area,
        "mode_equivalent_diameter_number_nm": 2.0 * mode_radius_number,
        "mode_equivalent_diameter_volume_nm": 2.0 * mode_radius_volume,
        "mode_equivalent_diameter_area_nm": 2.0 * mode_radius_area,
        "mode_selected_size_number_nm": basis_scale * mode_radius_number,
        "mode_selected_size_volume_nm": basis_scale * mode_radius_volume,
        "mode_selected_size_area_nm": basis_scale * mode_radius_area,
        "mode_radius_number_nm": mode_radius_number,
        "mode_radius_volume_nm": mode_radius_volume,
        "mode_radius_area_nm": mode_radius_area,
        "mean_particle_volume_nm3": mean_particle_volume_A3 / 1000.0,
        "mean_particle_surface_area_nm2": mean_particle_area_A2 / 100.0,
        "minimum_equivalent_radius_nm": float(radius_edges_nm[0]),
        "maximum_equivalent_radius_nm": float(radius_edges_nm[-1]),
        "minimum_radius_nm": float(radius_edges_nm[0]),
        "maximum_radius_nm": float(radius_edges_nm[-1]),
        "minimum_equivalent_diameter_nm": float(2.0 * radius_edges_nm[0]),
        "maximum_equivalent_diameter_nm": float(2.0 * radius_edges_nm[-1]),
        "minimum_selected_size_nm": float(selected_edges_nm[0]),
        "maximum_selected_size_nm": float(selected_edges_nm[-1]),
        "pore_class_size_basis": "pore width (smallest pore dimension)",
        "micro_volume_fraction_of_phase2": portion(phi_bin, micro),
        "meso_volume_fraction_of_phase2": portion(phi_bin, meso),
        "macro_volume_fraction_of_phase2": portion(phi_bin, macro),
        "micro_area_fraction": portion(area_density_bin_A_inv, micro),
        "meso_area_fraction": portion(area_density_bin_A_inv, meso),
        "macro_area_fraction": portion(area_density_bin_A_inv, macro),
        "total_number_density_cm-3": float(np.sum(number_density_cm3)),
    }
    for label, weights in (
        ("number", number_probability),
        ("volume", volume_weight),
        ("area", area_weight),
    ):
        for percentile, probability in (
            (5, 0.05),
            (25, 0.25),
            (50, 0.50),
            (75, 0.75),
            (95, 0.95),
        ):
            radius_quantile = weighted_quantile(radius_nm, weights, probability)
            results[f"q{percentile:02d}_equivalent_radius_{label}_nm"] = radius_quantile
            results[f"q{percentile:02d}_equivalent_diameter_{label}_nm"] = (
                2.0 * radius_quantile
            )
            results[f"q{percentile:02d}_selected_size_{label}_nm"] = (
                basis_scale * radius_quantile
            )
    for key, values in geometry.dimensions_nm.items():
        results[f"mean_{key}_number_weighted"] = float(
            np.sum(number_probability * values)
        )
        results[f"mean_{key}_volume_weighted"] = float(np.sum(volume_weight * values))

    arrays = {
        "number_probability": number_probability,
        "number_density_cm3": number_density_cm3,
        "selected_size_nm": selected_size_nm,
        "selected_size_edges_nm": selected_edges_nm,
        "differential_volume": differential_volume,
        "differential_volume_selected": selected_differential_volume,
        "logarithmic_volume": logarithmic_volume,
        "cumulative_volume": cumulative_volume,
        "area_density_per_nm": area_distribution,
        "area_density_selected_per_nm": selected_area_distribution,
        "logarithmic_area": log_area_distribution,
        "cumulative_area_fraction": cumulative_area_fraction,
        "iq0_bin": iq0_bin,
        "particle_volume_A3": volume_A3,
        "particle_surface_A2": surface_A2,
        **geometry.dimensions_nm,
    }
    return results, arrays


def _size_range_diagnostics(
    q: np.ndarray,
    settings: PDSPModelSettings,
    radius_edges_nm: np.ndarray,
    phi_bin: np.ndarray,
) -> tuple[dict[str, Any], list[str]]:
    details = _resolve_size_range(q, settings)
    warnings: list[str] = []
    auto_min = float(details["automatic_radius_minimum_nm"])
    auto_max = float(details["automatic_radius_maximum_nm"])
    resolved_min = float(details["resolved_radius_minimum_nm"])
    resolved_max = float(details["resolved_radius_maximum_nm"])
    if not bool(details["minimum_is_automatic"]) and resolved_min > 3.0 * auto_min:
        warnings.append(
            "The manually entered minimum size may exclude smaller structures accessible at the retained Q maximum."
        )
    if not bool(details["maximum_is_automatic"]) and resolved_max < auto_max / 3.0:
        warnings.append(
            "The manually entered maximum size may exclude larger structures accessible at the retained Q minimum."
        )
    if not bool(details["minimum_is_automatic"]) and resolved_min < auto_min / 20.0:
        warnings.append(
            "The manually entered minimum size is far below the nominal Q sensitivity and may be weakly constrained."
        )
    if not bool(details["maximum_is_automatic"]) and resolved_max > 20.0 * auto_max:
        warnings.append(
            "The manually entered maximum size is far above the nominal Q sensitivity and may be weakly constrained."
        )

    phi = np.asarray(phi_bin, dtype=float)
    total = max(float(np.sum(phi)), np.finfo(float).eps)
    edge_count = max(2, math.ceil(phi.size * 0.05))
    lower_mass = float(np.sum(phi[:edge_count]) / total)
    upper_mass = float(np.sum(phi[-edge_count:]) / total)
    mode_index = int(np.argmax(phi)) if phi.size else 0
    mode_near_lower = mode_index < edge_count
    mode_near_upper = mode_index >= max(phi.size - edge_count, 0)
    if lower_mass > 0.05:
        warnings.append(
            "More than 5% of the fitted volume fraction lies at the lower size boundary; consider expanding the range."
        )
    if upper_mass > 0.05:
        warnings.append(
            "More than 5% of the fitted volume fraction lies at the upper size boundary; consider expanding the range."
        )
    if mode_near_lower or mode_near_upper:
        side = "lower" if mode_near_lower else "upper"
        warnings.append(
            f"The fitted distribution mode lies close to the {side} size boundary; the modal size may be boundary-controlled."
        )
    details.update(
        {
            "resolved_radius_edges_nm": [
                float(radius_edges_nm[0]),
                float(radius_edges_nm[-1]),
            ],
            "resolved_selected_edges_nm": [
                float(radius_edges_nm[0] * _basis_scale(settings.distribution_basis)),
                float(radius_edges_nm[-1] * _basis_scale(settings.distribution_basis)),
            ],
            "lower_boundary_volume_fraction": lower_mass,
            "upper_boundary_volume_fraction": upper_mass,
            "mode_bin_index": mode_index,
            "mode_near_lower_boundary": mode_near_lower,
            "mode_near_upper_boundary": mode_near_upper,
        }
    )
    return details, warnings


def _expanded_size_range_diagnostic(
    prepared: PreparedPDSPData,
    model_settings: PDSPModelSettings,
    fit_settings: PDSPFitSettings,
    *,
    model_name: str,
    aspect_ratio: float,
    secondary_aspect_ratio: float,
    contrast: float,
    original_fitted: np.ndarray,
    original_results: dict[str, Any],
    selected_initial_exponent: float,
) -> dict[str, Any]:
    resolved = _resolve_size_range(prepared.q, model_settings)
    scale = _basis_scale(model_settings.distribution_basis)
    expanded_radius_min = float(resolved["resolved_radius_minimum_nm"]) / 1.5
    expanded_radius_max = float(resolved["resolved_radius_maximum_nm"]) * 1.5
    expanded_settings = replace(
        model_settings,
        radius_min_nm=expanded_radius_min * scale,
        radius_max_nm=expanded_radius_max * scale,
        initial_distribution_mode="Fractal-based",
        initial_fractal_dimension=float(selected_initial_exponent),
    )
    radius_nm, radius_edges_nm = _radius_grid(prepared.q, expanded_settings)
    radius_A = radius_nm * NM_TO_ANGSTROM
    radius_edges_A = radius_edges_nm * NM_TO_ANGSTROM
    if model_name == ANALYTICAL_SPHERE:
        kernel = analytical_sphere_bin_kernel(prepared.q, radius_edges_A, contrast)
    else:
        kernel = midpoint_kernel(
            model_name,
            prepared.q,
            radius_A,
            contrast,
            aspect_ratio,
            secondary_aspect_ratio,
            int(model_settings.orientation_order),
            int(model_settings.azimuth_order),
        )
    basis = _hat_basis(np.log(radius_nm), int(model_settings.basis_functions))
    model_matrix = kernel @ basis
    diagnostic_fit_settings = replace(
        fit_settings,
        max_iterations=min(max(int(fit_settings.max_iterations), 100), 600),
        posterior_draws=min(max(int(fit_settings.posterior_draws), 20), 60),
    )
    local_warnings: list[str] = []
    amplitudes, _theta, _covariance, statistics, _sigma, initialisation = (
        _fit_distribution_with_initialisation(
            prepared.q,
            prepared.processed_intensity,
            prepared.processed_uncertainty,
            prepared.d_q,
            model_matrix,
            radius_nm,
            basis,
            expanded_settings,
            diagnostic_fit_settings,
            local_warnings,
            qualify_sensitivity=False,
        )
    )
    phi = basis @ amplitudes
    fitted = kernel @ phi
    expanded_results, _arrays = _summary_from_distribution(
        radius_nm,
        radius_edges_nm,
        phi,
        contrast,
        float(original_results.get("phase1_density_g_cm3", 1.0)),
        float(original_results.get("phase2_density_g_cm3", 1.0)),
        model_name=model_name,
        aspect_ratio=aspect_ratio,
        secondary_aspect_ratio=secondary_aspect_ratio,
        distribution_basis=model_settings.distribution_basis,
    )
    original_porosity = max(
        float(original_results.get("porosity", 0.0)), np.finfo(float).eps
    )
    expanded_porosity = float(expanded_results.get("porosity", 0.0))
    original_mode = max(
        float(original_results.get("mode_selected_size_volume_nm", 0.0)),
        np.finfo(float).eps,
    )
    expanded_mode = float(expanded_results.get("mode_selected_size_volume_nm", 0.0))
    curve_change = float(
        np.linalg.norm(np.asarray(fitted) - np.asarray(original_fitted))
        / max(np.linalg.norm(np.asarray(original_fitted)), np.finfo(float).eps)
    )
    porosity_change = abs(expanded_porosity - original_porosity) / original_porosity
    mode_change = abs(expanded_mode - original_mode) / original_mode
    material = bool(curve_change > 0.03 or porosity_change > 0.10 or mode_change > 0.20)
    return {
        "expanded_selected_minimum_nm": expanded_radius_min * scale,
        "expanded_selected_maximum_nm": expanded_radius_max * scale,
        "relative_curve_change": curve_change,
        "relative_porosity_change": porosity_change,
        "relative_mode_change": mode_change,
        "material_change": material,
        "expanded_fit_chi_square": float(statistics.get("chi_square", float("nan"))),
        "expanded_initialisation": initialisation,
        "warnings": local_warnings,
    }


def _fractal_statistics(
    radius_nm: np.ndarray, number_probability: np.ndarray
) -> dict[str, float]:
    valid = (
        np.isfinite(number_probability)
        & (number_probability > 0)
        & np.isfinite(radius_nm)
        & (radius_nm > 0)
    )
    indices = np.flatnonzero(valid)
    if indices.size < 5:
        return {
            "fitted_fractal_dimension": float("nan"),
            "number_distribution_slope": float("nan"),
        }
    start = indices.size // 10
    stop = indices.size - start
    selected = indices[start:stop]
    x = np.log(radius_nm[selected])
    y = np.log(number_probability[selected])
    slope, intercept = np.polyfit(x, y, 1)
    return {
        "fitted_fractal_dimension": float(-slope - 1.0),
        "number_distribution_slope": float(slope),
        "number_distribution_intercept": float(intercept),
    }


@dataclass
class _JointAspectContext:
    profile: SANSProfile
    prepared: PreparedPDSPData
    radius_nm: np.ndarray
    radius_edges_nm: np.ndarray
    radius_A: np.ndarray
    radius_edges_A: np.ndarray
    contrast: float
    density1: float
    density2: float
    basis: np.ndarray


def _aspect_parameter_count(model_name: str) -> int:
    name = normalize_model_name(model_name)
    if name in {CLASSIC_SPHERE, ANALYTICAL_SPHERE}:
        return 0
    if name in {SPHEROID, CYLINDER}:
        return 1
    if name in {TRIAXIAL, SHALE_PORE}:
        return 2
    raise ValueError(f"Unknown model selection: {model_name}")


def _sigmoid(value: np.ndarray | float) -> np.ndarray | float:
    values = np.asarray(value, dtype=float)
    clipped = np.clip(values, -40.0, 40.0)
    result = 1.0 / (1.0 + np.exp(-clipped))
    return float(result) if result.ndim == 0 else result


def _logit(value: float) -> float:
    clipped = min(max(float(value), 1.0e-8), 1.0 - 1.0e-8)
    return math.log(clipped / (1.0 - clipped))


def _encode_aspect_parameters(
    model_name: str,
    aspect_ratio: float,
    secondary_aspect_ratio: float,
) -> np.ndarray:
    count = _aspect_parameter_count(model_name)
    if count == 0:
        return np.empty(0, dtype=float)
    if count == 1:
        return np.array([math.log(float(aspect_ratio))], dtype=float)
    minimum = 0.01
    b_ratio = min(max(float(aspect_ratio), minimum + 1.0e-6), 1.0 - 1.0e-6)
    c_ratio = min(
        max(float(secondary_aspect_ratio), minimum + 1.0e-8), b_ratio - 1.0e-8
    )
    b_fraction = (b_ratio - minimum) / (1.0 - minimum)
    c_fraction = (c_ratio - minimum) / max(b_ratio - minimum, 1.0e-8)
    return np.array([_logit(b_fraction), _logit(c_fraction)], dtype=float)


def _decode_aspect_parameters(
    model_name: str,
    parameters: np.ndarray,
) -> tuple[float, float]:
    count = _aspect_parameter_count(model_name)
    if count == 0:
        return 1.0, 1.0
    values = np.asarray(parameters, dtype=float)
    if values.size != count:
        raise ValueError("Aspect-ratio parameter vector has the wrong size.")
    if count == 1:
        return float(math.exp(float(values[0]))), 1.0
    minimum = 0.01
    b_ratio = minimum + (1.0 - minimum) * float(_sigmoid(values[0]))
    c_ratio = minimum + (b_ratio - minimum) * float(_sigmoid(values[1]))
    return b_ratio, c_ratio


def _aspect_parameter_bounds(
    model_name: str,
    initial_primary: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    count = _aspect_parameter_count(model_name)
    if count == 0:
        return np.empty(0, dtype=float), np.empty(0, dtype=float)
    if count == 1:
        initial = float(initial_primary)
        if initial < 0.95:
            physical_lower, physical_upper = 0.02, 1.0
        elif initial > 1.05:
            physical_lower, physical_upper = 1.0, 50.0
        else:
            physical_lower, physical_upper = 0.10, 10.0
        return np.array([math.log(physical_lower)]), np.array(
            [math.log(physical_upper)]
        )
    return np.full(2, -10.0), np.full(2, 10.0)


def _prepare_joint_context(
    profile: SANSProfile,
    preprocessing: PDSPPreprocessingSettings,
    model_settings: PDSPModelSettings,
) -> _JointAspectContext:
    if profile.sld1_1e6_a2 is None or profile.sld2_1e6_a2 is None:
        raise ValueError("SLD1 and SLD2 are required for form-factor fitting.")
    if profile.density1_g_cm3 is None or profile.density2_g_cm3 is None:
        raise ValueError(
            "Phase-1 and phase-2 densities are required for quantitative results."
        )
    density1 = float(profile.density1_g_cm3)
    density2 = float(profile.density2_g_cm3)
    if (
        not np.isfinite(density1)
        or density1 <= 0
        or not np.isfinite(density2)
        or density2 <= 0
    ):
        raise ValueError("Phase densities must be positive finite values in g/cm³.")
    prepared = prepare_pdsp_data(profile, preprocessing)
    radius_nm, radius_edges_nm = _radius_grid(prepared.q, model_settings)
    contrast = abs(float(profile.sld1_1e6_a2) - float(profile.sld2_1e6_a2)) * 1.0e-6
    if contrast <= np.finfo(float).eps:
        raise ValueError("The SLD contrast between phases 1 and 2 is zero.")
    return _JointAspectContext(
        profile=profile,
        prepared=prepared,
        radius_nm=radius_nm,
        radius_edges_nm=radius_edges_nm,
        radius_A=radius_nm * NM_TO_ANGSTROM,
        radius_edges_A=radius_edges_nm * NM_TO_ANGSTROM,
        contrast=contrast,
        density1=density1,
        density2=density2,
        basis=_hat_basis(np.log(radius_nm), int(model_settings.basis_functions)),
    )


def _joint_kernel(
    context: _JointAspectContext,
    model_settings: PDSPModelSettings,
    aspect_parameters: np.ndarray,
) -> tuple[np.ndarray, float, float]:
    model_name = normalize_model_name(model_settings.model_name)
    primary, secondary = _decode_aspect_parameters(model_name, aspect_parameters)
    kernel = midpoint_kernel(
        model_name,
        context.prepared.q,
        context.radius_A,
        context.contrast,
        primary,
        secondary,
        int(model_settings.orientation_order),
        int(model_settings.azimuth_order),
    )
    return kernel, primary, secondary


def _conditional_distribution_fit(
    context: _JointAspectContext,
    model_settings: PDSPModelSettings,
    fit_settings: PDSPFitSettings,
    aspect_parameters: np.ndarray,
    *,
    qualify_initialisation: bool = False,
) -> dict[str, Any]:
    kernel, primary, secondary = _joint_kernel(
        context, model_settings, aspect_parameters
    )
    model_matrix = kernel @ context.basis
    local_warnings: list[str] = []
    amplitudes, theta, covariance, statistics, sigma, initialisation = (
        _fit_distribution_with_initialisation(
            context.prepared.q,
            context.prepared.processed_intensity,
            context.prepared.processed_uncertainty,
            context.prepared.d_q,
            model_matrix,
            context.radius_nm,
            context.basis,
            model_settings,
            fit_settings,
            local_warnings,
            qualify_sensitivity=qualify_initialisation,
        )
    )
    phi = context.basis @ amplitudes
    prediction = kernel @ phi
    weighted_residuals = (context.prepared.processed_intensity - prediction) / sigma
    d2 = _second_difference(theta.size)
    if d2.size and float(model_settings.smoothness) > 0:
        scale = max(
            float(np.median(np.abs(context.prepared.processed_intensity / sigma))),
            1.0,
        )
        smooth_residuals = (
            math.sqrt(float(model_settings.smoothness)) * scale * (d2 @ theta)
        )
    else:
        smooth_residuals = np.empty(0, dtype=float)
    return {
        "kernel": kernel,
        "model_matrix": model_matrix,
        "primary": primary,
        "secondary": secondary,
        "amplitudes": amplitudes,
        "theta": theta,
        "conditional_covariance": covariance,
        "optimizer_statistics": statistics,
        "sigma": sigma,
        "phi": phi,
        "prediction": prediction,
        "weighted_residuals": weighted_residuals,
        "profiled_residuals": np.concatenate((-weighted_residuals, smooth_residuals)),
        "warnings": local_warnings,
        "initialisation": initialisation,
    }


def _profiled_aspect_fit(
    contexts: list[_JointAspectContext],
    model_settings: PDSPModelSettings,
    fit_settings: PDSPFitSettings,
) -> tuple[np.ndarray, list[dict[str, Any]], dict[str, Any]]:
    model_name = normalize_model_name(model_settings.model_name)
    initial_parameters = _encode_aspect_parameters(
        model_name,
        model_settings.aspect_ratio,
        model_settings.secondary_aspect_ratio,
    )
    lower, upper = _aspect_parameter_bounds(model_name, model_settings.aspect_ratio)
    cache: dict[tuple[float, ...], list[dict[str, Any]]] = {}

    def evaluate(candidate: np.ndarray) -> list[dict[str, Any]]:
        bounded = np.minimum(
            np.maximum(np.asarray(candidate, dtype=float), lower), upper
        )
        key = tuple(np.round(bounded, 11))
        if key not in cache:
            if len(cache) >= 320:
                cache.pop(next(iter(cache)))
            cache[key] = [
                _conditional_distribution_fit(
                    context, model_settings, fit_settings, bounded
                )
                for context in contexts
            ]
        return cache[key]

    def residual(candidate: np.ndarray, *, bayesian: bool = False) -> np.ndarray:
        fits = evaluate(candidate)
        values = [np.asarray(fit["profiled_residuals"], dtype=float) for fit in fits]
        if bayesian:
            values.append(
                0.12 * (np.asarray(candidate, dtype=float) - initial_parameters)
            )
        return np.concatenate(values)

    # Shape likelihoods can be multimodal because a flexible size distribution can
    # partially mimic geometry. A deterministic coarse survey prevents the local
    # optimizer from silently accepting the nearest starting-value basin.
    survey: list[np.ndarray] = [initial_parameters]
    if initial_parameters.size == 1:
        survey.extend(
            np.array([value], dtype=float)
            for value in np.linspace(float(lower[0]), float(upper[0]), 49)
        )
    elif initial_parameters.size == 2:
        for b_ratio in (0.25, 0.40, 0.55, 0.70, 0.82, 0.92, 0.98):
            for c_fraction in (0.10, 0.20, 0.30, 0.45, 0.65, 0.85):
                c_ratio = 0.01 + (b_ratio - 0.01) * c_fraction
                survey.append(_encode_aspect_parameters(model_name, b_ratio, c_ratio))
    survey_scores = [
        float(np.dot(residual(candidate), residual(candidate))) for candidate in survey
    ]
    best_index = int(np.argmin(survey_scores))
    start_parameters = np.asarray(survey[best_index], dtype=float)

    def profiled_objective(candidate: np.ndarray) -> float:
        values = residual(
            np.asarray(candidate, dtype=float),
            bayesian=fit_settings.algorithm == "Bayesian MAP",
        )
        return float(np.dot(values, values))

    if start_parameters.size == 1:
        ordered = sorted(
            (float(candidate[0]), score)
            for candidate, score in zip(survey, survey_scores, strict=True)
        )
        values = [item[0] for item in ordered]
        scores = [item[1] for item in ordered]
        local_minima = [
            index
            for index in range(len(values))
            if (index == 0 or scores[index] <= scores[index - 1])
            and (index == len(values) - 1 or scores[index] <= scores[index + 1])
        ]
        candidates: list[tuple[float, float, bool, str, int]] = []
        for index in sorted(local_minima, key=lambda item: scores[item])[:6]:
            bracket_lower = values[max(index - 1, 0)]
            bracket_upper = values[min(index + 1, len(values) - 1)]
            if bracket_lower == bracket_upper:
                continue
            scalar = minimize_scalar(
                lambda value: profiled_objective(np.array([value], dtype=float)),
                bounds=(bracket_lower, bracket_upper),
                method="bounded",
                options={
                    "xatol": max(float(fit_settings.tolerance), 1.0e-8),
                    "maxiter": max(100, min(int(fit_settings.max_iterations), 700)),
                },
            )
            candidates.append(
                (
                    float(scalar.fun),
                    float(scalar.x),
                    bool(scalar.success),
                    str(scalar.message),
                    int(scalar.nfev),
                )
            )
        if not candidates:
            candidates.append(
                (
                    profiled_objective(start_parameters),
                    float(start_parameters[0]),
                    True,
                    "survey minimum",
                    0,
                )
            )
        best = min(candidates, key=lambda item: item[0])
        optimum = np.array([best[1]], dtype=float)
        success, message, evaluations = (
            best[2],
            best[3],
            sum(item[4] for item in candidates),
        )
        outer_method = "multibasin bounded scalar profile likelihood"
    else:
        ranked_starts = [
            np.asarray(survey[index], dtype=float)
            for index in np.argsort(survey_scores)[:3]
        ]
        candidates: list[tuple[float, np.ndarray, bool, str, int]] = []
        for start in ranked_starts:
            point = start.copy()
            evaluations_local = 0
            candidates.append(
                (profiled_objective(point), point.copy(), True, "survey candidate", 0)
            )
            for cycle in range(3):
                half_width = 1.2 / (cycle + 1)
                for dimension in (1, 0):
                    left = max(
                        float(lower[dimension]), float(point[dimension] - half_width)
                    )
                    right = min(
                        float(upper[dimension]), float(point[dimension] + half_width)
                    )
                    base_point = point.copy()
                    scalar = minimize_scalar(
                        lambda value, dim=dimension, base=base_point: profiled_objective(
                            np.array(
                                [value if i == dim else base[i] for i in range(2)],
                                dtype=float,
                            )
                        ),
                        bounds=(left, right),
                        method="bounded",
                        options={
                            "xatol": max(float(fit_settings.tolerance), 1.0e-8),
                            "maxiter": max(
                                80, min(int(fit_settings.max_iterations), 400)
                            ),
                        },
                    )
                    point[dimension] = float(scalar.x)
                    evaluations_local += int(scalar.nfev)
            candidates.append(
                (
                    profiled_objective(point),
                    point.copy(),
                    True,
                    "coordinate-profile convergence",
                    evaluations_local,
                )
            )
        best = min(candidates, key=lambda item: item[0])
        optimum = best[1]
        success, message, evaluations = (
            best[2],
            best[3],
            sum(item[4] for item in candidates),
        )
        outer_method = "multistart coordinate profile likelihood"

    final_fits = [
        _conditional_distribution_fit(
            context,
            model_settings,
            fit_settings,
            optimum,
            qualify_initialisation=True,
        )
        for context in contexts
    ]
    optimum_score = float(
        sum(
            np.dot(fit["profiled_residuals"], fit["profiled_residuals"])
            for fit in final_fits
        )
    )
    survey_physical = [
        _decode_aspect_parameters(model_name, np.asarray(candidate, dtype=float))
        for candidate in survey
    ]
    competition_threshold = optimum_score + max(9.0, 0.03 * max(optimum_score, 1.0))
    competing_basin = False
    for candidate, score in zip(survey, survey_scores, strict=True):
        distance = float(np.linalg.norm(np.asarray(candidate, dtype=float) - optimum))
        if score <= competition_threshold and distance > 0.35:
            competing_basin = True
            break
    details = {
        "success": success,
        "message": message,
        "aspect_function_evaluations": evaluations,
        "aspect_parameter_count": int(optimum.size),
        "profile_count": len(contexts),
        "deterministic_multistart_evaluations": len(survey),
        "outer_shape_optimizer": outer_method,
        "inner_distribution_optimizer": fit_settings.algorithm,
        "profile_likelihood_minimum": optimum_score,
        "profile_likelihood_competing_basin": competing_basin,
        "profile_likelihood_competition_threshold": competition_threshold,
        "profile_likelihood_survey": [
            {
                "primary_ratio": float(physical[0]),
                "secondary_ratio": float(physical[1]),
                "objective": float(score),
            }
            for physical, score in zip(survey_physical, survey_scores, strict=True)
        ],
        "parameterization": (
            "log(primary ratio)"
            if optimum.size == 1
            else "ordered logistic b/a and conditional logistic c/a"
        ),
        "bounds": {
            "transformed_lower": lower.tolist(),
            "transformed_upper": upper.tolist(),
            "axisymmetric_physical": (
                [float(math.exp(lower[0])), float(math.exp(upper[0]))]
                if optimum.size == 1
                else None
            ),
            "ordered_physical": "0.01 < c/a <= b/a < 1" if optimum.size == 2 else None,
        },
    }
    return optimum, final_fits, details


def _full_joint_covariance(
    contexts: list[_JointAspectContext],
    fits: list[dict[str, Any]],
    aspect_parameters: np.ndarray,
    model_settings: PDSPModelSettings,
    fit_settings: PDSPFitSettings,
) -> tuple[np.ndarray, list[np.ndarray], dict[str, Any]]:
    coefficient_count = int(model_settings.basis_functions)
    ratio_count = int(aspect_parameters.size)
    profile_count = len(contexts)
    total_parameters = profile_count * coefficient_count + ratio_count
    total_rows = sum(
        context.prepared.q.size + max(coefficient_count - 2, 0) for context in contexts
    )
    if fit_settings.algorithm == "Bayesian MAP":
        total_rows += total_parameters
    jacobian = np.zeros((total_rows, total_parameters), dtype=float)
    ratio_kernel_derivatives: list[np.ndarray] = [
        np.zeros(
            (ratio_count, context.prepared.q.size, context.radius_nm.size), dtype=float
        )
        for context in contexts
    ]
    row = 0
    smoothness = max(float(model_settings.smoothness), 0.0)
    for index, (context, fit) in enumerate(zip(contexts, fits, strict=True)):
        q_count = context.prepared.q.size
        theta = np.asarray(fit["theta"], dtype=float)
        amplitudes = np.exp(np.clip(theta, -40.0, 2.0))
        sigma = np.asarray(fit["sigma"], dtype=float)
        model_matrix = np.asarray(fit["model_matrix"], dtype=float)
        column = index * coefficient_count
        jacobian[row : row + q_count, column : column + coefficient_count] = (
            model_matrix * amplitudes[None, :]
        ) / sigma[:, None]
        for ratio_index in range(ratio_count):
            step = 2.0e-4 * max(1.0, abs(float(aspect_parameters[ratio_index])))
            plus = np.asarray(aspect_parameters, dtype=float).copy()
            minus = np.asarray(aspect_parameters, dtype=float).copy()
            plus[ratio_index] += step
            minus[ratio_index] -= step
            kernel_plus, _p1, _s1 = _joint_kernel(context, model_settings, plus)
            kernel_minus, _p2, _s2 = _joint_kernel(context, model_settings, minus)
            derivative = (kernel_plus - kernel_minus) / (2.0 * step)
            ratio_kernel_derivatives[index][ratio_index] = derivative
            prediction_derivative = derivative @ np.asarray(fit["phi"], dtype=float)
            jacobian[
                row : row + q_count, profile_count * coefficient_count + ratio_index
            ] = (prediction_derivative / sigma)
        row += q_count
        d2 = _second_difference(coefficient_count)
        if d2.size:
            scale = max(
                float(np.median(np.abs(context.prepared.processed_intensity / sigma))),
                1.0,
            )
            regularization = math.sqrt(smoothness) * scale
            jacobian[row : row + d2.shape[0], column : column + coefficient_count] = (
                regularization * d2
            )
            row += d2.shape[0]
    if fit_settings.algorithm == "Bayesian MAP":
        jacobian[row : row + total_parameters] = np.eye(total_parameters) * 0.05
        row += total_parameters
    jacobian = jacobian[:row]
    hessian = jacobian.T @ jacobian
    covariance = np.linalg.pinv(hessian, rcond=1.0e-11)
    global_chi_square = float(
        sum(np.sum(np.asarray(fit["weighted_residuals"]) ** 2) for fit in fits)
    )
    observations = int(sum(context.prepared.q.size for context in contexts))
    dof = max(observations - total_parameters, 1)
    reduced = global_chi_square / dof
    if fit_settings.algorithm != "Bayesian MAP":
        covariance *= max(reduced, 1.0e-12)
    details = {
        "global_joint_parameter_count": total_parameters,
        "global_joint_observations": observations,
        "global_joint_degrees_of_freedom": dof,
        "global_joint_chi_square": global_chi_square,
        "global_joint_reduced_chi_squared": reduced,
        "covariance_weighting": "effective dI+dQ weights frozen at the joint optimum",
    }
    return covariance, ratio_kernel_derivatives, details


def _correlation_from_covariance(covariance: np.ndarray) -> np.ndarray:
    standard = np.sqrt(np.maximum(np.diag(covariance), 0.0))
    denominator = standard[:, None] * standard[None, :]
    return np.divide(
        covariance,
        denominator,
        out=np.zeros_like(covariance),
        where=denominator > 0,
    )


def _attach_classic_outputs(profile: SANSProfile, analysis: PDSPAnalysis) -> None:
    """Add the MATSAS 2021 (R2025) scalar outputs (Eqs. 16-18, Table 2) to ``analysis.results``.

    They then appear in the text report, the batch summary and the Results tab like every other
    result. Failures never affect the fit itself.
    """
    try:
        from .pdsp_classic import classic_matsas_outputs, public_results

        scalars = classic_matsas_outputs(profile, analysis)["scalars"]
    except Exception as exc:  # noqa: BLE001
        analysis.results["pore_metrics_status"] = f"not available: {exc}"
        return
    for key, value in public_results(scalars).items():
        analysis.results.setdefault(key, value)


def fit_pdsp_profiles(
    profiles: list[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_settings: PDSPModelSettings,
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    """Fit one or more profiles with fixed, shared-global, or sample-specific shape ratios."""

    if not profiles:
        return []
    model_name = normalize_model_name(model_settings.model_name)
    _basis_scale(model_settings.distribution_basis)
    if model_settings.initial_distribution_mode not in INITIAL_DISTRIBUTION_OPTIONS:
        raise ValueError("Initialisation must be Automatic or Fractal-based.")
    mode = str(model_settings.aspect_ratio_mode)
    if mode not in {"Fixed", "Globally fitted", "Sample-specific"}:
        raise ValueError(f"Unknown aspect-ratio mode: {mode}")
    if _aspect_parameter_count(model_name) == 0 or mode == "Fixed":
        fixed = replace(
            model_settings, model_name=model_name, aspect_ratio_mode="Fixed"
        )
        return [
            fit_pdsp_profile(profile, preprocessing, fixed, fit_settings)
            for profile in profiles
        ]
    if mode == "Sample-specific" and len(profiles) > 1:
        analyses: list[PDSPAnalysis] = []
        for profile in profiles:
            analyses.extend(
                fit_pdsp_profiles(
                    [profile], preprocessing, model_settings, fit_settings
                )
            )
        return analyses

    contexts = [
        _prepare_joint_context(profile, preprocessing, model_settings)
        for profile in profiles
    ]
    aspect_parameters, fits, aspect_details = _profiled_aspect_fit(
        contexts,
        model_settings,
        fit_settings,
    )
    covariance, ratio_kernel_derivatives, covariance_details = _full_joint_covariance(
        contexts,
        fits,
        aspect_parameters,
        model_settings,
        fit_settings,
    )
    correlation = _correlation_from_covariance(covariance)
    coefficient_count = int(model_settings.basis_functions)
    ratio_count = int(aspect_parameters.size)
    primary, secondary = _decode_aspect_parameters(model_name, aspect_parameters)
    fitted_settings = replace(
        model_settings,
        model_name=model_name,
        aspect_ratio=primary,
        secondary_aspect_ratio=secondary,
        aspect_ratio_mode="Fixed",
    )
    base_analyses = [
        fit_pdsp_profile(context.profile, preprocessing, fitted_settings, fit_settings)
        for context in contexts
    ]

    rng = np.random.default_rng(int(fit_settings.random_seed))
    draws_count = min(max(int(fit_settings.posterior_draws), 100), 1200)
    mean_vector = np.concatenate(
        [np.asarray(fit["theta"], dtype=float) for fit in fits]
        + [np.asarray(aspect_parameters, dtype=float)]
    )
    try:
        draws = rng.multivariate_normal(
            mean_vector, covariance, size=draws_count, check_valid="ignore"
        )
    except np.linalg.LinAlgError:
        eigenvalues, eigenvectors = np.linalg.eigh((covariance + covariance.T) * 0.5)
        repaired = eigenvectors @ np.diag(np.maximum(eigenvalues, 0.0)) @ eigenvectors.T
        draws = rng.multivariate_normal(
            mean_vector, repaired, size=draws_count, check_valid="ignore"
        )

    analyses: list[PDSPAnalysis] = []
    all_parameter_names: list[str] = []
    for profile_index, context in enumerate(contexts):
        all_parameter_names.extend(
            f"{context.profile.name}:log_distribution_coefficient_{i + 1}"
            for i in range(coefficient_count)
        )
    ratio_names = (
        ["shared_log_aspect_ratio"]
        if ratio_count == 1
        else ["shared_ordered_b_over_a_parameter", "shared_ordered_c_over_b_parameter"]
    )
    all_parameter_names.extend(ratio_names)

    for profile_index, (context, fit, analysis) in enumerate(
        zip(contexts, fits, base_analyses, strict=True)
    ):
        coefficient_slice = slice(
            profile_index * coefficient_count, (profile_index + 1) * coefficient_count
        )
        ratio_slice = slice(
            len(contexts) * coefficient_count,
            len(contexts) * coefficient_count + ratio_count,
        )
        local_indices = list(
            range(coefficient_slice.start, coefficient_slice.stop)
        ) + list(range(ratio_slice.start, ratio_slice.stop))
        local_covariance = covariance[np.ix_(local_indices, local_indices)]
        local_correlation = correlation[np.ix_(local_indices, local_indices)]
        amplitudes = np.asarray(fit["amplitudes"], dtype=float)
        phi_bin = context.basis @ amplitudes
        fitted = np.asarray(fit["prediction"], dtype=float)
        effective_sigma = np.asarray(fit["sigma"], dtype=float)
        final_results, final_arrays = _summary_from_distribution(
            context.radius_nm,
            context.radius_edges_nm,
            phi_bin,
            context.contrast,
            context.density1,
            context.density2,
            model_name=model_name,
            aspect_ratio=primary,
            secondary_aspect_ratio=secondary,
            distribution_basis=model_settings.distribution_basis,
        )
        final_results.update(
            _fractal_statistics(context.radius_nm, final_arrays["number_probability"])
        )
        final_results.update(
            {
                "SLD_contrast_1e-6_A-2": abs(
                    float(context.profile.sld1_1e6_a2)
                    - float(context.profile.sld2_1e6_a2)
                ),
                "phase1_density_g_cm3": context.density1,
                "phase2_density_g_cm3": context.density2,
                "kernel_method": "Profiled joint size–aspect optimisation with deterministic orientation quadrature",
                "orientation_quadrature_order": int(model_settings.orientation_order),
                "azimuth_quadrature_order": int(model_settings.azimuth_order),
                "fitted_primary_aspect_ratio": primary,
                "fitted_secondary_aspect_ratio": secondary,
                "aspect_ratio_mode": mode,
                "initial_distribution_mode": model_settings.initial_distribution_mode,
                "initial_distribution_exponent_D0": float(
                    model_settings.initial_fractal_dimension
                ),
                "selected_initial_distribution_exponent_D0": float(
                    fit["initialisation"]["selected_initial_exponent_D0"]
                ),
            }
        )

        size_range_details, size_range_warnings = _size_range_diagnostics(
            context.prepared.q, model_settings, context.radius_edges_nm, phi_bin
        )
        final_results["size_range_mode"] = (
            "Automatic"
            if size_range_details["minimum_is_automatic"]
            and size_range_details["maximum_is_automatic"]
            else "Manual override"
        )
        final_results["resolved_size_minimum_nm"] = float(
            size_range_details["resolved_selected_minimum_nm"]
        )
        final_results["resolved_size_maximum_nm"] = float(
            size_range_details["resolved_selected_maximum_nm"]
        )
        final_results["automatic_reference_size_minimum_nm"] = float(
            size_range_details["automatic_selected_minimum_nm"]
        )
        final_results["automatic_reference_size_maximum_nm"] = float(
            size_range_details["automatic_selected_maximum_nm"]
        )

        profile_draws = draws[:, coefficient_slice]
        ratio_draws_transformed = draws[:, ratio_slice]
        ratio_lower, ratio_upper = _aspect_parameter_bounds(
            model_name, model_settings.aspect_ratio
        )
        ratio_draws_transformed = np.minimum(
            np.maximum(ratio_draws_transformed, ratio_lower[None, :]),
            ratio_upper[None, :],
        )
        coefficient_draws = np.exp(np.clip(profile_draws, -40.0, 2.0))
        phi_draws = coefficient_draws @ context.basis.T
        decoded = np.array(
            [
                _decode_aspect_parameters(model_name, row)
                for row in ratio_draws_transformed
            ],
            dtype=float,
        )
        physical = np.isfinite(phi_draws).all(axis=1) & (
            np.sum(phi_draws, axis=1) < 1.0
        )
        physical &= np.isfinite(decoded).all(axis=1)
        if np.count_nonzero(physical) >= 30:
            phi_draws = phi_draws[physical]
            decoded = decoded[physical]
            ratio_draws_transformed = ratio_draws_transformed[physical]
        base_prediction = phi_draws @ np.asarray(fit["kernel"], dtype=float).T
        prediction_draws = base_prediction.copy()
        delta_ratio = ratio_draws_transformed - aspect_parameters[None, :]
        for ratio_index in range(ratio_count):
            derivative_prediction = (
                phi_draws @ ratio_kernel_derivatives[profile_index][ratio_index].T
            )
            prediction_draws += (
                delta_ratio[:, ratio_index, None] * derivative_prediction
            )
        prediction_draws = np.maximum(prediction_draws, 0.0)
        phi_lower, phi_upper = np.nanpercentile(phi_draws, (2.5, 97.5), axis=0)
        fit_lower, fit_upper = np.nanpercentile(prediction_draws, (2.5, 97.5), axis=0)

        final_results["primary_aspect_ratio_uncertainty"] = float(
            np.std(decoded[:, 0], ddof=1)
        )
        final_results["primary_aspect_ratio_lower_95"] = float(
            np.percentile(decoded[:, 0], 2.5)
        )
        final_results["primary_aspect_ratio_upper_95"] = float(
            np.percentile(decoded[:, 0], 97.5)
        )
        if ratio_count == 2:
            final_results["secondary_aspect_ratio_uncertainty"] = float(
                np.std(decoded[:, 1], ddof=1)
            )
            final_results["secondary_aspect_ratio_lower_95"] = float(
                np.percentile(decoded[:, 1], 2.5)
            )
            final_results["secondary_aspect_ratio_upper_95"] = float(
                np.percentile(decoded[:, 1], 97.5)
            )

        propagated: dict[str, list[float]] = {
            key: []
            for key, value in final_results.items()
            if isinstance(value, (int, float))
        }
        propagation_limit = min(phi_draws.shape[0], 800)
        for draw_index in range(propagation_limit):
            draw_results, _draw_arrays = _summary_from_distribution(
                context.radius_nm,
                context.radius_edges_nm,
                phi_draws[draw_index],
                context.contrast,
                context.density1,
                context.density2,
                model_name=model_name,
                aspect_ratio=float(decoded[draw_index, 0]),
                secondary_aspect_ratio=float(decoded[draw_index, 1]),
                distribution_basis=model_settings.distribution_basis,
            )
            for key, values in propagated.items():
                value = draw_results.get(key)
                if isinstance(value, (int, float)) and np.isfinite(value):
                    values.append(float(value))
        for key, values in propagated.items():
            if len(values) >= 10:
                final_results[f"{key}_uncertainty"] = float(np.std(values, ddof=1))
                final_results[f"{key}_lower_95"] = float(np.percentile(values, 2.5))
                final_results[f"{key}_upper_95"] = float(np.percentile(values, 97.5))

        statistics = _fit_statistics(
            context.prepared.processed_intensity,
            fitted,
            effective_sigma,
            coefficient_count + ratio_count,
        )
        statistics.update(fit["optimizer_statistics"])
        statistics.update(aspect_details)
        statistics.update(covariance_details)
        n_observations = int(context.prepared.q.size)
        parameter_count = coefficient_count + ratio_count
        statistics["aicc"] = (
            float(
                statistics["aic"]
                + 2.0
                * parameter_count
                * (parameter_count + 1)
                / (n_observations - parameter_count - 1)
            )
            if n_observations > parameter_count + 1
            else float("inf")
        )
        off_diagonal = local_correlation - np.diag(np.diag(local_correlation))
        statistics["maximum_absolute_joint_parameter_correlation"] = float(
            np.max(np.abs(off_diagonal)) if off_diagonal.size else 0.0
        )
        size_aspect_block = local_correlation[:coefficient_count, coefficient_count:]
        statistics["maximum_absolute_size_aspect_correlation"] = float(
            np.max(np.abs(size_aspect_block)) if size_aspect_block.size else 0.0
        )
        try:
            range_sensitivity = _expanded_size_range_diagnostic(
                context.prepared,
                model_settings,
                fit_settings,
                model_name=model_name,
                aspect_ratio=primary,
                secondary_aspect_ratio=secondary,
                contrast=context.contrast,
                original_fitted=fitted,
                original_results=final_results,
                selected_initial_exponent=float(
                    fit["initialisation"]["selected_initial_exponent_D0"]
                ),
            )
            statistics["size_range_sensitivity"] = range_sensitivity
        except Exception as exc:  # noqa: BLE001
            range_sensitivity = {"available": False, "reason": str(exc)}
            statistics["size_range_sensitivity"] = range_sensitivity

        warnings = [
            warning
            for warning in analysis.warnings
            if "Aspect-ratio mode is recorded" not in warning
        ]
        warnings.extend(str(item) for item in fit.get("warnings", []))
        warnings.extend(size_range_warnings)
        if bool(range_sensitivity.get("material_change", False)):
            warnings.append(
                "The fitted result changes materially when the size bounds are expanded; "
                "treat boundary-dependent quantities as underidentified."
            )
        if range_sensitivity.get("available") is False:
            warnings.append(
                f"Expanded size-range sensitivity was unavailable: {range_sensitivity.get('reason', '')}"
            )
        if model_name in {TRIAXIAL, SHALE_PORE}:
            quadrature_warning = orientation_order_warning(
                model_name,
                int(model_settings.orientation_order),
                int(model_settings.azimuth_order),
            )
            if quadrature_warning:
                warnings.append(quadrature_warning)
        q_span = float(np.max(context.prepared.q) / np.min(context.prepared.q))
        if q_span < 30.0:
            warnings.append(
                "The retained Q range spans fewer than 1.5 decades; joint size–shape estimates may be underidentified."
            )
        relative_uncertainty = final_results["primary_aspect_ratio_uncertainty"] / max(
            primary, 1.0e-12
        )
        if relative_uncertainty > 0.5:
            warnings.append(
                "The primary aspect ratio has more than 50% relative uncertainty; report it as weakly identified."
            )
        if statistics["maximum_absolute_size_aspect_correlation"] > 0.95:
            warnings.append(
                "Size-distribution and aspect-ratio parameters are strongly correlated; morphology is not uniquely identified."
            )
        if bool(aspect_details.get("profile_likelihood_competing_basin")):
            warnings.append(
                "The profiled shape likelihood contains a separated competing basin; report the fitted aspect ratio as non-unique."
            )
        warnings = list(dict.fromkeys(warnings))

        analysis.model_name = model_name
        analysis.q = context.prepared.q.copy()
        analysis.measured_intensity = context.prepared.measured_intensity.copy()
        analysis.processed_intensity = context.prepared.processed_intensity.copy()
        analysis.processed_uncertainty = context.prepared.processed_uncertainty.copy()
        analysis.effective_uncertainty = effective_sigma
        analysis.fitted_intensity = fitted
        analysis.fitted_intensity_lower = fit_lower
        analysis.fitted_intensity_upper = fit_upper
        analysis.weighted_residuals = (
            context.prepared.processed_intensity - fitted
        ) / effective_sigma
        analysis.radius_nm = context.radius_nm
        analysis.radius_edges_nm = context.radius_edges_nm
        analysis.number_probability = final_arrays["number_probability"]
        analysis.number_density_cm3 = final_arrays["number_density_cm3"]
        analysis.volume_fraction_bin = phi_bin
        analysis.volume_fraction_lower = phi_lower
        analysis.volume_fraction_upper = phi_upper
        analysis.differential_volume_fraction_per_nm = final_arrays[
            "differential_volume"
        ]
        analysis.logarithmic_volume_distribution = final_arrays["logarithmic_volume"]
        analysis.cumulative_volume_fraction = final_arrays["cumulative_volume"]
        analysis.area_density_per_nm = final_arrays["area_density_per_nm"]
        analysis.logarithmic_area_distribution = final_arrays["logarithmic_area"]
        analysis.cumulative_area_fraction = final_arrays["cumulative_area_fraction"]
        analysis.iq0_bin_cm1 = final_arrays["iq0_bin"]
        analysis.results = final_results
        analysis.statistics = statistics
        model_record = asdict(model_settings)
        model_record.update(
            {
                "model_name": model_name,
                "aspect_ratio": primary,
                "secondary_aspect_ratio": secondary,
                "aspect_ratio_mode": mode,
            }
        )
        analysis.settings = {
            "preprocessing": asdict(preprocessing),
            "model": model_record,
            "fit": asdict(fit_settings),
            "preprocessing_details": context.prepared.details,
            "model_provenance": MODEL_PROVENANCE.get(model_name, ""),
            "distribution_convention": (
                "volume_fraction_bin is bin-integrated phase-2 volume fraction; "
                "number_probability is normalized after division by particle volume"
            ),
            "size_range": size_range_details,
            "initialisation": fit["initialisation"],
            "joint_aspect_fit": {
                "mode": mode,
                "profile_names": [item.profile.name for item in contexts],
                "parameter_names": all_parameter_names,
                "covariance": covariance.tolist(),
                "correlation": correlation.tolist(),
                "local_parameter_indices": local_indices,
                "local_covariance": local_covariance.tolist(),
                "local_correlation": local_correlation.tolist(),
                "uncertainty_method": (
                    "Laplace/Gaussian draws from the full joint size–shape covariance; "
                    "geometry is recomputed per draw and intensity uses a first-order ratio-kernel expansion."
                ),
                **aspect_details,
                **covariance_details,
            },
        }
        analysis.warnings = warnings
        context.profile.model_analysis = analysis
        _attach_classic_outputs(context.profile, analysis)
        analyses.append(analysis)
    return analyses


def fit_pdsp_profile(
    profile: SANSProfile,
    preprocessing: PDSPPreprocessingSettings,
    model_settings: PDSPModelSettings,
    fit_settings: PDSPFitSettings,
) -> PDSPAnalysis:
    normalized_name = normalize_model_name(model_settings.model_name)
    normalized_settings = replace(model_settings, model_name=normalized_name)
    if normalized_settings.aspect_ratio_mode != "Fixed":
        return fit_pdsp_profiles(
            [profile], preprocessing, normalized_settings, fit_settings
        )[0]
    model_settings = normalized_settings
    if profile.sld1_1e6_a2 is None or profile.sld2_1e6_a2 is None:
        raise ValueError("SLD1 and SLD2 are required for form-factor fitting.")
    if profile.density1_g_cm3 is None or profile.density2_g_cm3 is None:
        raise ValueError(
            "Phase-1 and phase-2 densities are required for quantitative results."
        )
    density1 = float(profile.density1_g_cm3)
    density2 = float(profile.density2_g_cm3)
    if (
        not np.isfinite(density1)
        or density1 <= 0
        or not np.isfinite(density2)
        or density2 <= 0
    ):
        raise ValueError("Phase densities must be positive finite values in g/cm³.")

    model_name = str(model_settings.model_name)
    if model_name not in MODEL_OPTIONS:
        raise ValueError(f"Unknown model selection: {model_name}")
    _basis_scale(model_settings.distribution_basis)
    if model_settings.initial_distribution_mode not in INITIAL_DISTRIBUTION_OPTIONS:
        raise ValueError("Initialisation must be Automatic or Fractal-based.")
    aspect_ratio = float(model_settings.aspect_ratio)
    secondary_aspect_ratio = float(model_settings.secondary_aspect_ratio)
    if not np.isfinite(aspect_ratio) or aspect_ratio <= 0:
        raise ValueError("Aspect ratio must be positive and finite.")
    if not np.isfinite(secondary_aspect_ratio) or secondary_aspect_ratio <= 0:
        raise ValueError("Secondary aspect ratio must be positive and finite.")
    if model_name in {
        "Polydisperse Triaxial Ellipsoid",
        "Polydisperse Rectangular Prism — Finite Shale Pore",
    } and not (0 < secondary_aspect_ratio <= aspect_ratio <= 1.0):
        raise ValueError("Ordered axis ratios must satisfy 0 < c/a ≤ b/a ≤ 1.")
    if (
        int(model_settings.orientation_order) < 8
        or int(model_settings.orientation_order) > 160
    ):
        raise ValueError("Orientation quadrature order must be between 8 and 160.")
    if (
        int(model_settings.azimuth_order) < 12
        or int(model_settings.azimuth_order) > 240
    ):
        raise ValueError("Azimuth quadrature order must be between 12 and 240.")

    prepared = prepare_pdsp_data(profile, preprocessing)
    q = prepared.q
    radius_nm, radius_edges_nm = _radius_grid(q, model_settings)
    radius_A = radius_nm * NM_TO_ANGSTROM
    radius_edges_A = radius_edges_nm * NM_TO_ANGSTROM
    contrast = abs(float(profile.sld1_1e6_a2) - float(profile.sld2_1e6_a2)) * 1.0e-6
    if contrast <= np.finfo(float).eps:
        raise ValueError("The SLD contrast between phases 1 and 2 is zero.")

    if model_name == ANALYTICAL_SPHERE:
        kernel = analytical_sphere_bin_kernel(q, radius_edges_A, contrast)
        kernel_method = "Analytical uniform-number-density radius-bin integral"
    else:
        kernel = midpoint_kernel(
            model_name,
            q,
            radius_A,
            contrast,
            aspect_ratio,
            secondary_aspect_ratio,
            int(model_settings.orientation_order),
            int(model_settings.azimuth_order),
        )
        kernel_method = (
            "Deterministic bin-centre form factor with orientation quadrature"
        )

    basis = _hat_basis(np.log(radius_nm), int(model_settings.basis_functions))
    model_matrix = kernel @ basis
    warnings = list(prepared.warnings)
    quadrature_warning = (
        orientation_order_warning(
            model_name,
            int(model_settings.orientation_order),
            int(model_settings.azimuth_order),
        )
        if model_name in {TRIAXIAL, SHALE_PORE}
        else None
    )
    if quadrature_warning:
        warnings.append(quadrature_warning)
    q_span = float(np.max(q) / np.min(q))
    if model_name not in {CLASSIC_SPHERE, ANALYTICAL_SPHERE} and q_span < 30.0:
        warnings.append(
            "The retained Q range spans fewer than 1.5 decades; size and aspect ratio may be underidentified."
        )
    warnings.append(
        "A better one-dimensional fit does not uniquely establish pore morphology; compare external morphology evidence."
    )

    (
        amplitudes,
        theta,
        covariance,
        optimizer_statistics,
        effective_sigma,
        initialisation_details,
    ) = _fit_distribution_with_initialisation(
        q,
        prepared.processed_intensity,
        prepared.processed_uncertainty,
        prepared.d_q,
        model_matrix,
        radius_nm,
        basis,
        model_settings,
        fit_settings,
        warnings,
        qualify_sensitivity=True,
    )
    phi_bin = basis @ amplitudes
    fitted = kernel @ phi_bin
    weighted_residuals = (prepared.processed_intensity - fitted) / effective_sigma
    fit_statistics = _fit_statistics(
        prepared.processed_intensity,
        fitted,
        effective_sigma,
        amplitudes.size,
    )
    fit_statistics.update(optimizer_statistics)
    n_observations = int(q.size)
    parameter_count = int(amplitudes.size)
    if n_observations > parameter_count + 1:
        fit_statistics["aicc"] = float(
            fit_statistics["aic"]
            + 2.0
            * parameter_count
            * (parameter_count + 1)
            / (n_observations - parameter_count - 1)
        )
    else:
        fit_statistics["aicc"] = float("inf")
    standard = np.sqrt(np.maximum(np.diag(covariance), 0.0))
    denominator = standard[:, None] * standard[None, :]
    correlation = np.divide(
        covariance, denominator, out=np.zeros_like(covariance), where=denominator > 0
    )
    off_diagonal = correlation - np.diag(np.diag(correlation))
    fit_statistics["maximum_absolute_parameter_correlation"] = float(
        np.max(np.abs(off_diagonal)) if off_diagonal.size else 0.0
    )
    if float(fit_statistics["maximum_absolute_parameter_correlation"]) > 0.98:
        warnings.append(
            "The fitted distribution coefficients are strongly correlated; intervals may be non-identifiable."
        )

    results, distribution_arrays = _summary_from_distribution(
        radius_nm,
        radius_edges_nm,
        phi_bin,
        contrast,
        density1,
        density2,
        model_name=model_name,
        aspect_ratio=aspect_ratio,
        secondary_aspect_ratio=secondary_aspect_ratio,
        distribution_basis=model_settings.distribution_basis,
    )
    results.update(
        _fractal_statistics(radius_nm, distribution_arrays["number_probability"])
    )
    results["SLD_contrast_1e-6_A-2"] = abs(
        float(profile.sld1_1e6_a2) - float(profile.sld2_1e6_a2)
    )
    results["phase1_density_g_cm3"] = density1
    results["phase2_density_g_cm3"] = density2
    results["kernel_method"] = kernel_method
    results["orientation_quadrature_order"] = int(model_settings.orientation_order)
    results["azimuth_quadrature_order"] = int(model_settings.azimuth_order)
    results["initial_distribution_mode"] = model_settings.initial_distribution_mode
    results["initial_distribution_exponent_D0"] = float(
        model_settings.initial_fractal_dimension
    )
    results["selected_initial_distribution_exponent_D0"] = float(
        initialisation_details["selected_initial_exponent_D0"]
    )

    size_range_details, size_range_warnings = _size_range_diagnostics(
        q, model_settings, radius_edges_nm, phi_bin
    )
    warnings.extend(item for item in size_range_warnings if item not in warnings)
    results["size_range_mode"] = (
        "Automatic"
        if size_range_details["minimum_is_automatic"]
        and size_range_details["maximum_is_automatic"]
        else "Manual override"
    )
    results["resolved_size_minimum_nm"] = float(
        size_range_details["resolved_selected_minimum_nm"]
    )
    results["resolved_size_maximum_nm"] = float(
        size_range_details["resolved_selected_maximum_nm"]
    )
    results["automatic_reference_size_minimum_nm"] = float(
        size_range_details["automatic_selected_minimum_nm"]
    )
    results["automatic_reference_size_maximum_nm"] = float(
        size_range_details["automatic_selected_maximum_nm"]
    )

    try:
        range_sensitivity = _expanded_size_range_diagnostic(
            prepared,
            model_settings,
            fit_settings,
            model_name=model_name,
            aspect_ratio=aspect_ratio,
            secondary_aspect_ratio=secondary_aspect_ratio,
            contrast=contrast,
            original_fitted=fitted,
            original_results=results,
            selected_initial_exponent=float(
                initialisation_details["selected_initial_exponent_D0"]
            ),
        )
        fit_statistics["size_range_sensitivity"] = range_sensitivity
        if bool(range_sensitivity["material_change"]):
            warnings.append(
                "The fitted result changes materially when the size bounds are expanded; "
                "treat boundary-dependent quantities as underidentified."
            )
    except Exception as exc:  # noqa: BLE001
        fit_statistics["size_range_sensitivity"] = {
            "available": False,
            "reason": str(exc),
        }
        warnings.append(f"Expanded size-range sensitivity was unavailable: {exc}")

    total_phi = float(results["porosity"])
    if profile.intensity_scale is IntensityScale.ABSOLUTE:
        if total_phi >= 1.0:
            raise ValueError(
                f"The fitted phase-2 volume fraction is {total_phi:.6g}, which is not physical. "
                "Check absolute scaling, SLDs, background, geometry, and size limits."
            )
        if total_phi > float(model_settings.maximum_porosity_warning):
            warnings.append(
                f"The fitted phase-2 volume fraction ({total_phi:.4g}) exceeds the configured warning threshold."
            )
    else:
        warnings.append(
            intensity_scale_warning(profile.intensity_scale, "absolute_model_volume_fraction") or ""
        )

    rng = np.random.default_rng(int(fit_settings.random_seed))
    draws_requested = int(fit_settings.posterior_draws)
    draws_count = min(max(draws_requested, 50), 2000)
    try:
        theta_draws = rng.multivariate_normal(
            theta, covariance, size=draws_count, check_valid="ignore"
        )
        theta_draws = np.clip(theta_draws, -40.0, 2.0)
        coefficient_draws = np.exp(theta_draws)
        phi_draws = coefficient_draws @ basis.T
        prediction_draws = phi_draws @ kernel.T
        physical = np.sum(phi_draws, axis=1) < 1.0
        if np.count_nonzero(physical) >= 20:
            phi_draws = phi_draws[physical]
            prediction_draws = prediction_draws[physical]
        phi_lower, phi_upper = np.nanpercentile(phi_draws, (2.5, 97.5), axis=0)
        fit_lower, fit_upper = np.nanpercentile(prediction_draws, (2.5, 97.5), axis=0)

        propagated: dict[str, list[float]] = {
            key: [] for key, value in results.items() if isinstance(value, (int, float))
        }
        for draw in phi_draws[: min(phi_draws.shape[0], 800)]:
            draw_results, _draw_arrays = _summary_from_distribution(
                radius_nm,
                radius_edges_nm,
                draw,
                contrast,
                density1,
                density2,
                model_name=model_name,
                aspect_ratio=aspect_ratio,
                secondary_aspect_ratio=secondary_aspect_ratio,
                distribution_basis=model_settings.distribution_basis,
            )
            for key, values in propagated.items():
                value = draw_results.get(key)
                if isinstance(value, (int, float)) and np.isfinite(value):
                    values.append(float(value))
        for key, values in propagated.items():
            if len(values) >= 10:
                results[f"{key}_uncertainty"] = float(np.std(values, ddof=1))
                results[f"{key}_lower_95"] = float(np.percentile(values, 2.5))
                results[f"{key}_upper_95"] = float(np.percentile(values, 97.5))
    except Exception as exc:  # noqa: BLE001
        warnings.append(f"Uncertainty propagation was unavailable: {exc}")
        phi_lower = np.full_like(phi_bin, np.nan)
        phi_upper = np.full_like(phi_bin, np.nan)
        fit_lower = np.full_like(fitted, np.nan)
        fit_upper = np.full_like(fitted, np.nan)

    if profile.intensity_scale is not IntensityScale.ABSOLUTE:
        absolute_result_keys = {
            "phase2_volume_fraction", "porosity", "phase1_volume_fraction",
            "pore_volume_cm3_g_phase1", "interfacial_area_density_m2_cm3_bulk",
            "specific_surface_area_m2_g_phase1", "specific_surface_area_m2_g_phase2",
            "bulk_density_g_cm3", "phase2_mass_fraction",
            "phase2_mass_per_phase1_mass_g_g", "IQ0_cm-1",
            "total_number_density_cm-3",
        }
        for key in tuple(results):
            base = key
            for suffix in ("_uncertainty", "_lower_95", "_upper_95"):
                if base.endswith(suffix):
                    base = base[: -len(suffix)]
                    break
            if base in absolute_result_keys:
                results[key] = float("nan")
        distribution_arrays["number_density_cm3"] = np.full_like(
            distribution_arrays["number_density_cm3"], np.nan, dtype=float
        )
        results["absolute_quantities_available"] = "False"
        results["intensity_scale"] = profile.intensity_scale.value
        fit_statistics["intensity_scale"] = profile.intensity_scale.value
        fit_statistics["absolute_quantities_available"] = False

    settings_record = {
        "preprocessing": asdict(preprocessing),
        "model": asdict(model_settings),
        "fit": asdict(fit_settings),
        "preprocessing_details": prepared.details,
        "model_provenance": MODEL_PROVENANCE.get(model_name, ""),
        "distribution_convention": (
            "volume_fraction_bin is bin-integrated phase-2 volume fraction; "
            "number_probability is normalized after division by particle volume"
        ),
        "size_range": size_range_details,
        "initialisation": initialisation_details,
    }
    analysis = PDSPAnalysis(
        model_name=model_name,
        algorithm=fit_settings.algorithm,
        q=q,
        measured_intensity=prepared.measured_intensity,
        processed_intensity=prepared.processed_intensity,
        processed_uncertainty=prepared.processed_uncertainty,
        effective_uncertainty=effective_sigma,
        fitted_intensity=fitted,
        fitted_intensity_lower=fit_lower,
        fitted_intensity_upper=fit_upper,
        weighted_residuals=weighted_residuals,
        radius_nm=radius_nm,
        radius_edges_nm=radius_edges_nm,
        number_probability=distribution_arrays["number_probability"],
        number_density_cm3=distribution_arrays["number_density_cm3"],
        volume_fraction_bin=phi_bin,
        volume_fraction_lower=phi_lower,
        volume_fraction_upper=phi_upper,
        differential_volume_fraction_per_nm=distribution_arrays["differential_volume"],
        logarithmic_volume_distribution=distribution_arrays["logarithmic_volume"],
        cumulative_volume_fraction=distribution_arrays["cumulative_volume"],
        area_density_per_nm=distribution_arrays["area_density_per_nm"],
        logarithmic_area_distribution=distribution_arrays["logarithmic_area"],
        cumulative_area_fraction=distribution_arrays["cumulative_area_fraction"],
        iq0_bin_cm1=distribution_arrays["iq0_bin"],
        background_cm1=prepared.background,
        background_uncertainty_cm1=prepared.background_uncertainty,
        results=results,
        statistics=fit_statistics,
        settings=settings_record,
        warnings=warnings,
    )
    profile.model_analysis = analysis
    _attach_classic_outputs(profile, analysis)
    return analysis


def pdsp_summary_items(profile: SANSProfile) -> list[tuple[str, Any]]:
    analysis = profile.model_analysis
    if analysis is None:
        raise ValueError("Profile has not been fitted with a scattering model.")
    meta = sas_report_metadata(profile, f"scattering model: {analysis.model_name}")
    items: list[tuple[str, Any]] = [
        ("report_schema_version", meta["report_schema_version"]),
        ("report_title", meta["report_title"]),
        ("profile_name", profile.name),
        ("scattering_technique", profile.technique.value),
        ("radiation", meta["radiation"]),
        ("intensity_scale", profile.intensity_scale.value),
        ("q_units", meta["q_units"]),
        ("intensity_units", meta["intensity_units"]),
        ("contrast_definition", meta["contrast_definition"]),
        ("sld_units", meta["sld_units"]),
        ("wavelength_A", profile.wavelength_a),
        ("absolute_scale_status", meta["absolute_scale_status"]),
        ("analysis_identity", meta["analysis_identity"]),
        (
            "source_path",
            str(profile.source_path) if profile.source_path else "pasted data",
        ),
        ("pressure_MPa", profile.pressure_mpa),
        ("temperature_C", profile.temperature_c),
        ("SLD_component1_1e-6_A-2", profile.sld1_1e6_a2),
        ("SLD_component2_1e-6_A-2", profile.sld2_1e6_a2),
        ("density_phase1_g_cm3", profile.density1_g_cm3),
        ("density_phase2_g_cm3", profile.density2_g_cm3),
        ("model", analysis.model_name),
        ("algorithm", analysis.algorithm),
        ("background_cm-1", analysis.background_cm1),
        ("background_uncertainty_cm-1", analysis.background_uncertainty_cm1),
    ]
    if profile.technique.value == "SAXS":
        items.append(("xray_energy_keV", profile.xray_energy_kev))
    items.extend(sorted(analysis.results.items(), key=lambda pair: pair[0]))
    items.extend(
        (f"fit_{key}", value) for key, value in sorted(analysis.statistics.items())
    )
    for index, warning in enumerate(analysis.warnings, start=1):
        items.append((f"warning_{index}", warning))
    return items


def _format(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, (float, np.floating)):
        return "nan" if not np.isfinite(value) else f"{float(value):.12g}"
    return str(value)


def write_pdsp_profile_reports(
    profile: SANSProfile,
    output_directory: str | Path,
) -> tuple[Path, Path, Path]:
    analysis = profile.model_analysis
    if analysis is None:
        raise ValueError("Profile has not been fitted with a scattering model.")
    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    stem = safe_stem(profile.name)
    report_path = output / f"{stem}_form_factor_report.txt"
    curve_path = output / f"{stem}_form_factor_fit_curve.csv"
    distribution_path = output / f"{stem}_form_factor_size_distribution.csv"
    metadata_path = output / f"{stem}_form_factor_metadata.json"

    with report_path.open("w", encoding="utf-8") as handle:
        handle.write(REPORT_TITLE + "\n")
        handle.write("=" * len(REPORT_TITLE) + "\n")
        handle.write(f"Scattering model: {analysis.model_name}\n\n")
        handle.write(
            "Morphology safeguard: a numerically better 1D fit is not unique proof of pore shape.\n\n"
        )
        for key, value in pdsp_summary_items(profile):
            handle.write(f"{key}: {_format(value)}\n")

    with curve_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Q_A-1",
                "I_measured_cm-1",
                "I_processed_cm-1",
                "dI_processed_cm-1",
                "dI_effective_dI_dQ_cm-1",
                "I_model_cm-1",
                "I_model_lower95_cm-1",
                "I_model_upper95_cm-1",
                "weighted_residual",
            ]
        )
        for row in zip(
            analysis.q,
            analysis.measured_intensity,
            analysis.processed_intensity,
            analysis.processed_uncertainty,
            analysis.effective_uncertainty,
            analysis.fitted_intensity,
            analysis.fitted_intensity_lower,
            analysis.fitted_intensity_upper,
            analysis.weighted_residuals,
            strict=True,
        ):
            writer.writerow([_format(value) for value in row])

    model_record = analysis.settings.get("model", {})
    aspect_ratio = float(model_record.get("aspect_ratio", 1.0))
    secondary_aspect_ratio = float(model_record.get("secondary_aspect_ratio", 1.0))
    geometry = geometry_arrays(
        analysis.model_name,
        analysis.radius_nm,
        aspect_ratio,
        secondary_aspect_ratio,
    )
    distribution_basis = str(
        model_record.get("distribution_basis", DISTRIBUTION_BASIS_RADIUS)
    )
    size_centres_nm = distribution_size_centres_nm(analysis)
    size_edges_nm = distribution_size_edges_nm(analysis)
    size_widths_nm = np.diff(size_edges_nm)
    differential_volume = distribution_differential_volume_per_nm(analysis)
    area_density = distribution_area_density_per_nm(analysis)
    token = (
        "equivalent_volume_diameter"
        if distribution_basis == DISTRIBUTION_BASIS_DIAMETER
        else "equivalent_volume_radius"
    )
    symbol = "Dv" if distribution_basis == DISTRIBUTION_BASIS_DIAMETER else "Rv"
    columns: dict[str, np.ndarray] = {
        f"bin_lower_edge_{token}_nm": size_edges_nm[:-1],
        f"bin_upper_edge_{token}_nm": size_edges_nm[1:],
        f"representative_{token}_nm": size_centres_nm,
        f"bin_width_{token}_nm": size_widths_nm,
        "equivalent_volume_radius_nm": analysis.radius_nm,
        "equivalent_volume_diameter_nm": 2.0 * analysis.radius_nm,
        "particle_surface_area_nm2": geometry.surface_A2 / 100.0,
        "particle_volume_nm3": geometry.volume_A3 / 1000.0,
        **geometry.dimensions_nm,
        f"f_{symbol}_number_probability_bin": analysis.number_probability,
        "number_density_cm-3": analysis.number_density_cm3,
        "volume_fraction_bin_integrated": analysis.volume_fraction_bin,
        "volume_fraction_lower95": analysis.volume_fraction_lower,
        "volume_fraction_upper95": analysis.volume_fraction_upper,
        f"dPhi_d{symbol}_nm-1": differential_volume,
        f"dPhi_dlog10{symbol}": analysis.logarithmic_volume_distribution,
        "cumulative_volume_fraction": analysis.cumulative_volume_fraction,
        f"area_density_per_{symbol}_nm": area_density,
        f"area_density_per_log10{symbol}": analysis.logarithmic_area_distribution,
        "cumulative_area_fraction": analysis.cumulative_area_fraction,
        "IQ0_bin_cm-1": analysis.iq0_bin_cm1,
    }
    if distribution_basis == DISTRIBUTION_BASIS_RADIUS:
        # Retain the established radius aliases for backward-compatible scripts.
        columns["dPhi_dr_nm-1"] = differential_volume
        columns["dPhi_dlog10r"] = analysis.logarithmic_volume_distribution
    with distribution_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(list(columns))
        for row in zip(*columns.values(), strict=True):
            writer.writerow([_format(value) for value in row])

    metadata = {
        "sas_provenance": sas_report_metadata(profile, f"scattering model: {analysis.model_name}"),
        "model_name": analysis.model_name,
        "model_provenance": analysis.settings.get("model_provenance", ""),
        "distribution_convention": analysis.settings.get("distribution_convention", ""),
        "distribution_basis": distribution_basis,
        "selected_size_coordinate": token,
        "units": {
            "Q": "A^-1",
            "SLD": "10^-6 A^-2",
            "density": "g cm^-3",
            "length": "nm",
            "intensity": "cm^-1",
        },
        "settings": analysis.settings,
        "statistics": analysis.statistics,
        "results": analysis.results,
        "warnings": analysis.warnings,
        "geometry_note": geometry.geometry_note,
        "software": {"name": "MATSAS", "version": "3.16.0", "model_family": "2.0"},
    }
    metadata_path.write_text(
        json.dumps(metadata, indent=2, allow_nan=True), encoding="utf-8"
    )
    return report_path, curve_path, distribution_path


def write_pdsp_batch_summary(
    profiles: list[SANSProfile],
    output_directory: str | Path,
    filename: str = "two_phase_form_factor_batch_summary.csv",
) -> Path:
    analysed = [profile for profile in profiles if profile.model_analysis is not None]
    if not analysed:
        raise ValueError("No form-factor-fitted profiles are available.")
    rows = [
        {key: _format(value) for key, value in pdsp_summary_items(profile)}
        for profile in analysed
    ]
    keys: list[str] = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    path = output / filename
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
    return path

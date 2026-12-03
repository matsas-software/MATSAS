from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace

import numpy as np
from ._lazy import lazy_callable

from .contrast import squared_contrast_a4
from .models import AnalysisSettings, FitResult, ProfileAnalysis, SANSProfile
from .reduced_data import validate_reduced_profile

# SciPy/pandas load on first use to keep application start-up fast.
curve_fit = lazy_callable("scipy.optimize", "curve_fit")

INV_CM_TO_INV_ANGSTROM = 1.0e-8
TWO_PI_SQUARED = 2.0 * math.pi**2
GUINIER_QRG_LIMIT = 1.30
BOUNDARY_WARNING_FRACTION = 0.20


@dataclass
class BackgroundEstimate:
    value: float
    uncertainty: float
    detail: str
    statistics: dict[str, float | str]


@dataclass
class LinearFit:
    intercept: float
    slope: float
    covariance: np.ndarray
    statistics: dict[str, float | str]


def _trapz(y: np.ndarray, x: np.ndarray) -> float:
    if hasattr(np, "trapezoid"):
        return float(np.trapezoid(y, x))
    return float(np.trapz(y, x))


def _auto_range(
    q: np.ndarray, lower_quantile: float, upper_quantile: float
) -> tuple[float, float]:
    return float(np.quantile(q, lower_quantile)), float(np.quantile(q, upper_quantile))


def _resolve_range(
    q: np.ndarray,
    qmin: float | None,
    qmax: float | None,
    lower_quantile: float,
    upper_quantile: float,
) -> tuple[float, float]:
    auto_min, auto_max = _auto_range(q, lower_quantile, upper_quantile)
    return (auto_min if qmin is None else qmin, auto_max if qmax is None else qmax)


def _regression_statistics(
    observed: np.ndarray,
    predicted: np.ndarray,
    sigma: np.ndarray | None,
    n_parameters: int,
    fit_space: str,
) -> dict[str, float | str]:
    mask = np.isfinite(observed) & np.isfinite(predicted)
    obs = observed[mask]
    pred = predicted[mask]
    n = int(obs.size)
    if n == 0:
        return {"fit_space": fit_space, "n_observations": 0.0}

    residual = obs - pred
    rss = float(np.sum(residual**2))
    tss = float(np.sum((obs - np.mean(obs)) ** 2))
    r_squared = 1.0 - rss / tss if tss > np.finfo(float).eps else float("nan")
    dof = max(n - n_parameters, 0)
    adjusted = (
        1.0 - (1.0 - r_squared) * (n - 1) / dof
        if dof > 0 and np.isfinite(r_squared)
        else float("nan")
    )
    statistics: dict[str, float | str] = {
        "fit_space": fit_space,
        "n_observations": float(n),
        "degrees_of_freedom": float(dof),
        "r_squared": r_squared,
        "adjusted_r_squared": adjusted,
        "rmse": float(math.sqrt(rss / n)),
        "mae": float(np.mean(np.abs(residual))),
        "rss": rss,
    }

    if sigma is not None:
        sigma_used = np.asarray(sigma, dtype=float)[mask]
        valid = np.isfinite(sigma_used) & (sigma_used > 0)
        if np.count_nonzero(valid) > n_parameters:
            chi_square = float(np.sum((residual[valid] / sigma_used[valid]) ** 2))
            chi_dof = int(np.count_nonzero(valid) - n_parameters)
            statistics["chi_square"] = chi_square
            statistics["reduced_chi_squared"] = chi_square / chi_dof
            statistics["chi_square_dof"] = float(chi_dof)
        else:
            statistics["chi_square"] = float("nan")
            statistics["reduced_chi_squared"] = float("nan")
            statistics["chi_square_dof"] = float("nan")
    return statistics


def _weighted_line_fit(
    x: np.ndarray, y: np.ndarray, sigma: np.ndarray | None = None
) -> LinearFit:
    base_mask = np.isfinite(x) & np.isfinite(y)
    x_all = np.asarray(x, dtype=float)[base_mask]
    y_all = np.asarray(y, dtype=float)[base_mask]
    sigma_all = np.asarray(sigma, dtype=float)[base_mask] if sigma is not None else None
    if x_all.size < 3:
        raise ValueError("At least three points are required for a linear fit.")

    use_weighted = (
        sigma_all is not None
        and np.count_nonzero(np.isfinite(sigma_all) & (sigma_all > 0)) >= 3
    )
    if use_weighted:
        fit_mask = np.isfinite(sigma_all) & (sigma_all > 0)
        x_fit = x_all[fit_mask]
        y_fit = y_all[fit_mask]
        sigma_fit = sigma_all[fit_mask]
        weights = 1.0 / sigma_fit**2
    else:
        x_fit = x_all
        y_fit = y_all
        sigma_fit = None
        weights = np.ones_like(x_fit)

    design = np.column_stack((np.ones_like(x_fit), x_fit))
    root_w = np.sqrt(weights)
    weighted_design = design * root_w[:, None]
    weighted_y = y_fit * root_w
    coeff, *_ = np.linalg.lstsq(weighted_design, weighted_y, rcond=None)
    intercept, slope = (float(coeff[0]), float(coeff[1]))
    predicted = design @ coeff
    residual = y_fit - predicted
    dof = max(x_fit.size - 2, 1)
    information_inverse = np.linalg.pinv(weighted_design.T @ weighted_design)
    if use_weighted:
        covariance = information_inverse
    else:
        covariance = information_inverse * float(np.sum(residual**2) / dof)

    statistics = _regression_statistics(y_fit, predicted, sigma_fit, 2, "transformed")
    statistics["weighted_fit"] = "yes" if use_weighted else "no"
    return LinearFit(intercept, slope, covariance, statistics)


def _validate_requested_ranges(
    profile: SANSProfile, settings: AnalysisSettings
) -> dict[str, str]:
    if (
        settings.cutoff_qmin is not None
        and settings.cutoff_qmax is not None
        and settings.cutoff_qmin >= settings.cutoff_qmax
    ):
        raise ValueError("Cut-off Q min must be smaller than cut-off Q max.")

    retained_lower = (
        settings.cutoff_qmin
        if settings.cutoff_qmin is not None
        else float(np.nanmin(profile.q))
    )
    retained_upper = (
        settings.cutoff_qmax
        if settings.cutoff_qmax is not None
        else float(np.nanmax(profile.q))
    )
    if retained_lower >= retained_upper:
        raise ValueError("The retained Q interval is empty or reversed.")

    labels = {
        "background": (settings.background_qmin, settings.background_qmax),
        "Guinier": (settings.guinier_qmin, settings.guinier_qmax),
        "fractal": (settings.fractal_qmin, settings.fractal_qmax),
        "Porod": (settings.porod_qmin, settings.porod_qmax),
    }
    if settings.denoise_enabled:
        labels["denoising"] = (settings.denoise_qmin, settings.denoise_qmax)
    validated: dict[str, str] = {}
    tolerance = max(abs(retained_lower), abs(retained_upper), 1.0) * 1.0e-12
    for label, (qmin, qmax) in labels.items():
        if qmin is not None and qmax is not None and qmin >= qmax:
            raise ValueError(f"{label} fit Q min must be smaller than Q max.")
        if qmin is not None and qmin < retained_lower - tolerance:
            raise ValueError(
                f"{label} fit Q min ({qmin:.6g} Å⁻¹) is below the retained cut-off lower limit "
                f"({retained_lower:.6g} Å⁻¹)."
            )
        if qmax is not None and qmax > retained_upper + tolerance:
            raise ValueError(
                f"{label} fit Q max ({qmax:.6g} Å⁻¹) is above the retained cut-off upper limit "
                f"({retained_upper:.6g} Å⁻¹)."
            )
        if qmin is not None and qmin > retained_upper + tolerance:
            raise ValueError(f"{label} fit Q min lies above the retained Q interval.")
        if qmax is not None and qmax < retained_lower - tolerance:
            raise ValueError(f"{label} fit Q max lies below the retained Q interval.")
        validated[label.lower()] = "validated against retained cut-off interval"
    return validated


def estimate_background(
    profile: SANSProfile, settings: AnalysisSettings
) -> BackgroundEstimate:
    method = settings.background_method
    if method == "none":
        return BackgroundEstimate(
            0.0, 0.0, "No background subtraction.", {"method": "none"}
        )
    if method == "manual":
        return BackgroundEstimate(
            float(settings.manual_background),
            0.0,
            "Manual constant background; uncertainty was not supplied and is treated as zero.",
            {"method": "manual"},
        )
    if method not in {"high_q_mean", "porod_plus_constant"}:
        raise ValueError(f"Unknown background method: {method}")

    qmin, qmax = _resolve_range(
        profile.q,
        settings.background_qmin,
        settings.background_qmax,
        0.70 if method == "porod_plus_constant" else 0.85,
        1.0,
    )
    mask = (profile.q >= qmin) & (profile.q <= qmax) & np.isfinite(profile.intensity)
    minimum_points = 5 if method == "porod_plus_constant" else 3
    if np.count_nonzero(mask) < minimum_points:
        raise ValueError(
            f"The selected background range contains fewer than {minimum_points} points."
        )

    q_values = profile.q[mask]
    values = profile.intensity[mask]
    errors = profile.d_intensity[mask]
    valid_error = np.isfinite(errors) & (errors > 0)

    if method == "porod_plus_constant":

        def model(q: np.ndarray, amplitude: float, background: float) -> np.ndarray:
            return amplitude * q**-4.0 + background

        initial_background = max(float(np.nanmin(values)), 0.0)
        initial_amplitude = max(
            float(np.nanmedian((values - initial_background) * q_values**4)), 1.0e-30
        )
        sigma = errors if np.count_nonzero(valid_error) >= 3 else None
        try:
            parameters, covariance = curve_fit(
                model,
                q_values,
                values,
                p0=(initial_amplitude, initial_background),
                sigma=sigma,
                absolute_sigma=sigma is not None,
                bounds=([0.0, 0.0], [np.inf, np.inf]),
                maxfev=20000,
            )
        except Exception as exc:
            raise ValueError(
                f"Porod-plus-constant background fit failed: {exc}"
            ) from exc
        background = float(parameters[1])
        background_error = float(math.sqrt(max(float(covariance[1, 1]), 0.0)))
        predicted = model(q_values, *parameters)
        statistics = _regression_statistics(
            values, predicted, sigma, 2, "linear intensity"
        )
        statistics.update(
            {
                "method": "porod_plus_constant",
                "qmin_A-1": float(q_values.min()),
                "qmax_A-1": float(q_values.max()),
                "n_points": float(q_values.size),
                "porod_amplitude": float(parameters[0]),
            }
        )
        detail = (
            f"Fitted I = K q^-4 + B over {q_values.min():.6g}–{q_values.max():.6g} Å⁻¹; "
            "B is the subtracted background."
        )
        return BackgroundEstimate(background, background_error, detail, statistics)

    if np.count_nonzero(valid_error) >= 3:
        weights = 1.0 / errors[valid_error] ** 2
        background = float(np.sum(weights * values[valid_error]) / np.sum(weights))
        background_error = float(math.sqrt(1.0 / np.sum(weights)))
        selected = values[valid_error]
        selected_sigma = errors[valid_error]
        detail = (
            f"Weighted high-Q mean over {q_values.min():.6g}–{q_values.max():.6g} Å⁻¹."
        )
    else:
        background = float(np.mean(values))
        background_error = (
            float(np.std(values, ddof=1) / math.sqrt(values.size))
            if values.size > 1
            else float("nan")
        )
        selected = values
        selected_sigma = None
        detail = f"Unweighted high-Q mean over {q_values.min():.6g}–{q_values.max():.6g} Å⁻¹."
    predicted = np.full_like(selected, background)
    statistics = _regression_statistics(
        selected, predicted, selected_sigma, 1, "linear intensity"
    )
    statistics.update(
        {
            "method": "high_q_mean",
            "qmin_A-1": float(q_values.min()),
            "qmax_A-1": float(q_values.max()),
            "n_points": float(q_values.size),
        }
    )
    return BackgroundEstimate(background, background_error, detail, statistics)


def _local_polynomial_denoise(
    q: np.ndarray,
    intensity: np.ndarray,
    uncertainty: np.ndarray,
    qmin: float | None,
    qmax: float | None,
    strength: float,
) -> tuple[np.ndarray, np.ndarray, dict[str, float | str]]:
    """Denoise a selected Q interval with local quadratic regression in log(Q).

    The smoother respects nonuniform Q spacing.  Higher strength uses a wider local
    neighbourhood.  Reported point uncertainties are first-order prediction
    uncertainties; correlations introduced by overlapping windows are not retained.
    """
    result = np.asarray(intensity, dtype=float).copy()
    result_uncertainty = np.asarray(uncertainty, dtype=float).copy()
    finite = np.isfinite(q) & (q > 0) & np.isfinite(intensity)
    if qmin is not None:
        finite &= q >= qmin
    if qmax is not None:
        finite &= q <= qmax
    selected = np.flatnonzero(finite)
    if selected.size < 5:
        raise ValueError(
            "The denoising interval contains fewer than five valid points."
        )

    bounded_strength = min(100.0, max(0.0, float(strength)))
    maximum_window = min(
        51, int(selected.size if selected.size % 2 else selected.size - 1)
    )
    maximum_window = max(maximum_window, 5)
    window = round(5 + (maximum_window - 5) * bounded_strength / 100.0)
    if window % 2 == 0:
        window += 1
    window = min(window, maximum_window)
    half = window // 2
    log_q = np.log(q[selected])
    original_selected = intensity[selected]
    uncertainty_selected = uncertainty[selected]
    output_selected = original_selected.copy()
    output_sigma = uncertainty_selected.copy()

    for local_index in range(selected.size):
        start = max(0, local_index - half)
        stop = min(selected.size, start + window)
        start = max(0, stop - window)
        neighbourhood = np.arange(start, stop)
        x = log_q[neighbourhood] - log_q[local_index]
        y = original_selected[neighbourhood]
        sigma = uncertainty_selected[neighbourhood]
        valid = np.isfinite(x) & np.isfinite(y)
        x = x[valid]
        y = y[valid]
        sigma = sigma[valid]
        if x.size < 3:
            continue
        design = np.column_stack((np.ones_like(x), x, x**2))
        valid_sigma = np.isfinite(sigma) & (sigma > 0)
        weighted = np.count_nonzero(valid_sigma) >= 3
        if weighted:
            weights = np.where(valid_sigma, 1.0 / sigma**2, 0.0)
            keep = weights > 0
            design_fit = design[keep]
            y_fit = y[keep]
            weights_fit = weights[keep]
        else:
            design_fit = design
            y_fit = y
            weights_fit = np.ones_like(y_fit)
        root_w = np.sqrt(weights_fit)
        weighted_design = design_fit * root_w[:, None]
        weighted_y = y_fit * root_w
        coefficients, *_ = np.linalg.lstsq(weighted_design, weighted_y, rcond=None)
        output_selected[local_index] = coefficients[0]

        information_inverse = np.linalg.pinv(weighted_design.T @ weighted_design)
        if weighted:
            prediction_variance = float(max(information_inverse[0, 0], 0.0))
        else:
            residual = y_fit - design_fit @ coefficients
            dof = max(y_fit.size - 3, 1)
            residual_variance = float(np.sum(residual**2) / dof)
            prediction_variance = float(
                max(information_inverse[0, 0] * residual_variance, 0.0)
            )
        output_sigma[local_index] = math.sqrt(prediction_variance)

    result[selected] = output_selected
    result_uncertainty[selected] = output_sigma
    residual = original_selected - output_selected
    statistics: dict[str, float | str] = {
        "method": "local quadratic regression in log(Q)",
        "qmin_A-1": float(q[selected].min()),
        "qmax_A-1": float(q[selected].max()),
        "strength_percent": bounded_strength,
        "window_points": float(window),
        "points_denoised": float(selected.size),
        "rms_change_cm-1": float(math.sqrt(np.mean(residual**2))),
        "median_absolute_change_cm-1": float(np.median(np.abs(residual))),
        "uncertainty_note": "pointwise prediction uncertainty; smoothing-induced cross-covariance excluded",
    }
    return result, result_uncertainty, statistics


def _merge_fit_statistics(
    transformed: dict[str, float | str],
    observed_linear: np.ndarray,
    predicted_linear: np.ndarray,
    sigma_linear: np.ndarray | None,
    n_parameters: int,
) -> dict[str, float | str]:
    statistics = {f"transformed_{key}": value for key, value in transformed.items()}
    linear = _regression_statistics(
        observed_linear,
        predicted_linear,
        sigma_linear,
        n_parameters,
        "linear intensity",
    )
    statistics.update({f"linear_{key}": value for key, value in linear.items()})
    return statistics


def fit_guinier(
    profile: SANSProfile, corrected: np.ndarray, settings: AnalysisSettings
) -> FitResult:
    qmin, qmax = _resolve_range(
        profile.q, settings.guinier_qmin, settings.guinier_qmax, 0.0, 0.20
    )
    mask = (
        (profile.q >= qmin)
        & (profile.q <= qmax)
        & (corrected > 0)
        & np.isfinite(corrected)
    )
    if np.count_nonzero(mask) < 3:
        return FitResult(
            False,
            "Fewer than three positive points in the Guinier range.",
            qmin=qmin,
            qmax=qmax,
        )

    q = profile.q[mask]
    intensity = corrected[mask]
    x = q**2
    y = np.log(intensity)
    errors = profile.d_intensity[mask]
    sigma_ln = np.where(np.isfinite(errors) & (errors > 0), errors / intensity, np.nan)
    try:
        line = _weighted_line_fit(x, y, sigma_ln)
    except Exception as exc:  # noqa: BLE001
        return FitResult(
            False, str(exc), qmin=float(q.min()), qmax=float(q.max()), n_points=q.size
        )

    if line.slope >= 0:
        return FitResult(
            False,
            "The fitted Guinier slope is non-negative; Rg is not physically defined.",
            values={"intercept": line.intercept, "slope": line.slope},
            statistics=line.statistics,
            covariance=line.covariance.tolist(),
            qmin=float(q.min()),
            qmax=float(q.max()),
            n_points=q.size,
        )

    i0 = math.exp(line.intercept)
    rg = math.sqrt(-3.0 * line.slope)
    intercept_error = float(math.sqrt(max(line.covariance[0, 0], 0.0)))
    slope_error = float(math.sqrt(max(line.covariance[1, 1], 0.0)))
    rg_error = 1.5 * slope_error / max(rg, np.finfo(float).eps)
    predicted_linear = i0 * np.exp(-((q * rg) ** 2) / 3.0)
    sigma_linear = (
        errors if np.count_nonzero(np.isfinite(errors) & (errors > 0)) >= 3 else None
    )
    statistics = _merge_fit_statistics(
        line.statistics, intensity, predicted_linear, sigma_linear, 2
    )
    qmax_rg = float(q.max() * rg)
    statistics["qmax_Rg"] = qmax_rg
    statistics["qmax_Rg_limit"] = GUINIER_QRG_LIMIT
    statistics["qmax_Rg_validation"] = (
        "pass" if qmax_rg <= GUINIER_QRG_LIMIT else "warning"
    )
    return FitResult(
        True,
        "Guinier fit completed.",
        values={
            "I0_cm-1": i0,
            "Rg_A": rg,
            "I0_relative_error": intercept_error,
            "Rg_error_A": rg_error,
            "intercept": line.intercept,
            "slope": line.slope,
        },
        statistics=statistics,
        covariance=line.covariance.tolist(),
        qmin=float(q.min()),
        qmax=float(q.max()),
        n_points=q.size,
    )


def fit_power_law(
    profile: SANSProfile,
    corrected: np.ndarray,
    qmin: float,
    qmax: float,
    label: str,
) -> FitResult:
    mask = (
        (profile.q >= qmin)
        & (profile.q <= qmax)
        & (corrected > 0)
        & np.isfinite(corrected)
    )
    if np.count_nonzero(mask) < 3:
        return FitResult(
            False,
            f"Fewer than three positive points in the {label} range.",
            qmin=qmin,
            qmax=qmax,
        )

    q = profile.q[mask]
    intensity = corrected[mask]
    x = np.log(q)
    y = np.log(intensity)
    errors = profile.d_intensity[mask]
    sigma_ln = np.where(np.isfinite(errors) & (errors > 0), errors / intensity, np.nan)
    try:
        line = _weighted_line_fit(x, y, sigma_ln)
    except Exception as exc:  # noqa: BLE001
        return FitResult(
            False, str(exc), qmin=float(q.min()), qmax=float(q.max()), n_points=q.size
        )

    exponent = -line.slope
    amplitude = math.exp(line.intercept)
    predicted_linear = amplitude * q ** (-exponent)
    sigma_linear = (
        errors if np.count_nonzero(np.isfinite(errors) & (errors > 0)) >= 3 else None
    )
    statistics = _merge_fit_statistics(
        line.statistics, intensity, predicted_linear, sigma_linear, 2
    )
    intercept_error = float(math.sqrt(max(line.covariance[0, 0], 0.0)))
    slope_error = float(math.sqrt(max(line.covariance[1, 1], 0.0)))
    values = {
        "amplitude": amplitude,
        "exponent": exponent,
        "amplitude_relative_error": intercept_error,
        "exponent_error": slope_error,
        "intercept": line.intercept,
        "slope": line.slope,
    }
    return FitResult(
        True,
        values=values,
        statistics=statistics,
        covariance=line.covariance.tolist(),
        qmin=float(q.min()),
        qmax=float(q.max()),
        n_points=q.size,
    )


def fit_fractal(
    profile: SANSProfile, corrected: np.ndarray, settings: AnalysisSettings
) -> FitResult:
    qmin, qmax = _resolve_range(
        profile.q, settings.fractal_qmin, settings.fractal_qmax, 0.25, 0.70
    )
    result = fit_power_law(profile, corrected, qmin, qmax, "fractal")
    if not result.success:
        return result

    exponent = result.values["exponent"]
    if 1.0 < exponent < 3.0:
        result.values["fractal_dimension"] = exponent
        result.values["fractal_type_code"] = 1.0
        result.message = "Mass fractal: Dm = power-law exponent."
    elif 3.0 < exponent < 4.0:
        result.values["fractal_dimension"] = 6.0 - exponent
        result.values["fractal_type_code"] = 2.0
        result.message = "Surface fractal: Ds = 6 - power-law exponent."
    else:
        result.values["fractal_dimension"] = float("nan")
        result.values["fractal_type_code"] = 0.0
        result.message = (
            "Power-law exponent is outside the standard mass/surface-fractal intervals."
        )
    return result


def fit_porod(
    profile: SANSProfile, corrected: np.ndarray, settings: AnalysisSettings
) -> FitResult:
    qmin, qmax = _resolve_range(
        profile.q, settings.porod_qmin, settings.porod_qmax, 0.80, 1.0
    )
    mask = (
        (profile.q >= qmin)
        & (profile.q <= qmax)
        & (corrected > 0)
        & np.isfinite(corrected)
    )
    if np.count_nonzero(mask) < 3:
        return FitResult(
            False,
            "Fewer than three positive points in the Porod range.",
            qmin=qmin,
            qmax=qmax,
        )

    q = profile.q[mask]
    intensity = corrected[mask]
    if settings.porod_mode == "fixed_4":
        constants = intensity * q**4
        errors = profile.d_intensity[mask] * q**4
        valid_error = np.isfinite(errors) & (errors > 0)
        if np.count_nonzero(valid_error) >= 3:
            weights = 1.0 / errors[valid_error] ** 2
            constant = float(np.sum(weights * constants[valid_error]) / np.sum(weights))
            constant_error = float(math.sqrt(1.0 / np.sum(weights)))
        else:
            constant = float(np.mean(constants))
            constant_error = (
                float(np.std(constants, ddof=1) / math.sqrt(constants.size))
                if constants.size > 1
                else float("nan")
            )
        predicted = constant * q**-4.0
        sigma_linear = profile.d_intensity[mask]
        if np.count_nonzero(np.isfinite(sigma_linear) & (sigma_linear > 0)) < 3:
            sigma_linear = None
        statistics = _regression_statistics(
            intensity, predicted, sigma_linear, 1, "linear intensity"
        )
        statistics["fixed_exponent"] = 4.0
        return FitResult(
            True,
            "Fixed Porod exponent n = 4.",
            values={
                "amplitude": constant,
                "amplitude_error": constant_error,
                "exponent": 4.0,
                "exponent_error": 0.0,
            },
            statistics=statistics,
            covariance=[
                [constant_error**2 if np.isfinite(constant_error) else float("nan")]
            ],
            qmin=float(q.min()),
            qmax=float(q.max()),
            n_points=q.size,
        )

    return fit_power_law(profile, corrected, qmin, qmax, "Porod")


def _guinier_low_q_invariant(i0: float, rg: float, q_limit: float) -> float:
    a = rg**2 / 3.0
    if a <= np.finfo(float).eps:
        integral = i0 * q_limit**3 / 3.0
    else:
        root_a = math.sqrt(a)
        integral = i0 * (
            math.sqrt(math.pi) * math.erf(root_a * q_limit) / (4.0 * a**1.5)
            - q_limit * math.exp(-a * q_limit**2) / (2.0 * a)
        )
    return integral * INV_CM_TO_INV_ANGSTROM


def _porod_high_q_invariant(amplitude: float, exponent: float, q_start: float) -> float:
    if exponent <= 3.0:
        raise ValueError(
            "The high-Q power-law exponent must be greater than 3 for a finite invariant."
        )
    integral = amplitude * q_start ** (3.0 - exponent) / (exponent - 3.0)
    return integral * INV_CM_TO_INV_ANGSTROM


def _finite_difference_uncertainty(
    function: Callable[[np.ndarray], float],
    parameters: np.ndarray,
    covariance: np.ndarray,
) -> float:
    if covariance.shape != (parameters.size, parameters.size) or not np.all(
        np.isfinite(covariance)
    ):
        return float("nan")
    gradient = np.zeros_like(parameters, dtype=float)
    for index, value in enumerate(parameters):
        step = max(abs(float(value)) * 1.0e-5, 1.0e-8)
        plus = parameters.copy()
        minus = parameters.copy()
        plus[index] += step
        minus[index] -= step
        try:
            gradient[index] = (function(plus) - function(minus)) / (2.0 * step)
        except (ValueError, OverflowError, ZeroDivisionError):
            return float("nan")
    variance = float(gradient @ covariance @ gradient)
    return math.sqrt(max(variance, 0.0))


def _guinier_uncertainty(fit: FitResult, q_limit: float) -> float:
    if not fit.success or len(fit.covariance) != 2:
        return float("nan")
    covariance = np.asarray(fit.covariance, dtype=float)
    parameters = np.array([fit.values["intercept"], fit.values["slope"]], dtype=float)

    def evaluate(theta: np.ndarray) -> float:
        if theta[1] >= 0:
            raise ValueError("Nonphysical Guinier slope")
        return _guinier_low_q_invariant(
            math.exp(theta[0]), math.sqrt(-3.0 * theta[1]), q_limit
        )

    return _finite_difference_uncertainty(evaluate, parameters, covariance)


def _porod_uncertainty(fit: FitResult, q_start: float) -> float:
    if not fit.success:
        return float("nan")
    exponent = fit.values.get("exponent", float("nan"))
    if exponent <= 3.0:
        return float("nan")
    if exponent == 4.0 and "amplitude_error" in fit.values:
        amplitude_error = fit.values["amplitude_error"]
        return (
            abs(amplitude_error / q_start) * INV_CM_TO_INV_ANGSTROM
            if np.isfinite(amplitude_error)
            else float("nan")
        )
    if len(fit.covariance) != 2:
        return float("nan")
    covariance = np.asarray(fit.covariance, dtype=float)
    parameters = np.array([fit.values["intercept"], fit.values["slope"]], dtype=float)

    def evaluate(theta: np.ndarray) -> float:
        amplitude = math.exp(theta[0])
        fitted_exponent = -theta[1]
        return _porod_high_q_invariant(amplitude, fitted_exponent, q_start)

    return _finite_difference_uncertainty(evaluate, parameters, covariance)


def _trapezoid_coefficients(q: np.ndarray) -> np.ndarray:
    coefficients = np.zeros_like(q, dtype=float)
    if q.size < 2:
        return coefficients
    coefficients[0] = 0.5 * (q[1] - q[0])
    coefficients[-1] = 0.5 * (q[-1] - q[-2])
    if q.size > 2:
        coefficients[1:-1] = 0.5 * (q[2:] - q[:-2])
    return coefficients


def _measured_invariant_uncertainty(
    q: np.ndarray,
    corrected: np.ndarray,
    d_intensity: np.ndarray,
    background_uncertainty: float,
    clip_negative: bool,
) -> tuple[float, float, float]:
    coefficients = _trapezoid_coefficients(q) * q**2 * INV_CM_TO_INV_ANGSTROM
    active = np.isfinite(corrected)
    if clip_negative:
        active &= corrected > 0
    valid_di = active & np.isfinite(d_intensity) & (d_intensity >= 0)
    statistical = (
        float(math.sqrt(np.sum((coefficients[valid_di] * d_intensity[valid_di]) ** 2)))
        if np.count_nonzero(valid_di) > 0
        else float("nan")
    )
    background_component = (
        abs(float(np.sum(coefficients[active]))) * background_uncertainty
        if np.isfinite(background_uncertainty) and background_uncertainty > 0
        else (
            0.0
            if np.isfinite(background_uncertainty) and np.count_nonzero(valid_di) > 0
            else float("nan")
        )
    )
    if np.isfinite(statistical) and np.isfinite(background_component):
        total = math.sqrt(statistical**2 + background_component**2)
    elif np.isfinite(statistical):
        total = statistical
    elif np.isfinite(background_component):
        total = background_component
    else:
        total = float("nan")
    return total, statistical, background_component


def _boundary_diagnostic(
    model_value: float,
    data_value: float,
    data_uncertainty: float,
    label: str,
) -> tuple[dict[str, float | str], str | None]:
    diagnostic: dict[str, float | str] = {
        f"{label}_model_intensity_cm-1": model_value,
        f"{label}_data_intensity_cm-1": data_value,
    }
    if not np.isfinite(data_value) or data_value <= 0:
        diagnostic[f"{label}_continuity_status"] = "unavailable"
        return (
            diagnostic,
            f"{label.replace('_', ' ').title()} continuity could not be evaluated because the boundary intensity is nonpositive.",
        )
    ratio = model_value / data_value
    fractional = (model_value - data_value) / data_value
    diagnostic[f"{label}_model_to_data_ratio"] = ratio
    diagnostic[f"{label}_fractional_mismatch"] = fractional
    diagnostic[f"{label}_absolute_mismatch_percent"] = abs(fractional) * 100.0
    if np.isfinite(data_uncertainty) and data_uncertainty > 0:
        diagnostic[f"{label}_standardized_mismatch"] = (
            model_value - data_value
        ) / data_uncertainty
    status = "pass" if abs(fractional) <= BOUNDARY_WARNING_FRACTION else "warning"
    diagnostic[f"{label}_continuity_status"] = status
    warning = None
    if status == "warning":
        warning = (
            f"{label.replace('_', ' ').title()} mismatch is {abs(fractional) * 100.0:.1f}% "
            f"(model/data = {ratio:.3g}); inspect the fit range and extrapolation model."
        )
    return diagnostic, warning


def analyze_profile(
    profile: SANSProfile, settings: AnalysisSettings
) -> ProfileAnalysis:
    reduced_validation = validate_reduced_profile(profile)
    reduced_validation.require_valid()
    warnings: list[str] = list(reduced_validation.warnings)
    range_validation = _validate_requested_ranges(profile, settings)
    finite_mask = (
        np.isfinite(profile.q) & np.isfinite(profile.intensity) & (profile.q > 0)
    )
    if settings.cutoff_qmin is not None:
        finite_mask &= profile.q >= settings.cutoff_qmin
    if settings.cutoff_qmax is not None:
        finite_mask &= profile.q <= settings.cutoff_qmax
    kept_count = int(np.count_nonzero(finite_mask))
    if kept_count < 5:
        raise ValueError("The cut-off range leaves fewer than five valid data points.")

    working = replace(
        profile,
        q=profile.q[finite_mask].copy(),
        intensity=profile.intensity[finite_mask].copy(),
        d_intensity=profile.d_intensity[finite_mask].copy(),
        d_q=profile.d_q[finite_mask].copy(),
        analysis=None,
    )
    background_estimate = estimate_background(working, settings)
    background = background_estimate.value
    background_corrected_working = working.intensity - background
    analysed_working = background_corrected_working.copy()
    analysed_uncertainty_working = working.d_intensity.copy()
    denoising_statistics: dict[str, float | str] = {"applied": "no"}
    if settings.denoise_enabled:
        analysed_working, analysed_uncertainty_working, denoising_statistics = (
            _local_polynomial_denoise(
                working.q,
                background_corrected_working,
                working.d_intensity,
                settings.denoise_qmin,
                settings.denoise_qmax,
                settings.denoise_strength,
            )
        )
        denoising_statistics["applied"] = "yes"
        warnings.append(
            "Denoising introduces correlations between neighbouring points; reported propagated uncertainties "
            "include pointwise prediction uncertainty but not smoothing cross-covariance."
        )
    working = replace(working, d_intensity=analysed_uncertainty_working)
    corrected = np.full(profile.intensity.shape, np.nan, dtype=float)
    corrected[finite_mask] = analysed_working
    background_corrected = np.full(profile.intensity.shape, np.nan, dtype=float)
    background_corrected[finite_mask] = background_corrected_working
    analysed_uncertainty = np.full(profile.intensity.shape, np.nan, dtype=float)
    analysed_uncertainty[finite_mask] = analysed_uncertainty_working

    discarded_count = int(profile.q.size - kept_count)
    if discarded_count:
        warnings.append(
            f"Discarded {discarded_count} points outside the cut-off range "
            f"{working.q.min():.6g}–{working.q.max():.6g} Å⁻¹."
        )

    invariant_intensity = analysed_working.copy()
    negative_count = int(np.count_nonzero(invariant_intensity < 0))
    if settings.clip_negative_for_invariant and negative_count:
        invariant_intensity = np.maximum(invariant_intensity, 0.0)
        warnings.append(
            f"Clipped {negative_count} negative background-corrected points to zero for invariant integration."
        )

    q_measured = (
        _trapz(working.q**2 * invariant_intensity, working.q) * INV_CM_TO_INV_ANGSTROM
    )
    (
        q_measured_uncertainty,
        measured_stat_uncertainty,
        measured_background_uncertainty,
    ) = _measured_invariant_uncertainty(
        working.q,
        analysed_working,
        analysed_uncertainty_working,
        background_estimate.uncertainty,
        settings.clip_negative_for_invariant,
    )

    guinier = fit_guinier(working, analysed_working, settings)
    low_available = guinier.success
    if guinier.success:
        q_guinier = _guinier_low_q_invariant(
            guinier.values["I0_cm-1"], guinier.values["Rg_A"], float(working.q.min())
        )
        q_guinier_uncertainty = _guinier_uncertainty(guinier, float(working.q.min()))
        qmax_rg = float(guinier.statistics.get("qmax_Rg", float("nan")))
        if np.isfinite(qmax_rg) and qmax_rg > GUINIER_QRG_LIMIT:
            warnings.append(
                f"Guinier validation warning: qmax·Rg = {qmax_rg:.3g}, above the configured limit "
                f"of {GUINIER_QRG_LIMIT:.2f}."
            )
    else:
        q_guinier = 0.0
        q_guinier_uncertainty = float("nan")
        warnings.append(f"Guinier extrapolation omitted: {guinier.message}")

    fractal = fit_fractal(working, analysed_working, settings)
    if not fractal.success:
        warnings.append(f"Fractal fit unavailable: {fractal.message}")

    porod = fit_porod(working, analysed_working, settings)
    high_available = False
    if porod.success:
        try:
            q_porod = _porod_high_q_invariant(
                porod.values["amplitude"],
                porod.values["exponent"],
                float(working.q.max()),
            )
            q_porod_uncertainty = _porod_uncertainty(porod, float(working.q.max()))
            high_available = True
        except ValueError as exc:
            q_porod = 0.0
            q_porod_uncertainty = float("nan")
            warnings.append(f"Porod extrapolation omitted: {exc}")
    else:
        q_porod = 0.0
        q_porod_uncertainty = float("nan")
        warnings.append(f"Porod extrapolation omitted: {porod.message}")

    diagnostics: dict[str, float | str] = {}
    if guinier.success:
        low_q = float(working.q.min())
        low_model = guinier.values["I0_cm-1"] * math.exp(
            -((low_q * guinier.values["Rg_A"]) ** 2) / 3.0
        )
        low_diag, low_warning = _boundary_diagnostic(
            low_model,
            float(analysed_working[0]),
            float(working.d_intensity[0]),
            "low_q_boundary",
        )
        diagnostics.update(low_diag)
        if low_warning:
            warnings.append(low_warning)
    if high_available:
        high_q = float(working.q.max())
        high_model = porod.values["amplitude"] * high_q ** (-porod.values["exponent"])
        high_diag, high_warning = _boundary_diagnostic(
            high_model,
            float(analysed_working[-1]),
            float(working.d_intensity[-1]),
            "high_q_boundary",
        )
        diagnostics.update(high_diag)
        if high_warning:
            warnings.append(high_warning)

    q_total = q_guinier + q_measured + q_porod
    all_uncertainties = (
        q_guinier_uncertainty,
        q_measured_uncertainty,
        q_porod_uncertainty,
    )
    q_total_uncertainty = (
        math.sqrt(sum(value**2 for value in all_uncertainties))
        if all(np.isfinite(value) for value in all_uncertainties)
        else float("nan")
    )

    missing_components: list[str] = []
    if not low_available:
        missing_components.append("low-Q Guinier")
    if not high_available:
        missing_components.append("high-Q Porod")
    invariant_is_partial = bool(missing_components)
    if invariant_is_partial:
        warnings.append(
            "PARTIAL INVARIANT: missing "
            + " and ".join(missing_components)
            + ". The reported total and derived volume fractions exclude the missing contribution(s)."
        )

    results: dict[str, float | str | bool] = {
        "reduced_data_validation": "passed",
        "upstream_reduction_provenance": str(reduced_validation.metadata.get("reduction_provenance", "unverified")),
        "upstream_empty_cell_subtraction": str(reduced_validation.metadata.get("empty_cell_subtraction", "unknown")),
        "upstream_solvent_background_subtraction": str(reduced_validation.metadata.get("solvent_background_subtraction", "unknown")),
        "upstream_absolute_calibration": str(reduced_validation.metadata.get("absolute_calibration", "unknown")),
        "matsas_preprocessing": "cut-off/range selection; background subtraction; optional local smoothing",
        "background_detail": background_estimate.detail,
        "background_uncertainty_cm-1": background_estimate.uncertainty,
        "cutoff_qmin_A-1": float(working.q.min()),
        "cutoff_qmax_A-1": float(working.q.max()),
        "cutoff_points_kept": kept_count,
        "cutoff_points_discarded": discarded_count,
        "fit_range_validation": "passed",
        "invariant_status": "partial" if invariant_is_partial else "complete",
        "invariant_is_partial": invariant_is_partial,
        "low_q_extrapolation_available": low_available,
        "high_q_extrapolation_available": high_available,
        "invariant_Guinier_uncertainty_A-4": q_guinier_uncertainty,
        "invariant_measured_uncertainty_A-4": q_measured_uncertainty,
        "invariant_measured_statistical_uncertainty_A-4": measured_stat_uncertainty,
        "invariant_measured_background_uncertainty_A-4": measured_background_uncertainty,
        "invariant_Porod_uncertainty_A-4": q_porod_uncertainty,
        "invariant_total_uncertainty_A-4": q_total_uncertainty,
        "uncertainty_method": "first-order covariance propagation; SLD, dQ and denoising cross-covariance excluded",
    }
    results.update({f"range_{key}": value for key, value in range_validation.items()})
    results.update(
        {
            f"background_fit_{key}": value
            for key, value in background_estimate.statistics.items()
        }
    )
    results.update(
        {f"denoising_{key}": value for key, value in denoising_statistics.items()}
    )
    results.update(diagnostics)

    analysis = ProfileAnalysis(
        background=background,
        corrected_intensity=corrected,
        q_guinier=q_guinier,
        q_measured=q_measured,
        q_porod=q_porod,
        q_total=q_total,
        guinier_fit=guinier,
        fractal_fit=fractal,
        porod_fit=porod,
        background_uncertainty=background_estimate.uncertainty,
        q_guinier_uncertainty=q_guinier_uncertainty,
        q_measured_uncertainty=q_measured_uncertainty,
        q_porod_uncertainty=q_porod_uncertainty,
        q_total_uncertainty=q_total_uncertainty,
        background_corrected_intensity=background_corrected,
        analysed_uncertainty=analysed_uncertainty,
        warnings=warnings,
        results=results,
    )
    profile.analysis = analysis
    return analysis



def two_component_forward_invariant(
    first_fraction: float,
    second_fraction: float,
    sld1_1e6_a2: float,
    sld2_1e6_a2: float,
) -> float:
    if not (0.0 <= first_fraction <= 1.0 and 0.0 <= second_fraction <= 1.0):
        raise ValueError("Component volume fractions must lie in [0, 1].")
    if not math.isclose(first_fraction + second_fraction, 1.0, rel_tol=0.0, abs_tol=1.0e-8):
        raise ValueError("The two component volume fractions must sum to one.")
    return TWO_PI_SQUARED * squared_contrast_a4(sld1_1e6_a2, sld2_1e6_a2) * first_fraction * second_fraction

def invert_two_phase(
    invariant_a4: float,
    sld1_1e6_a2: float,
    sld2_1e6_a2: float,
    phase2_expected_below_half: bool = True,
    invariant_uncertainty_a4: float | None = None,
) -> dict[str, float]:
    contrast_squared = squared_contrast_a4(sld1_1e6_a2, sld2_1e6_a2)
    if contrast_squared <= 0:
        raise ValueError("The two SLDs must differ.")

    denominator = TWO_PI_SQUARED * contrast_squared
    y = invariant_a4 / denominator
    tolerance = 1.0e-10
    if y < -tolerance or y > 0.25 + tolerance:
        raise ValueError(
            f"The normalized invariant is {y:.6g}, outside the physical interval [0, 0.25]. "
            "Check absolute scaling, background, extrapolation, SLD units, and sample homogeneity."
        )
    y = min(max(y, 0.0), 0.25)
    discriminant = max(1.0 - 4.0 * y, 0.0)
    root_discriminant = math.sqrt(discriminant)
    low_root = 0.5 * (1.0 - root_discriminant)
    high_root = 1.0 - low_root
    phi2 = low_root if phase2_expected_below_half else high_root
    phi1 = 1.0 - phi2

    sigma_q = (
        float(invariant_uncertainty_a4)
        if invariant_uncertainty_a4 is not None
        else float("nan")
    )
    sigma_y = abs(sigma_q / denominator) if np.isfinite(sigma_q) else float("nan")
    if np.isfinite(sigma_y):
        phi_uncertainty = (
            sigma_y / root_discriminant
            if root_discriminant > np.finfo(float).eps
            else float("inf")
        )
    else:
        phi_uncertainty = float("nan")
    return {
        "normalized_invariant": y,
        "normalized_invariant_uncertainty": sigma_y,
        "phase1_volume_fraction": phi1,
        "phase2_volume_fraction": phi2,
        "phase1_volume_fraction_uncertainty": phi_uncertainty,
        "phase2_volume_fraction_uncertainty": phi_uncertainty,
        "phase2_low_root": low_root,
        "phase2_high_root": high_root,
        "contrast_squared_A-4": contrast_squared,
    }


def analyze_two_phase(
    profile: SANSProfile, settings: AnalysisSettings
) -> ProfileAnalysis:
    if profile.sld1_1e6_a2 is None or profile.sld2_1e6_a2 is None:
        raise ValueError("SLD1 and SLD2 are required for two-phase analysis.")
    analysis = analyze_profile(profile, settings)
    analysis.results.update(
        {
            "scattering_technique": profile.technique.value,
            "contrast_definition": (
                "neutron coherent scattering-length density"
                if profile.technique.value == "SANS"
                else "X-ray scattering-length density"
            ),
            "contrast_source": str(profile.contrast_metadata.get("source", "profile SLD metadata")),
            "intensity_scale": profile.intensity_scale.value,
        }
    )
    if profile.intensity_scale.value != "Absolute":
        analysis.results["absolute_fraction_inversion_performed"] = False
        analysis.results["relative_invariant_A-4"] = analysis.q_total
        analysis.warnings.append(
            "Absolute component volume fractions were not calculated because the intensity scale is not verified absolute."
        )
        return analysis
    component_results = invert_two_phase(
        analysis.q_total,
        profile.sld1_1e6_a2,
        profile.sld2_1e6_a2,
        settings.phase2_expected_below_half,
        analysis.q_total_uncertainty,
    )
    analysis.results.update(component_results)
    analysis.results["absolute_fraction_inversion_performed"] = True
    if analysis.results.get("invariant_is_partial"):
        analysis.warnings.append(
            "Volume-fraction uncertainty and value are based on a partial invariant."
        )
    return analysis


def three_phase_forward_invariant(
    phi1: float,
    phi2: float,
    phi3: float,
    sld1_1e6_a2: float,
    sld2_1e6_a2: float,
    sld3_1e6_a2: float,
) -> float:
    if not math.isclose(phi1 + phi2 + phi3, 1.0, rel_tol=0.0, abs_tol=1.0e-8):
        raise ValueError("The three volume fractions must sum to one.")
    rho1, rho2, rho3 = (
        value * 1.0e-6 for value in (sld1_1e6_a2, sld2_1e6_a2, sld3_1e6_a2)
    )
    k = (
        phi1 * phi2 * (rho1 - rho2) ** 2
        + phi1 * phi3 * (rho1 - rho3) ** 2
        + phi2 * phi3 * (rho2 - rho3) ** 2
    )
    return TWO_PI_SQUARED * k


three_component_forward_invariant = three_phase_forward_invariant


def _three_phase_solution(
    invariant_a4: float,
    phi_pore: float,
    sld1_1e6_a2: float,
    sld2_1e6_a2: float,
    sld3_1e6_a2: float,
    preferred_root: float | None = None,
) -> tuple[float, float, list[float], float, float, float]:
    phi1 = 1.0 - phi_pore
    rho1, rho2, rho3 = (
        value * 1.0e-6 for value in (sld1_1e6_a2, sld2_1e6_a2, sld3_1e6_a2)
    )
    a = (rho1 - rho2) ** 2
    b = (rho1 - rho3) ** 2
    c = (rho2 - rho3) ** 2
    contrast_scale = max(a, b, np.finfo(float).tiny)
    if c <= contrast_scale * 1.0e-16:
        raise ValueError(
            "SLD2 and SLD3 are indistinguishable; phase 2 and phase 3 cannot be separated."
        )

    k_observed = invariant_a4 / TWO_PI_SQUARED
    k_reference_at_current_sld = phi1 * phi_pore * a
    delta_k = k_observed - k_reference_at_current_sld
    linear = phi1 * (b - a) + phi_pore * c
    discriminant = linear**2 - 4.0 * c * delta_k
    scale = max(linear**2, abs(4.0 * c * delta_k), 1.0e-30)
    if discriminant < -1.0e-10 * scale:
        raise ValueError(
            f"The three-phase discriminant is negative ({discriminant:.6g}). "
            "The measured invariant, SLDs, reference porosity, or background/extrapolation are inconsistent."
        )
    discriminant = max(discriminant, 0.0)
    roots = [
        (linear - math.sqrt(discriminant)) / (2.0 * c),
        (linear + math.sqrt(discriminant)) / (2.0 * c),
    ]
    valid_roots = sorted(root for root in roots if -1.0e-8 <= root <= phi_pore + 1.0e-8)
    valid_roots = [min(max(root, 0.0), phi_pore) for root in valid_roots]
    if not valid_roots:
        raise ValueError(
            f"No physical phase-3 root lies in [0, {phi_pore:.6g}]. Candidate roots: {roots}."
        )
    phi3 = (
        min(valid_roots, key=lambda root: abs(root - preferred_root))
        if preferred_root is not None
        else valid_roots[0]
    )
    phi2 = phi_pore - phi3
    return phi2, phi3, valid_roots, discriminant, k_reference_at_current_sld, delta_k


def _numeric_derivative(
    function: Callable[[float], float],
    value: float,
    step: float,
    lower: float | None = None,
    upper: float | None = None,
) -> float:
    plus_value = value + step
    minus_value = value - step
    plus_ok = upper is None or plus_value <= upper
    minus_ok = lower is None or minus_value >= lower
    try:
        if plus_ok and minus_ok:
            return (function(plus_value) - function(minus_value)) / (2.0 * step)
        if plus_ok:
            return (function(plus_value) - function(value)) / step
        if minus_ok:
            return (function(value) - function(minus_value)) / step
    except ValueError:
        pass
    return float("nan")


def invert_three_phase(
    invariant_a4: float,
    phi1: float,
    phi_pore: float,
    sld1_1e6_a2: float,
    sld2_1e6_a2: float,
    sld3_1e6_a2: float,
    invariant_uncertainty_a4: float | None = None,
    reference_pore_uncertainty: float | None = None,
) -> dict[str, float | list[float]]:
    if not (0.0 <= phi1 <= 1.0 and 0.0 <= phi_pore <= 1.0):
        raise ValueError("Reference-derived phase fractions are outside [0, 1].")
    if not math.isclose(phi1 + phi_pore, 1.0, abs_tol=1.0e-6):
        raise ValueError("The fixed phase-1 and pore fractions must sum to one.")

    phi2, phi3, valid_roots, discriminant, baseline, delta_k = _three_phase_solution(
        invariant_a4,
        phi_pore,
        sld1_1e6_a2,
        sld2_1e6_a2,
        sld3_1e6_a2,
    )
    saturation3 = phi3 / phi_pore if phi_pore > 0 else float("nan")
    saturation2 = phi2 / phi_pore if phi_pore > 0 else float("nan")
    rho = np.asarray((sld1_1e6_a2, sld2_1e6_a2, sld3_1e6_a2), dtype=float) * 1.0e-6
    contrast_terms = np.asarray(
        ((rho[0] - rho[1]) ** 2, (rho[0] - rho[2]) ** 2, (rho[1] - rho[2]) ** 2),
        dtype=float,
    )
    contrast_condition_ratio = float(np.min(contrast_terms) / max(float(np.max(contrast_terms)), np.finfo(float).tiny))
    contrast_condition = "ill-conditioned" if contrast_condition_ratio < 1.0e-6 else "resolved"

    sigma_q = (
        float(invariant_uncertainty_a4)
        if invariant_uncertainty_a4 is not None
        else float("nan")
    )
    sigma_pore = (
        float(reference_pore_uncertainty)
        if reference_pore_uncertainty is not None
        else float("nan")
    )
    q_step = max(
        abs(invariant_a4) * 1.0e-6,
        abs(sigma_q) * 0.05 if np.isfinite(sigma_q) else 0.0,
        1.0e-18,
    )
    pore_step = max(
        abs(phi_pore) * 1.0e-6,
        abs(sigma_pore) * 0.05 if np.isfinite(sigma_pore) else 0.0,
        1.0e-8,
    )

    def phi3_for_q(value: float) -> float:
        return _three_phase_solution(
            value,
            phi_pore,
            sld1_1e6_a2,
            sld2_1e6_a2,
            sld3_1e6_a2,
            preferred_root=phi3,
        )[1]

    def phi3_for_pore(value: float) -> float:
        return _three_phase_solution(
            invariant_a4,
            value,
            sld1_1e6_a2,
            sld2_1e6_a2,
            sld3_1e6_a2,
            preferred_root=phi3,
        )[1]

    dphi3_dq = _numeric_derivative(phi3_for_q, invariant_a4, q_step)
    dphi3_dpore = _numeric_derivative(
        phi3_for_pore, phi_pore, pore_step, 1.0e-12, 1.0 - 1.0e-12
    )
    if (
        np.isfinite(sigma_q)
        and np.isfinite(sigma_pore)
        and np.isfinite(dphi3_dq)
        and np.isfinite(dphi3_dpore)
    ):
        phi3_uncertainty = math.sqrt(
            (dphi3_dq * sigma_q) ** 2 + (dphi3_dpore * sigma_pore) ** 2
        )
        phi2_uncertainty = math.sqrt(
            (dphi3_dq * sigma_q) ** 2 + ((1.0 - dphi3_dpore) * sigma_pore) ** 2
        )
        ds3_dq = dphi3_dq / phi_pore
        ds3_dpore = (dphi3_dpore * phi_pore - phi3) / phi_pore**2
        saturation3_uncertainty = math.sqrt(
            (ds3_dq * sigma_q) ** 2 + (ds3_dpore * sigma_pore) ** 2
        )
    else:
        phi3_uncertainty = float("nan")
        phi2_uncertainty = float("nan")
        saturation3_uncertainty = float("nan")

    return {
        "phase1_volume_fraction": phi1,
        "phase2_volume_fraction": phi2,
        "phase3_volume_fraction": phi3,
        "phase1_volume_fraction_uncertainty": sigma_pore,
        "phase2_volume_fraction_uncertainty": phi2_uncertainty,
        "phase3_volume_fraction_uncertainty": phi3_uncertainty,
        "phase2_saturation": saturation2,
        "phase3_saturation": saturation3,
        "phase2_saturation_uncertainty": saturation3_uncertainty,
        "phase3_saturation_uncertainty": saturation3_uncertainty,
        "three_phase_candidate_roots": valid_roots,
        "three_phase_discriminant": discriminant,
        "current_two_phase_baseline_invariant_A-4": TWO_PI_SQUARED * baseline,
        "delta_invariant_A-4": TWO_PI_SQUARED * delta_k,
        "uncertainty_dphi3_dQ": dphi3_dq,
        "uncertainty_dphi3_dphi_pore": dphi3_dpore,
        "contrast_condition_ratio": contrast_condition_ratio,
        "contrast_condition": contrast_condition,
    }


def analyze_three_phase_profile(
    profile: SANSProfile,
    settings: AnalysisSettings,
    reference_phase1_fraction: float,
    reference_pore_fraction: float,
    reference_pore_uncertainty: float | None = None,
) -> ProfileAnalysis:
    if (
        profile.sld1_1e6_a2 is None
        or profile.sld2_1e6_a2 is None
        or profile.sld3_1e6_a2 is None
    ):
        raise ValueError("SLD1, SLD2, and SLD3 are required for three-phase analysis.")
    analysis = analyze_profile(profile, settings)
    analysis.results.update(
        {
            "scattering_technique": profile.technique.value,
            "contrast_definition": (
                "neutron coherent scattering-length density"
                if profile.technique.value == "SANS"
                else "X-ray scattering-length density"
            ),
            "contrast_source": str(profile.contrast_metadata.get("source", "profile SLD metadata")),
            "intensity_scale": profile.intensity_scale.value,
        }
    )
    if profile.intensity_scale.value != "Absolute":
        analysis.results["absolute_fraction_inversion_performed"] = False
        analysis.results["relative_invariant_A-4"] = analysis.q_total
        analysis.warnings.append(
            "Absolute component fractions and saturations were not calculated because the intensity scale is not verified absolute."
        )
        return analysis
    component_results = invert_three_phase(
        analysis.q_total,
        reference_phase1_fraction,
        reference_pore_fraction,
        profile.sld1_1e6_a2,
        profile.sld2_1e6_a2,
        profile.sld3_1e6_a2,
        analysis.q_total_uncertainty,
        reference_pore_uncertainty,
    )
    analysis.results.update(component_results)
    analysis.results["absolute_fraction_inversion_performed"] = True
    if analysis.results.get("invariant_is_partial"):
        analysis.warnings.append(
            "Three-phase volume fractions and saturations are based on a partial invariant."
        )
    return analysis

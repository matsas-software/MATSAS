from __future__ import annotations

# ruff: noqa: B023  # Loop-local closures are consumed synchronously before loop variables advance.
import csv
import json
from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path

import numpy as np
from ._lazy import lazy_callable

from .contrast import (
    PANEL_SLD_SOURCE,
    PROPERTIES_SLD_SOURCE,
    properties_sld_pair,
)
from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .pdsp import PDSPFitSettings, PDSPPreprocessingSettings, prepare_pdsp_data
from .random_media import (
    ABSOLUTE_MODE,
    RELATIVE_MODE,
    RandomMediumParameters,
    q_support_warnings,
    random_medium_correlation,
    random_medium_intensity,
)

# SciPy/pandas load on first use to keep application start-up fast.
least_squares = lazy_callable("scipy.optimize", "least_squares")
minimize = lazy_callable("scipy.optimize", "minimize")


def _model_derivative_q(
    model_id: str, q: np.ndarray, params: RandomMediumParameters, mode: str
) -> np.ndarray:
    q = np.asarray(q, dtype=float)
    step = np.maximum(np.abs(q) * 1e-5, 1e-8)
    plus = q + step
    minus = np.maximum(q - step, 0.0)
    denom = np.maximum(plus - minus, 1e-12)
    return (
        random_medium_intensity(model_id, plus, params, mode)
        - random_medium_intensity(model_id, minus, params, mode)
    ) / denom


def _fit_one(
    profile: SANSProfile,
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    mode: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> PDSPAnalysis:
    prepared = prepare_pdsp_data(profile, preprocessing)
    defaults = {
        "correlation_length_nm": float(initial.get("correlation_length_nm", 10.0)),
        "amplitude_cm1": float(
            initial.get(
                "amplitude_cm1",
                max(float(np.nanmax(prepared.processed_intensity)), 1e-8),
            )
        ),
        "background_cm1": float(initial.get("background_cm1", 0.0)),
        "volume_fraction": float(initial.get("volume_fraction", 0.25)),
        "contrast_1e6_a2": float(initial.get("contrast_1e6_a2", 2.0)),
    }
    if mode == RELATIVE_MODE:
        names = ("correlation_length_nm", "amplitude_cm1", "background_cm1")
        lower = np.array([1e-4, 0.0, -np.inf])
        upper = np.array([1e6, np.inf, np.inf])
    elif mode == ABSOLUTE_MODE:
        if not 0.0 <= defaults["volume_fraction"] <= 1.0:
            raise ValueError("Volume fraction must lie between zero and one.")
        names = ("correlation_length_nm", "background_cm1")
        lower = np.array([1e-4, -np.inf])
        upper = np.array([1e6, np.inf])
    else:
        raise ValueError(f"Unknown normalization mode: {mode}")

    def params(vector: np.ndarray) -> RandomMediumParameters:
        values = dict(defaults)
        values.update(
            {name: float(value) for name, value in zip(names, vector, strict=True)}
        )
        return RandomMediumParameters(**values)

    x0 = np.array([defaults[name] for name in names], dtype=float)
    x0 = np.maximum(x0, lower + np.where(np.isfinite(lower), 1e-10, 0))
    x0 = np.minimum(x0, upper - np.where(np.isfinite(upper), 1e-10, 0))
    sigma_base = np.asarray(prepared.processed_uncertainty, dtype=float)
    positive = sigma_base[np.isfinite(sigma_base) & (sigma_base > 0)]
    floor = float(np.median(positive)) * 1e-6 if positive.size else 1e-12
    sigma = np.where(np.isfinite(sigma_base) & (sigma_base > 0), sigma_base, floor)
    result = None
    fitted = None
    for _ in range(3 if fit_settings.use_d_q else 1):

        def residual(vector: np.ndarray) -> np.ndarray:
            return (
                random_medium_intensity(model_id, prepared.q, params(vector), mode)
                - prepared.processed_intensity
            ) / sigma

        if fit_settings.algorithm == "Nelder–Mead":

            def objective(vector: np.ndarray) -> float:
                if np.any(vector < lower) or np.any(vector > upper):
                    return 1e100
                r = residual(vector)
                return float(r @ r)

            nm = minimize(
                objective,
                x0,
                method="Nelder-Mead",
                options={
                    "maxiter": fit_settings.max_iterations,
                    "xatol": fit_settings.tolerance,
                    "fatol": fit_settings.tolerance,
                },
            )
            seed = np.minimum(np.maximum(np.asarray(nm.x, dtype=float), lower), upper)
            result = least_squares(
                residual,
                seed,
                bounds=(lower, upper),
                max_nfev=max(20, min(250, fit_settings.max_iterations)),
                xtol=fit_settings.tolerance,
                ftol=fit_settings.tolerance,
                gtol=fit_settings.tolerance,
            )
        else:
            loss = (
                fit_settings.robust_loss
                if fit_settings.algorithm == "Trust-region least squares"
                else "linear"
            )
            result = least_squares(
                residual,
                x0,
                bounds=(lower, upper),
                max_nfev=fit_settings.max_iterations,
                xtol=fit_settings.tolerance,
                ftol=fit_settings.tolerance,
                gtol=fit_settings.tolerance,
                loss=loss,
            )
        x0 = np.asarray(result.x, dtype=float)
        fitted = random_medium_intensity(model_id, prepared.q, params(x0), mode)
        if fit_settings.use_d_q:
            slope = _model_derivative_q(model_id, prepared.q, params(x0), mode)
            dq = np.where(
                np.isfinite(prepared.d_q) & (prepared.d_q >= 0), prepared.d_q, 0.0
            )
            sigma = np.sqrt(sigma_base**2 + (slope * dq) ** 2)
            sigma = np.maximum(np.where(np.isfinite(sigma), sigma, floor), 1e-12)
    assert result is not None and fitted is not None
    final = params(np.asarray(result.x))
    residuals = (prepared.processed_intensity - fitted) / sigma
    n = prepared.q.size
    k = len(names)
    dof = max(n - k, 1)
    chi2 = float(residuals @ residuals)
    reduced = chi2 / dof
    jac = np.asarray(result.jac, dtype=float)
    try:
        covariance = np.linalg.pinv(jac.T @ jac, rcond=1e-12) * reduced
    except np.linalg.LinAlgError:
        covariance = np.full((k, k), np.nan)
    condition = float(np.linalg.cond(jac.T @ jac)) if jac.size else float("inf")
    gradient = np.empty((n, k), dtype=float)
    for i in range(k):
        step = max(abs(float(result.x[i])) * 1e-5, 1e-7)
        up = np.asarray(result.x, dtype=float).copy()
        dn = up.copy()
        up[i] += step
        dn[i] -= step
        up = np.minimum(np.maximum(up, lower), upper)
        dn = np.minimum(np.maximum(dn, lower), upper)
        denom = max(up[i] - dn[i], 1e-12)
        gradient[:, i] = (
            random_medium_intensity(model_id, prepared.q, params(up), mode)
            - random_medium_intensity(model_id, prepared.q, params(dn), mode)
        ) / denom
    band_var = (
        np.einsum("ij,jk,ik->i", gradient, covariance, gradient)
        if np.all(np.isfinite(covariance))
        else np.full(n, np.nan)
    )
    if mode == ABSOLUTE_MODE:
        vf_u = max(float(initial.get("volume_fraction_uncertainty", 0.0)), 0.0)
        contrast_u = max(float(initial.get("contrast_1e6_a2_uncertainty", 0.0)), 0.0)
        for key, unc in [("volume_fraction", vf_u), ("contrast_1e6_a2", contrast_u)]:
            if unc <= 0:
                continue
            base = asdict(final)
            lo = dict(base)
            hi = dict(base)
            lo[key] -= unc
            hi[key] += unc
            if key == "volume_fraction":
                lo[key] = max(0.0, lo[key])
                hi[key] = min(1.0, hi[key])
            deriv = (
                random_medium_intensity(
                    model_id, prepared.q, RandomMediumParameters(**hi), mode
                )
                - random_medium_intensity(
                    model_id, prepared.q, RandomMediumParameters(**lo), mode
                )
            ) / max(hi[key] - lo[key], 1e-12)
            band_var = np.nan_to_num(band_var, nan=0.0) + (deriv * unc) ** 2
    band_sigma = np.sqrt(np.maximum(np.nan_to_num(band_var, nan=0.0), 0.0))
    warnings = [
        *prepared.warnings,
        *q_support_warnings(prepared.q, final.correlation_length_nm),
    ]
    if condition > 1e10 or not np.isfinite(condition):
        warnings.append(
            "The fitted parameter set is poorly identifiable; covariance is ill-conditioned."
        )
    aic = n * np.log(max(chi2 / max(n, 1), 1e-300)) + 2 * k
    aicc = aic + (2 * k * (k + 1) / max(n - k - 1, 1))
    r = np.linspace(0.0, 6.0 * final.correlation_length_nm, 180)
    gamma = random_medium_correlation(model_id, r, final.correlation_length_nm)
    results = {
        "correlation_length_nm": final.correlation_length_nm,
        "amplitude_cm1": float(
            random_medium_intensity(model_id, np.array([0.0]), final, mode)[0]
            - final.background_cm1
        ),
        "background_cm1": final.background_cm1,
        "volume_fraction": (
            final.volume_fraction if mode == ABSOLUTE_MODE else float("nan")
        ),
        "contrast_1e6_a2": (
            final.contrast_1e6_a2 if mode == ABSOLUTE_MODE else float("nan")
        ),
        "q_min_a_inv": float(np.min(prepared.q)),
        "q_max_a_inv": float(np.max(prepared.q)),
        "correlation_r_nm": r.tolist(),
        "correlation_gamma": gamma.tolist(),
    }
    statistics = {
        "chi_square": chi2,
        "reduced_chi_square": reduced,
        "aicc": float(aicc),
        "covariance_condition": condition,
        "parameter_names": list(names),
        "covariance": covariance.tolist(),
        "normalization_mode": mode,
        "d_q_used": bool(fit_settings.use_d_q),
    }
    placeholder = np.array([np.nan])
    zeros = np.array([0.0])
    return PDSPAnalysis(
        model_name=model_name,
        algorithm=fit_settings.algorithm,
        q=prepared.q,
        measured_intensity=prepared.measured_intensity,
        processed_intensity=prepared.processed_intensity,
        processed_uncertainty=prepared.processed_uncertainty,
        effective_uncertainty=sigma,
        fitted_intensity=fitted,
        fitted_intensity_lower=fitted - 1.96 * band_sigma,
        fitted_intensity_upper=fitted + 1.96 * band_sigma,
        weighted_residuals=residuals,
        radius_nm=placeholder,
        radius_edges_nm=np.array([np.nan, np.nan]),
        number_probability=zeros,
        number_density_cm3=zeros,
        volume_fraction_bin=zeros,
        volume_fraction_lower=zeros,
        volume_fraction_upper=zeros,
        differential_volume_fraction_per_nm=zeros,
        logarithmic_volume_distribution=zeros,
        cumulative_volume_fraction=zeros,
        area_density_per_nm=zeros,
        logarithmic_area_distribution=zeros,
        cumulative_area_fraction=zeros,
        iq0_bin_cm1=zeros,
        background_cm1=final.background_cm1,
        background_uncertainty_cm1=float("nan"),
        results=results,
        statistics=statistics,
        settings={
            "family": "Random Two-Phase Media",
            "model_id": model_id,
            "normalization_mode": mode,
            "parameters": asdict(final),
            "property_uncertainty": {
                "volume_fraction": float(
                    initial.get("volume_fraction_uncertainty", 0.0)
                ),
                "contrast_1e6_a2": float(
                    initial.get("contrast_1e6_a2_uncertainty", 0.0)
                ),
            },
            "preprocessing": asdict(preprocessing),
        },
        warnings=warnings,
    )


def fit_random_profiles(
    profiles: Iterable[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    normalization_mode: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    completed = []
    for profile in profiles:
        profile_initial = dict(initial)
        sld_source = None
        if normalization_mode == ABSOLUTE_MODE:
            pair = properties_sld_pair(profile)
            if pair is not None:
                profile_initial["contrast_1e6_a2"] = abs(pair[0] - pair[1])
                sld_source = PROPERTIES_SLD_SOURCE
            else:
                sld_source = PANEL_SLD_SOURCE
        analysis = _fit_one(
            profile,
            preprocessing,
            model_id,
            model_name,
            normalization_mode,
            profile_initial,
            fit_settings,
        )
        if sld_source is not None:
            analysis.results["sld_source"] = sld_source
        profile.model_analysis = analysis
        completed.append(analysis)
    return completed


def write_random_profile_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    analysis = profile.model_analysis
    if analysis is None:
        raise ValueError("Profile has no completed model analysis.")
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = output / f"{stem}_random_media_report.txt"
    curve = output / f"{stem}_random_media_curve.csv"
    corr = output / f"{stem}_random_media_correlation.csv"
    meta = output / f"{stem}_random_media_metadata.json"
    report.write_text(
        "\n".join(
            [
                *report_header_lines(profile, f"scattering model: {analysis.model_name}"),
                f"Sample: {profile.name}",
                f"Model: {analysis.model_name}",
                f'Correlation length (nm): {analysis.results["correlation_length_nm"]:.8g}',
                f'Normalization: {analysis.statistics["normalization_mode"]}',
                f'Q window (A^-1): {analysis.results["q_min_a_inv"]:.8g} to {analysis.results["q_max_a_inv"]:.8g}',
                "Assumption: statistically homogeneous isotropic random medium described by the selected two-point correlation function.",
                "Correlation length is not an equivalent finite-pore radius.",
                "Warnings:",
                *([f"- {x}" for x in analysis.warnings] or ["- none"]),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    with curve.open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(
            [
                "q_A_inv",
                "measured_cm1",
                "processed_cm1",
                "effective_uncertainty_cm1",
                "fitted_cm1",
                "lower_95_cm1",
                "upper_95_cm1",
                "weighted_residual",
            ]
        )
        w.writerows(
            zip(
                analysis.q,
                analysis.measured_intensity,
                analysis.processed_intensity,
                analysis.effective_uncertainty,
                analysis.fitted_intensity,
                analysis.fitted_intensity_lower,
                analysis.fitted_intensity_upper,
                analysis.weighted_residuals,
                strict=True,
            )
        )
    with corr.open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(["r_nm", "gamma_normalized"])
        w.writerows(
            zip(
                analysis.results["correlation_r_nm"],
                analysis.results["correlation_gamma"],
                strict=True,
            )
        )
    meta.write_text(
        json.dumps(
            {
                "sas_provenance": sas_report_metadata(profile, f"scattering model: {analysis.model_name}"),
                "sample": profile.name,
                "model": analysis.model_name,
                "settings": analysis.settings,
                "results": analysis.results,
                "statistics": analysis.statistics,
                "warnings": analysis.warnings,
            },
            indent=2,
            allow_nan=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return [report, curve, corr, meta]


def write_random_batch_summary(
    profiles: Iterable[SANSProfile], output_dir: Path
) -> Path:
    path = Path(output_dir) / "random_media_batch_summary.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(
            [
                "sample",
                "model",
                "correlation_length_nm",
                "amplitude_cm1",
                "background_cm1",
                "reduced_chi_square",
                "aicc",
                "normalization_mode",
                "warnings",
            ]
        )
        for profile in profiles:
            a = profile.model_analysis
            if a is not None:
                w.writerow(
                    [
                        profile.name,
                        a.model_name,
                        a.results.get("correlation_length_nm"),
                        a.results.get("amplitude_cm1"),
                        a.results.get("background_cm1"),
                        a.statistics.get("reduced_chi_square"),
                        a.statistics.get("aicc"),
                        a.statistics.get("normalization_mode"),
                        " | ".join(a.warnings),
                    ]
                )
    return path


from .fractal_media import (
    DIFFUSE_INTERFACE_ID,
    SURFACE_FRACTAL_ID,
    DiffuseInterfaceParameters,
    SurfaceFractalParameters,
    diffuse_interface_intensity,
    local_log_slope,
    support_warnings,
    surface_fractal_intensity,
)


def _special_forward(
    model_id: str, q: np.ndarray, values: dict[str, float]
) -> np.ndarray:
    if model_id == SURFACE_FRACTAL_ID:
        return surface_fractal_intensity(q, SurfaceFractalParameters(**values))
    if model_id == DIFFUSE_INTERFACE_ID:
        return diffuse_interface_intensity(q, DiffuseInterfaceParameters(**values))
    raise KeyError(model_id)


def fit_interface_profiles(
    profiles: Iterable[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    if model_id == SURFACE_FRACTAL_ID:
        names = (
            "surface_dimension",
            "lower_cutoff_nm",
            "upper_cutoff_nm",
            "amplitude_cm1",
            "background_cm1",
        )
        lower = np.array([2.0, 1e-4, 2e-4, 0.0, -np.inf])
        upper = np.array([2.999, 1e5, 1e6, np.inf, np.inf])
        defaults = {
            "surface_dimension": 2.5,
            "lower_cutoff_nm": 1.0,
            "upper_cutoff_nm": 50.0,
            "amplitude_cm1": 1.0,
            "background_cm1": 0.0,
        }
    elif model_id == DIFFUSE_INTERFACE_ID:
        names = (
            "domain_scale_nm",
            "interface_width_nm",
            "amplitude_cm1",
            "background_cm1",
        )
        lower = np.array([1e-4, 0.0, 0.0, -np.inf])
        upper = np.array([1e6, 1e5, np.inf, np.inf])
        defaults = {
            "domain_scale_nm": 50.0,
            "interface_width_nm": 0.5,
            "amplitude_cm1": 1.0,
            "background_cm1": 0.0,
        }
    else:
        raise KeyError(model_id)
    defaults.update({k: float(v) for k, v in initial.items() if k in defaults})
    completed = []
    for profile in profiles:
        prepared = prepare_pdsp_data(profile, preprocessing)

        def unpack(v):
            d = dict(defaults)
            d.update({k: float(x) for k, x in zip(names, v, strict=True)})
            return d

        x0 = np.array([defaults[k] for k in names])
        x0 = np.minimum(
            np.maximum(x0, lower + np.where(np.isfinite(lower), 1e-9, 0)),
            upper - np.where(np.isfinite(upper), 1e-9, 0),
        )
        sigma0 = np.maximum(
            np.asarray(prepared.processed_uncertainty, dtype=float), 1e-12
        )
        sigma = sigma0.copy()
        result = None
        fitted = None
        for _ in range(3 if fit_settings.use_d_q else 1):

            def residual(v):
                d = unpack(v)
                if model_id == SURFACE_FRACTAL_ID:  # noqa: SIM102
                    if (
                        d["upper_cutoff_nm"] <= d["lower_cutoff_nm"]
                        or 5.0 * d["lower_cutoff_nm"]
                        >= (3.0 - d["surface_dimension"]) * d["upper_cutoff_nm"]
                    ):
                        return np.full(prepared.q.shape, 1e9)
                try:
                    forward = _special_forward(model_id, prepared.q, d)
                except ValueError:
                    return np.full(prepared.q.shape, 1e9)
                return (forward - prepared.processed_intensity) / sigma

            result = least_squares(
                residual,
                x0,
                bounds=(lower, upper),
                max_nfev=fit_settings.max_iterations,
                xtol=fit_settings.tolerance,
                ftol=fit_settings.tolerance,
                gtol=fit_settings.tolerance,
                loss=(
                    fit_settings.robust_loss
                    if fit_settings.algorithm == "Trust-region least squares"
                    else "linear"
                ),
            )
            x0 = result.x
            d = unpack(x0)
            fitted = _special_forward(model_id, prepared.q, d)
            if fit_settings.use_d_q:
                dq = np.where(
                    np.isfinite(prepared.d_q) & (prepared.d_q >= 0), prepared.d_q, 0.0
                )
                h = np.maximum(prepared.q * 1e-5, 1e-8)
                slope = (
                    _special_forward(model_id, prepared.q + h, d)
                    - _special_forward(model_id, np.maximum(prepared.q - h, 0), d)
                ) / np.maximum(2 * h, 1e-12)
                sigma = np.sqrt(sigma0**2 + (slope * dq) ** 2)
        assert result is not None and fitted is not None
        d = unpack(result.x)
        resid = (prepared.processed_intensity - fitted) / np.maximum(sigma, 1e-12)
        n = len(resid)
        k = len(names)
        chi = float(resid @ resid)
        red = chi / max(n - k, 1)
        jac = np.asarray(result.jac)
        cov = np.linalg.pinv(jac.T @ jac, rcond=1e-12) * red
        cond = float(np.linalg.cond(jac.T @ jac))
        grad = np.zeros((n, k))
        for i in range(k):
            h = max(abs(float(result.x[i])) * 1e-5, 1e-7)
            a = np.array(result.x)
            b = np.array(result.x)
            a[i] += h
            b[i] -= h
            a = np.minimum(np.maximum(a, lower), upper)
            b = np.minimum(np.maximum(b, lower), upper)
            grad[:, i] = (
                _special_forward(model_id, prepared.q, unpack(a))
                - _special_forward(model_id, prepared.q, unpack(b))
            ) / max(a[i] - b[i], 1e-12)
        var = np.einsum("ij,jk,ik->i", grad, cov, grad)
        band = np.sqrt(np.maximum(var, 0))
        warns = [*prepared.warnings, *support_warnings(model_id, prepared.q, d)]
        if cond > 1e10:
            warns.append(
                "The fitted parameter set is poorly identifiable; covariance is ill-conditioned."
            )
        slopes = local_log_slope(prepared.q, fitted, d.get("background_cm1", 0.0))
        results = {
            **d,
            "local_log_slope": slopes.tolist(),
            "q_min_a_inv": float(prepared.q.min()),
            "q_max_a_inv": float(prepared.q.max()),
        }
        stats = {
            "chi_square": chi,
            "reduced_chi_square": red,
            "covariance_condition": cond,
            "parameter_names": list(names),
            "covariance": cov.tolist(),
            "d_q_used": bool(fit_settings.use_d_q),
        }
        z = np.array([0.0])
        nan = np.array([np.nan])
        analysis = PDSPAnalysis(
            model_name=model_name,
            algorithm=fit_settings.algorithm,
            q=prepared.q,
            measured_intensity=prepared.measured_intensity,
            processed_intensity=prepared.processed_intensity,
            processed_uncertainty=prepared.processed_uncertainty,
            effective_uncertainty=sigma,
            fitted_intensity=fitted,
            fitted_intensity_lower=fitted - 1.96 * band,
            fitted_intensity_upper=fitted + 1.96 * band,
            weighted_residuals=resid,
            radius_nm=nan,
            radius_edges_nm=np.array([np.nan, np.nan]),
            number_probability=z,
            number_density_cm3=z,
            volume_fraction_bin=z,
            volume_fraction_lower=z,
            volume_fraction_upper=z,
            differential_volume_fraction_per_nm=z,
            logarithmic_volume_distribution=z,
            cumulative_volume_fraction=z,
            area_density_per_nm=z,
            logarithmic_area_distribution=z,
            cumulative_area_fraction=z,
            iq0_bin_cm1=z,
            background_cm1=d.get("background_cm1", 0.0),
            results=results,
            statistics=stats,
            settings={
                "family": "Fractal Interfaces and Aggregates",
                "model_id": model_id,
                "parameters": d,
                "preprocessing": asdict(preprocessing),
            },
            warnings=warns,
        )
        profile.model_analysis = analysis
        completed.append(analysis)
    return completed


def write_interface_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    a = profile.model_analysis
    if a is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_interface_report.txt"
    curve = out / f"{stem}_interface_curve.csv"
    meta = out / f"{stem}_interface_metadata.json"
    model_id = a.settings.get("model_id", "")
    pars = a.settings.get("parameters", {})
    if model_id == SURFACE_FRACTAL_ID:
        equation = "Equation: I(Q)=A P(Q) S(Q)/[P(Qref)S(Qref)]+B using the Mildner finite-cutoff surface-fractal P(Q)S(Q) formulation."
        provenance = "Provenance: Mildner and Hall surface-fractal formulation as independently reproduced by the SasView sasmodels surface_fractal reference implementation."
        constraints = "Constraints: 2 <= Ds < 3, positive lower and upper cutoffs, lower cutoff < upper cutoff, and a non-empty published Q-validity interval."
    else:
        equation = "Equation: I(Q)=A exp[-(Q sigma)^2]/[1+(Q xi)^4]+B; sigma is interface width and xi is the finite domain scale."
        provenance = "Provenance: smooth-interface Porod Q^-4 asymptote with Gaussian diffuse-boundary damping and an explicit finite-domain low-Q regularization."
        constraints = "Constraints: positive domain scale, non-negative interface width and amplitude, finite background."
    lines = [
        *report_header_lines(profile, f"scattering model: {a.model_name}"),
        f"Sample: {profile.name}",
        f"Model: {a.model_name}",
        equation,
        provenance,
        constraints,
        f'Q window (A^-1): {a.results["q_min_a_inv"]:.8g} to {a.results["q_max_a_inv"]:.8g}',
        f"Parameter values: {json.dumps(pars,sort_keys=True)}",
        f'Uncertainty method: covariance propagation with 95% linearized bands; dQ effective-variance treatment={a.statistics.get("d_q_used",False)}.',
        f'Numerical covariance condition: {a.statistics.get("covariance_condition",float("nan")):.8g}.',
        "Interpretation is limited to the declared finite Q and structural-scale window.",
        "A fitted surface slope is not converted to specific surface area unless absolute scaling and sharp-interface Porod assumptions are separately satisfied.",
        "Non-uniqueness: roughness, finite-size crossover, background, resolution and diffuse-interface damping can be correlated when Q support is insufficient.",
        "Warnings:",
        *([f"- {x}" for x in a.warnings] or ["- none"]),
    ]
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with curve.open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(
            [
                "q_A_inv",
                "measured_cm1",
                "processed_cm1",
                "effective_uncertainty_cm1",
                "fitted_cm1",
                "lower_95_cm1",
                "upper_95_cm1",
                "local_log_slope",
                "weighted_residual",
            ]
        )
        w.writerows(
            zip(
                a.q,
                a.measured_intensity,
                a.processed_intensity,
                a.effective_uncertainty,
                a.fitted_intensity,
                a.fitted_intensity_lower,
                a.fitted_intensity_upper,
                a.results["local_log_slope"],
                a.weighted_residuals,
                strict=True,
            )
        )
    meta.write_text(
        json.dumps(
            {
                "sas_provenance": sas_report_metadata(profile, f"scattering model: {a.model_name}"),
                "model": a.model_name,
                "settings": a.settings,
                "results": a.results,
                "statistics": a.statistics,
                "warnings": a.warnings,
                "report_contract": {
                    "equation": equation,
                    "provenance": provenance,
                    "constraints": constraints,
                },
            },
            indent=2,
            allow_nan=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return [report, curve, meta]


from .aggregate_fractal import (
    COMBINED_FRACTAL_ID,
    MASS_FRACTAL_ID,
    CombinedFractalParameters,
    MassFractalParameters,
    aggregate_support_warnings,
    combined_fractal_components,
    combined_fractal_intensity,
    mass_fractal_intensity,
)


def _aggregate_forward(
    model_id: str, q: np.ndarray, values: dict[str, float]
) -> np.ndarray:
    if model_id == MASS_FRACTAL_ID:
        return mass_fractal_intensity(q, MassFractalParameters(**values))
    if model_id == COMBINED_FRACTAL_ID:
        return combined_fractal_intensity(q, CombinedFractalParameters(**values))
    raise KeyError(model_id)


def fit_aggregate_fractal_profiles(
    profiles: Iterable[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    if model_id == MASS_FRACTAL_ID:
        names = (
            "mass_dimension",
            "primary_unit_nm",
            "correlation_length_nm",
            "amplitude_cm1",
            "background_cm1",
        )
        lower = np.array([1.001, 1e-4, 2e-4, 0.0, -np.inf])
        upper = np.array([2.999, 1e5, 1e6, np.inf, np.inf])
        defaults = {
            "mass_dimension": 2.2,
            "primary_unit_nm": 1.0,
            "correlation_length_nm": 50.0,
            "amplitude_cm1": 1.0,
            "background_cm1": 0.0,
        }
    elif model_id == COMBINED_FRACTAL_ID:
        names = (
            "mass_dimension",
            "surface_dimension",
            "primary_unit_rg_nm",
            "aggregate_rg_nm",
            "amplitude_cm1",
            "background_cm1",
        )
        lower = np.array([1.001, 2.0, 1e-4, 2e-4, 0.0, -np.inf])
        upper = np.array([2.999, 2.999, 1e5, 1e6, np.inf, np.inf])
        defaults = {
            "mass_dimension": 2.2,
            "surface_dimension": 2.5,
            "primary_unit_rg_nm": 1.0,
            "aggregate_rg_nm": 50.0,
            "amplitude_cm1": 1.0,
            "background_cm1": 0.0,
        }
    else:
        raise KeyError(model_id)
    defaults.update({k: float(v) for k, v in initial.items() if k in defaults})
    completed = []
    for profile in profiles:
        prepared = prepare_pdsp_data(profile, preprocessing)
        sigma0 = np.maximum(
            np.asarray(prepared.processed_uncertainty, dtype=float), 1e-12
        )
        sigma = sigma0.copy()

        def unpack(v):
            d = dict(defaults)
            d.update({k: float(x) for k, x in zip(names, v, strict=True)})
            return d

        def invalid(d):
            if model_id == MASS_FRACTAL_ID:
                return d["correlation_length_nm"] <= d["primary_unit_nm"]
            return (
                d["aggregate_rg_nm"] <= d["primary_unit_rg_nm"]
                or d["mass_dimension"] + d["surface_dimension"] >= 5.999
            )

        x0 = np.array([defaults[k] for k in names])
        x0 = np.minimum(
            np.maximum(x0, lower + np.where(np.isfinite(lower), 1e-8, 0)),
            upper - np.where(np.isfinite(upper), 1e-8, 0),
        )
        result = None
        fitted = None
        for _ in range(3 if fit_settings.use_d_q else 1):

            def residual(v):
                d = unpack(v)
                if invalid(d):
                    return np.full(prepared.q.shape, 1e9)
                try:
                    f = _aggregate_forward(model_id, prepared.q, d)
                except ValueError:
                    return np.full(prepared.q.shape, 1e9)
                return (f - prepared.processed_intensity) / sigma

            result = least_squares(
                residual,
                x0,
                bounds=(lower, upper),
                max_nfev=fit_settings.max_iterations,
                xtol=fit_settings.tolerance,
                ftol=fit_settings.tolerance,
                gtol=fit_settings.tolerance,
                loss=(
                    fit_settings.robust_loss
                    if fit_settings.algorithm == "Trust-region least squares"
                    else "linear"
                ),
            )
            x0 = result.x
            d = unpack(x0)
            fitted = _aggregate_forward(model_id, prepared.q, d)
            if fit_settings.use_d_q:
                dq = np.where(
                    np.isfinite(prepared.d_q) & (prepared.d_q >= 0), prepared.d_q, 0.0
                )
                h = np.maximum(prepared.q * 1e-5, 1e-8)
                slope = (
                    _aggregate_forward(model_id, prepared.q + h, d)
                    - _aggregate_forward(model_id, np.maximum(prepared.q - h, 0), d)
                ) / np.maximum(2 * h, 1e-12)
                sigma = np.sqrt(sigma0**2 + (slope * dq) ** 2)
        assert result is not None and fitted is not None
        d = unpack(result.x)
        resid = (prepared.processed_intensity - fitted) / np.maximum(sigma, 1e-12)
        n = len(resid)
        k = len(names)
        chi = float(resid @ resid)
        red = chi / max(n - k, 1)
        jac = np.asarray(result.jac)
        cov = np.linalg.pinv(jac.T @ jac, rcond=1e-12) * red
        cond = float(np.linalg.cond(jac.T @ jac))
        grad = np.zeros((n, k))
        for i in range(k):
            h = max(abs(float(result.x[i])) * 1e-5, 1e-7)
            a = np.array(result.x)
            b = np.array(result.x)
            a[i] += h
            b[i] -= h
            a = np.minimum(np.maximum(a, lower), upper)
            b = np.minimum(np.maximum(b, lower), upper)
            try:
                grad[:, i] = (
                    _aggregate_forward(model_id, prepared.q, unpack(a))
                    - _aggregate_forward(model_id, prepared.q, unpack(b))
                ) / max(a[i] - b[i], 1e-12)
            except ValueError:
                grad[:, i] = 0.0
        var = np.einsum("ij,jk,ik->i", grad, cov, grad)
        band = np.sqrt(np.maximum(var, 0))
        warns = [
            *prepared.warnings,
            *aggregate_support_warnings(model_id, prepared.q, d),
        ]
        if cond > 1e10:
            warns.append(
                "The fitted parameter set is poorly identifiable; covariance is ill-conditioned."
            )
        slopes = local_log_slope(prepared.q, fitted, d.get("background_cm1", 0.0))
        results = {
            **d,
            "local_log_slope": slopes.tolist(),
            "q_min_a_inv": float(prepared.q.min()),
            "q_max_a_inv": float(prepared.q.max()),
        }
        aicc = chi + 2 * k + (2 * k * (k + 1) / max(n - k - 1, 1))
        bic = chi + k * np.log(max(n, 1))
        stats = {
            "chi_square": chi,
            "reduced_chi_square": red,
            "aicc": float(aicc),
            "bic": float(bic),
            "covariance_condition": cond,
            "parameter_names": list(names),
            "covariance": cov.tolist(),
            "d_q_used": bool(fit_settings.use_d_q),
        }
        if model_id == COMBINED_FRACTAL_ID:
            mass_component, surface_component, _ = combined_fractal_components(
                prepared.q, CombinedFractalParameters(**d)
            )
            results["mass_component"] = mass_component.tolist()
            results["surface_component"] = surface_component.tolist()
            scan = {}
            for fixed_name in ("mass_dimension", "surface_dimension"):
                idx = names.index(fixed_name)
                center = float(result.x[idx])
                points = np.clip(
                    center + np.array([-0.08, -0.04, 0.0, 0.04, 0.08]),
                    lower[idx] + 1e-6,
                    upper[idx] - 1e-6,
                )
                rows = []
                free = [j for j in range(k) if j != idx]
                for fixed in points:
                    start = result.x[free]

                    def profile_residual(vfree):
                        v = np.array(result.x)
                        v[idx] = fixed
                        v[free] = vfree
                        dd = unpack(v)
                        if invalid(dd):
                            return np.full(prepared.q.shape, 1e9)
                        try:
                            ff = _aggregate_forward(model_id, prepared.q, dd)
                        except ValueError:
                            return np.full(prepared.q.shape, 1e9)
                        return (ff - prepared.processed_intensity) / sigma

                    pr = least_squares(
                        profile_residual,
                        start,
                        bounds=(lower[free], upper[free]),
                        max_nfev=min(fit_settings.max_iterations, 500),
                    )
                    rows.append([float(fixed), max(0.0, float(pr.fun @ pr.fun) - chi)])
                scan[fixed_name] = rows
            stats["profile_likelihood"] = scan
            if all(max(row[1] for row in rows) < 1.0 for rows in scan.values()):
                warns.append(
                    "Profile-likelihood scans do not strongly constrain both fractal dimensions; two-regime interpretation is underidentified."
                )
        z = np.array([0.0])
        nan = np.array([np.nan])
        analysis = PDSPAnalysis(
            model_name=model_name,
            algorithm=fit_settings.algorithm,
            q=prepared.q,
            measured_intensity=prepared.measured_intensity,
            processed_intensity=prepared.processed_intensity,
            processed_uncertainty=prepared.processed_uncertainty,
            effective_uncertainty=sigma,
            fitted_intensity=fitted,
            fitted_intensity_lower=fitted - 1.96 * band,
            fitted_intensity_upper=fitted + 1.96 * band,
            weighted_residuals=resid,
            radius_nm=nan,
            radius_edges_nm=np.array([np.nan, np.nan]),
            number_probability=z,
            number_density_cm3=z,
            volume_fraction_bin=z,
            volume_fraction_lower=z,
            volume_fraction_upper=z,
            differential_volume_fraction_per_nm=z,
            logarithmic_volume_distribution=z,
            cumulative_volume_fraction=z,
            area_density_per_nm=z,
            logarithmic_area_distribution=z,
            cumulative_area_fraction=z,
            iq0_bin_cm1=z,
            background_cm1=d.get("background_cm1", 0.0),
            results=results,
            statistics=stats,
            settings={
                "family": "Fractal Interfaces and Aggregates",
                "model_id": model_id,
                "parameters": d,
                "preprocessing": asdict(preprocessing),
            },
            warnings=warns,
        )
        profile.model_analysis = analysis
        completed.append(analysis)
    return completed


def write_aggregate_fractal_reports(
    profile: SANSProfile, output_dir: Path
) -> list[Path]:
    a = profile.model_analysis
    if a is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_aggregate_fractal_report.txt"
    curve = out / f"{stem}_aggregate_fractal_curve.csv"
    meta = out / f"{stem}_aggregate_fractal_metadata.json"
    is_combined = a.settings.get("model_id") == COMBINED_FRACTAL_ID
    equation = (
        "Modified Ornstein-Zernike combined mass-surface finite-correlation expression."
        if is_combined
        else "Mildner finite-correlation mass-fractal structure factor multiplied by the spherical primary-unit form factor."
    )
    lines = [
        *report_header_lines(profile, f"scattering model: {a.model_name}"),
        f"Sample: {profile.name}",
        f"Model: {a.model_name}",
        f"Equation: {equation}",
        f'Q window (A^-1): {a.results["q_min_a_inv"]:.8g} to {a.results["q_max_a_inv"]:.8g}',
        f'Parameters and units: {json.dumps(a.settings.get("parameters",{}),sort_keys=True)}',
        f'Uncertainty: covariance propagation with 95% linearized bands; dQ effective variance={a.statistics.get("d_q_used",False)}.',
        f'Covariance condition: {a.statistics.get("covariance_condition",float("nan")):.8g}.',
        "Interpretation: fitted structural scales are phenomenological correlation or primary-unit scales, not automatically unique pore radii.",
        "Model complexity: a second fractal regime requires Q support and profile-likelihood evidence; lower residual alone is insufficient.",
        "Warnings:",
        *([f"- {x}" for x in a.warnings] or ["- none"]),
    ]
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with curve.open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        header = [
            "q_A_inv",
            "measured_cm1",
            "processed_cm1",
            "effective_uncertainty_cm1",
            "fitted_cm1",
            "lower_95_cm1",
            "upper_95_cm1",
            "local_log_slope",
            "weighted_residual",
        ]
        w.writerow(header)
        w.writerows(
            zip(
                a.q,
                a.measured_intensity,
                a.processed_intensity,
                a.effective_uncertainty,
                a.fitted_intensity,
                a.fitted_intensity_lower,
                a.fitted_intensity_upper,
                a.results["local_log_slope"],
                a.weighted_residuals,
                strict=True,
            )
        )
    meta.write_text(
        json.dumps(
            {
                "sas_provenance": sas_report_metadata(profile, f"scattering model: {a.model_name}"),
                "model": a.model_name,
                "settings": a.settings,
                "results": a.results,
                "statistics": a.statistics,
                "warnings": a.warnings,
            },
            indent=2,
            allow_nan=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return [report, curve, meta]

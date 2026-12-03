from __future__ import annotations

# ruff: noqa: B023  # Loop-local closures are consumed synchronously before loop variables advance.
import csv
import json
from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path

import numpy as np
from ._lazy import lazy_callable

from .hierarchical_media import (
    BROAD_PEAK_ID,
    TEUBNER_STREY_ID,
    UNIFIED_ID,
    BroadPeakParameters,
    TeubnerStreyParameters,
    UnifiedLevel,
    broad_peak_intensity,
    hierarchy_warnings,
    teubner_strey_intensity,
    teubner_strey_metrics,
    unified_intensity,
)
from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .pdsp import PDSPFitSettings, PDSPPreprocessingSettings, prepare_pdsp_data

# SciPy/pandas load on first use to keep application start-up fast.
least_squares = lazy_callable("scipy.optimize", "least_squares")


def _empty_arrays():
    z = np.array([0.0])
    nan = np.array([np.nan])
    return z, nan


def _covariance(result, resid, k):
    jac = np.asarray(result.jac)
    n = len(resid)
    red = float(resid @ resid) / max(n - k, 1)
    h = jac.T @ jac
    return np.linalg.pinv(h, rcond=1e-12) * red, float(np.linalg.cond(h)), red


def _band(model, x, cov, lower, upper):
    n = len(model(x))
    k = len(x)
    grad = np.zeros((n, k))
    for i in range(k):
        h = max(abs(float(x[i])) * 1e-5, 1e-7)
        a = np.array(x)
        b = np.array(x)
        a[i] = min(a[i] + h, upper[i])
        b[i] = max(b[i] - h, lower[i])
        den = max(a[i] - b[i], 1e-12)
        try:
            grad[:, i] = (model(a) - model(b)) / den
        except Exception:  # noqa: BLE001
            grad[:, i] = 0
    return np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", grad, cov, grad), 0))


def fit_hierarchical_profiles(
    profiles: Iterable[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    if model_id == UNIFIED_ID:
        count = int(initial.get("level_count", 1))
        if count not in (1, 2, 3):
            raise ValueError("Unified level count must be 1, 2 or 3.")
        names = []
        defaults = {}
        for i in range(1, count + 1):
            names += [f"rg{i}_nm", f"power{i}", f"guinier{i}_cm1", f"power_scale{i}"]
            defaults.update(
                {
                    f"rg{i}_nm": float(initial.get(f"rg{i}_nm", 100 / (5 ** (i - 1)))),
                    f"power{i}": float(initial.get(f"power{i}", 2.2)),
                    f"guinier{i}_cm1": float(initial.get(f"guinier{i}_cm1", 1 / (i))),
                    f"power_scale{i}": float(
                        initial.get(f"power_scale{i}", 1e-4 / (i))
                    ),
                }
            )
        names.append("background_cm1")
        defaults["background_cm1"] = float(initial.get("background_cm1", 0))
        lower = []
        upper = []
        for i in range(count):
            lower += [1e-4, 1.0, 0.0, 0.0]
            upper += [1e6, 4.0, np.inf, np.inf]
        lower.append(-np.inf)
        upper.append(np.inf)
        lower = np.array(lower)
        upper = np.array(upper)
    elif model_id == TEUBNER_STREY_ID:
        names = [
            "periodicity_nm",
            "correlation_length_nm",
            "amplitude_cm1",
            "background_cm1",
        ]
        defaults = {
            "periodicity_nm": 30.0,
            "correlation_length_nm": 8.0,
            "amplitude_cm1": 1.0,
            "background_cm1": 0.0,
        }
        defaults.update({k: float(v) for k, v in initial.items() if k in defaults})
        lower = np.array([1e-4, 1e-4, 0, -np.inf])
        upper = np.array([1e6, 1e6, np.inf, np.inf])
        count = 0
    elif model_id == BROAD_PEAK_ID:
        names = [
            "peak_q_a_inv",
            "correlation_length_nm",
            "peak_scale_cm1",
            "porod_scale",
            "background_cm1",
        ]
        defaults = {
            "peak_q_a_inv": 0.05,
            "correlation_length_nm": 10.0,
            "peak_scale_cm1": 1.0,
            "porod_scale": 1e-6,
            "background_cm1": 0.0,
        }
        defaults.update({k: float(v) for k, v in initial.items() if k in defaults})
        lower = np.array([1e-8, 1e-4, 0, 0, -np.inf])
        upper = np.array([10, 1e6, np.inf, np.inf, np.inf])
        count = 0
    else:
        raise KeyError(model_id)
    complete = []
    for profile in profiles:
        prepared = prepare_pdsp_data(profile, preprocessing)
        sigma0 = np.maximum(np.asarray(prepared.processed_uncertainty, float), 1e-12)
        sigma = sigma0.copy()

        def unpack(v):
            return {**defaults, **{k: float(z) for k, z in zip(names, v, strict=True)}}

        def forward_values(d):
            if model_id == UNIFIED_ID:
                levels = tuple(
                    UnifiedLevel(
                        d[f"rg{i}_nm"],
                        d[f"power{i}"],
                        d[f"guinier{i}_cm1"],
                        d[f"power_scale{i}"],
                    )
                    for i in range(1, count + 1)
                )
                return unified_intensity(prepared.q, levels, d["background_cm1"])[0]
            if model_id == TEUBNER_STREY_ID:
                return teubner_strey_intensity(prepared.q, TeubnerStreyParameters(**d))
            return broad_peak_intensity(prepared.q, BroadPeakParameters(**d))

        def invalid(d):
            if model_id == UNIFIED_ID:
                return any(d[f"rg{i}_nm"] <= d[f"rg{i+1}_nm"] for i in range(1, count))
            if model_id == TEUBNER_STREY_ID:
                return (
                    2 * np.pi * d["correlation_length_nm"] / d["periodicity_nm"] <= 1.0
                )
            return False

        x = np.array([defaults[n] for n in names])
        x = np.minimum(
            np.maximum(x, lower + np.where(np.isfinite(lower), 1e-9, 0)),
            upper - np.where(np.isfinite(upper), 1e-9, 0),
        )
        result = None
        fitted = None
        for _ in range(3 if fit_settings.use_d_q else 1):

            def residual(v):
                d = unpack(v)
                if invalid(d):
                    return np.full(prepared.q.shape, 1e9)
                try:
                    f = forward_values(d)
                except Exception:  # noqa: BLE001
                    return np.full(prepared.q.shape, 1e9)
                return (f - prepared.processed_intensity) / sigma

            result = least_squares(
                residual,
                x,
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
            x = result.x
            d = unpack(x)
            fitted = forward_values(d)
            if fit_settings.use_d_q:
                dq = np.where(
                    np.isfinite(prepared.d_q) & (prepared.d_q >= 0), prepared.d_q, 0.0
                )
                h = np.maximum(prepared.q * 1e-5, 1e-8)

                def f_at(q):
                    if model_id == UNIFIED_ID:
                        levels = tuple(
                            UnifiedLevel(
                                d[f"rg{i}_nm"],
                                d[f"power{i}"],
                                d[f"guinier{i}_cm1"],
                                d[f"power_scale{i}"],
                            )
                            for i in range(1, count + 1)
                        )
                        return unified_intensity(q, levels, d["background_cm1"])[0]
                    if model_id == TEUBNER_STREY_ID:
                        return teubner_strey_intensity(q, TeubnerStreyParameters(**d))
                    return broad_peak_intensity(q, BroadPeakParameters(**d))

                slope = (
                    f_at(prepared.q + h) - f_at(np.maximum(prepared.q - h, 0))
                ) / np.maximum(2 * h, 1e-12)
                sigma = np.sqrt(sigma0**2 + (slope * dq) ** 2)
        assert result is not None and fitted is not None
        d = unpack(result.x)
        resid = (prepared.processed_intensity - fitted) / np.maximum(sigma, 1e-12)
        k = len(names)
        chi = float(resid @ resid)
        cov, cond, red = _covariance(result, resid, k)

        def model_vec(v):
            dd = unpack(v)
            if invalid(dd):
                return fitted
            try:
                return forward_values(dd)
            except Exception:  # noqa: BLE001
                return fitted

        band = _band(model_vec, result.x, cov, lower, upper)
        warning_pars = {**d, "level_count": count} if model_id == UNIFIED_ID else d
        warnings = [
            *prepared.warnings,
            *hierarchy_warnings(model_id, prepared.q, warning_pars),
        ]
        if cond > 1e10:
            warnings.append(
                "The fitted parameter set is poorly identifiable; covariance is ill-conditioned."
            )
        results = {
            **d,
            "q_min_a_inv": float(prepared.q.min()),
            "q_max_a_inv": float(prepared.q.max()),
        }
        stats = {
            "chi_square": chi,
            "reduced_chi_square": red,
            "aicc": float(chi + 2 * k + 2 * k * (k + 1) / max(len(resid) - k - 1, 1)),
            "bic": float(chi + k * np.log(max(len(resid), 1))),
            "covariance_condition": cond,
            "parameter_names": names,
            "covariance": cov.tolist(),
            "d_q_used": bool(fit_settings.use_d_q),
        }
        if model_id == UNIFIED_ID:
            levels = tuple(
                UnifiedLevel(
                    d[f"rg{i}_nm"],
                    d[f"power{i}"],
                    d[f"guinier{i}_cm1"],
                    d[f"power_scale{i}"],
                )
                for i in range(1, count + 1)
            )
            _, terms = unified_intensity(prepared.q, levels, d["background_cm1"])
            results["level_count"] = count
            results["level_components"] = [t.tolist() for t in terms]
            results["crossover_q_a_inv"] = [
                1 / (10 * d[f"rg{i}_nm"]) for i in range(1, count + 1)
            ]
            removal = []
            for i in range(count):
                altered = list(levels)
                old = altered[i]
                altered[i] = UnifiedLevel(old.rg_nm, old.power, 0.0, 0.0)
                f, _ = unified_intensity(
                    prepared.q, tuple(altered), d["background_cm1"]
                )
                rr = (prepared.processed_intensity - f) / np.maximum(sigma, 1e-12)
                removal.append(float(rr @ rr - chi))
            stats["level_removal_delta_chi_square"] = removal
            if count > 1 and any(x < 2.0 for x in removal):
                warnings.append(
                    "At least one unified level has weak component-removal evidence; the selected complexity may not be supported."
                )
        elif model_id == TEUBNER_STREY_ID:
            results.update(teubner_strey_metrics(TeubnerStreyParameters(**d)))
        else:
            results.update(
                {
                    "peak_q_a_inv": d["peak_q_a_inv"],
                    "effective_spacing_nm": 2 * np.pi / d["peak_q_a_inv"] / 10,
                }
            )
        z, nan = _empty_arrays()
        a = PDSPAnalysis(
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
            background_cm1=float(d.get("background_cm1", 0)),
            results=results,
            statistics=stats,
            settings={
                "family": "Hierarchical and Bicontinuous Media",
                "model_id": model_id,
                "parameters": d,
                "level_count": count,
                "preprocessing": asdict(preprocessing),
            },
            warnings=warnings,
        )
        profile.model_analysis = a
        complete.append(a)
    return complete


def write_hierarchical_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    a = profile.model_analysis
    if a is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_hierarchical_report.txt"
    curve = out / f"{stem}_hierarchical_curve.csv"
    meta = out / f"{stem}_hierarchical_metadata.json"
    lines = [
        *report_header_lines(profile, f"scattering model: {a.model_name}"),
        f"Sample: {profile.name}",
        f"Model: {a.model_name}",
        f'Q window (A^-1): {a.results["q_min_a_inv"]:.8g} to {a.results["q_max_a_inv"]:.8g}',
        "Assumptions and equation provenance are model-specific and recorded in metadata/registry.",
        "Unified-level Rg values are phenomenological structural scales and are not automatically unique pore radii.",
        "Uncertainty: covariance propagation with dQ effective-variance treatment.",
        f'AICc: {a.statistics.get("aicc",float("nan")):.8g}; BIC: {a.statistics.get("bic",float("nan")):.8g}.',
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

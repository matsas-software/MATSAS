from __future__ import annotations

# ruff: noqa: B023  # Loop-local closures are consumed synchronously before loop variables advance.
import csv
import json
from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path

import numpy as np
from ._lazy import lazy_callable

from .interaction_media import (
    MAX_RADIUS_POLYDISPERSITY,
    SCREENED_CHARGE_ID,
    SQUARE_WELL_ID,
    STICKY_SPHERE_ID,
    InteractionParameters,
    coupled_intensity,
    interaction_warnings,
)
from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .pdsp import PDSPFitSettings, PDSPPreprocessingSettings, prepare_pdsp_data

# SciPy/pandas load on first use to keep application start-up fast.
least_squares = lazy_callable("scipy.optimize", "least_squares")


def _bounds(model_id: str):
    names = ["radius_nm", "volume_fraction", "scale_cm1", "background_cm1"]
    lo = [0.05, 0.0, 0.0, -np.inf]
    hi = [1e4, 0.59, np.inf, np.inf]
    if model_id == STICKY_SPHERE_ID:
        names += ["stickiness"]
        lo += [0.005]
        hi += [10.0]
    elif model_id == SQUARE_WELL_ID:
        names += ["well_depth_kbt", "well_width_ratio"]
        lo += [0.0, 1.001]
        hi += [1.499, 1.5]
        hi[1] = 0.079
    elif model_id == SCREENED_CHARGE_ID:
        names += ["charge_e", "screening_length_nm"]
        lo += [0.0, 0.05]
        hi += [200.0, 1e4]
    return names, np.asarray(lo, float), np.asarray(hi, float)


def fit_interaction_profiles(
    profiles: Iterable[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    defaults = asdict(InteractionParameters())
    defaults.update(initial)
    names, lo, hi = _bounds(model_id)
    if float(defaults.get("radius_polydispersity", 0.0)) > 0.0:
        # A non-zero starting width switches on the Schulz-polydisperse form factor and fits its width.
        names = [*names, "radius_polydispersity"]
        lo = np.append(lo, 0.0)
        hi = np.append(hi, MAX_RADIUS_POLYDISPERSITY)
    done = []
    panel_temperature_k = float(defaults.get("temperature_k", 298.15))
    for profile in profiles:
        d = prepare_pdsp_data(profile, preprocessing)
        sigma0 = np.maximum(d.processed_uncertainty, 1e-12)
        sigma = sigma0.copy()
        # The sample temperature in the Properties table is used when it is entered.
        state_defaults = dict(defaults)
        temperature_source = "Analysis panel"
        if getattr(profile, "temperature_c", None) is not None:
            state_defaults["temperature_k"] = float(profile.temperature_c) + 273.15
            temperature_source = "Properties table"
        else:
            state_defaults["temperature_k"] = panel_temperature_k

        def unpack(v, state_defaults=state_defaults):
            values = {
                **state_defaults,
                **{k: float(x) for k, x in zip(names, v, strict=True)},
            }
            return InteractionParameters(
                **{k: values[k] for k in InteractionParameters.__dataclass_fields__}
            )

        def forward(v, q=None):
            return coupled_intensity(d.q if q is None else q, model_id, unpack(v))[0]

        x = np.asarray([defaults[n] for n in names], float)
        x = np.minimum(
            np.maximum(x, lo + np.where(np.isfinite(lo), 1e-10, 0)),
            hi - np.where(np.isfinite(hi), 1e-10, 0),
        )
        result = None
        fitted = None
        for _ in range(3 if fit_settings.use_d_q else 1):

            def residual(v):
                try:
                    return (forward(v) - d.processed_intensity) / sigma
                except Exception:  # noqa: BLE001
                    return np.full(d.q.shape, 1e9)

            result = least_squares(
                residual,
                x,
                bounds=(lo, hi),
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
            fitted = forward(x)
            if fit_settings.use_d_q:
                dq = np.where(np.isfinite(d.d_q) & (d.d_q >= 0), d.d_q, 0)
                h = np.maximum(d.q * 1e-5, 1e-8)
                slope = (
                    forward(x, d.q + h) - forward(x, np.maximum(d.q - h, 1e-12))
                ) / np.maximum(2 * h, 1e-12)
                sigma = np.sqrt(sigma0**2 + (slope * dq) ** 2)
        assert result is not None and fitted is not None
        p = unpack(result.x)
        total, details = coupled_intensity(d.q, model_id, p)
        resid = (d.processed_intensity - total) / np.maximum(sigma, 1e-12)
        jac = np.asarray(result.jac)
        hess = jac.T @ jac
        red = float(resid @ resid) / max(len(resid) - len(names), 1)
        cov = np.linalg.pinv(hess, rcond=1e-12) * red
        cond = float(np.linalg.cond(hess))
        gradients = np.zeros((len(total), len(names)))
        for j in range(len(names)):
            step = max(abs(result.x[j]) * 1e-5, 1e-7)
            a = result.x.copy()
            b = result.x.copy()
            a[j] = min(a[j] + step, hi[j])
            b[j] = max(b[j] - step, lo[j])
            gradients[:, j] = (forward(a) - forward(b)) / max(a[j] - b[j], 1e-12)
        band = np.sqrt(
            np.maximum(np.einsum("ij,jk,ik->i", gradients, cov, gradients), 0)
        )
        warnings = [*d.warnings, *interaction_warnings(d.q, model_id, p)]
        if cond > 1e10:
            warnings.append(
                "The interaction covariance is ill-conditioned; shape, concentration, and interaction parameters are not uniquely separated."
            )
        vals = asdict(p)
        chi = float(resid @ resid)
        k = len(names)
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
        results = {
            **vals,
            **details,
            "temperature_source": temperature_source,
            "q_min_a_inv": float(d.q.min()),
            "q_max_a_inv": float(d.q.max()),
            "form_factor_normalization": (
                "sealed homogeneous sphere P(0)=1"
                if p.radius_polydispersity <= 1.0e-6
                else "Schulz-averaged homogeneous sphere, V^2-weighted, P(0)=1"
            ),
        }
        z = np.zeros(1)
        a = PDSPAnalysis(
            model_name=model_name,
            algorithm=fit_settings.algorithm,
            q=d.q,
            measured_intensity=d.measured_intensity,
            processed_intensity=d.processed_intensity,
            processed_uncertainty=d.processed_uncertainty,
            effective_uncertainty=sigma,
            fitted_intensity=total,
            fitted_intensity_lower=total - 1.96 * band,
            fitted_intensity_upper=total + 1.96 * band,
            weighted_residuals=resid,
            radius_nm=np.array([p.radius_nm]),
            radius_edges_nm=np.array([0.5 * p.radius_nm, 1.5 * p.radius_nm]),
            number_probability=np.ones(1),
            number_density_cm3=z,
            volume_fraction_bin=np.array([p.volume_fraction]),
            volume_fraction_lower=z,
            volume_fraction_upper=z,
            differential_volume_fraction_per_nm=z,
            logarithmic_volume_distribution=z,
            cumulative_volume_fraction=np.array([p.volume_fraction]),
            area_density_per_nm=z,
            logarithmic_area_distribution=z,
            cumulative_area_fraction=np.ones(1),
            iq0_bin_cm1=z,
            background_cm1=p.background_cm1,
            results=results,
            statistics=stats,
            settings={
                "family": "Pore Spatial Correlations and Interactions",
                "model_id": model_id,
                "parameters": vals,
                "preprocessing": asdict(preprocessing),
                "compatibility_decision": "qualified sealed-sphere P(q) times selected S(q)",
            },
            warnings=warnings,
        )
        profile.model_analysis = a
        done.append(a)
    return done


def write_interaction_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    a = profile.model_analysis
    if a is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_interaction_report.txt"
    curve = out / f"{stem}_interaction_curve.csv"
    meta = out / f"{stem}_interaction_metadata.json"
    report.write_text(
        "\n".join(
            [
                *report_header_lines(profile, f"scattering model: {a.model_name}"),
                f"Sample: {profile.name}",
                f"Model: {a.model_name}",
                f'Effective radius (nm): {a.results.get("radius_nm")}',
                f'Volume fraction: {a.results.get("volume_fraction")}',
                f'Interaction peak Q (A^-1): {a.results.get("interaction_peak_q_a_inv")}',
                f'Compressibility limit: {a.results.get("compressibility_limit")}',
                f'Effective spacing (nm): {a.results.get("effective_spacing_nm")}',
                str(a.results.get("coupling_convention", "")),
                "Uncertainty: covariance with dQ effective variance.",
                "Warnings:",
                *([f"- {x}" for x in a.warnings] or ["- none"]),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    form = np.asarray(a.results["form_factor"], float)
    sq = np.asarray(a.results["structure_factor"], float)
    with curve.open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(
            [
                "q_A_inv",
                "form_factor",
                "structure_factor",
                "total_cm1",
                "measured_cm1",
                "weighted_residual",
            ]
        )
        w.writerows(
            zip(
                a.q,
                form,
                sq,
                a.fitted_intensity,
                a.measured_intensity,
                a.weighted_residuals,
                strict=True,
            )
        )
    serial_results = {
        k: (v.tolist() if isinstance(v, np.ndarray) else v)
        for k, v in a.results.items()
    }
    meta.write_text(
        json.dumps(
            {
                "sas_provenance": sas_report_metadata(profile, f"scattering model: {a.model_name}"),
                "model": a.model_name,
                "settings": a.settings,
                "results": serial_results,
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

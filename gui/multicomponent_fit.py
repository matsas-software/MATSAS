from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
from ._lazy import lazy_callable

from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .contrast_series import validate_contrast_series
from .multicomponent_media import (
    ComponentState,
    component_warnings,
    dab_component_intensity,
)
from .pdsp import PDSPFitSettings, PDSPPreprocessingSettings, prepare_pdsp_data

# SciPy/pandas load on first use to keep application start-up fast.
least_squares = lazy_callable("scipy.optimize", "least_squares")


def fit_contrast_profiles(
    profiles: list[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    initial: dict[str, object],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    if not profiles:
        return []
    triplets = initial.get("sld_triplets", [])
    if not isinstance(triplets, list):
        raise TypeError(
            "Contrast-series SLD values must be supplied as a list of triplets."
        )
    if len(triplets) not in (0, len(profiles)):
        raise ValueError(
            "Supply one SLD triplet per selected dataset, or store all three SLDs in each profile."
        )
    slds = []
    for i, p in enumerate(profiles):
        if triplets:
            row = tuple(float(x) for x in triplets[i])
        else:
            if p.sld1_1e6_a2 is None or p.sld2_1e6_a2 is None or p.sld3_1e6_a2 is None:
                raise ValueError(
                    f"{p.name}: every contrast dataset requires SLD₁, SLD₂ and SLD₃ in the Properties table."
                )
            row = (float(p.sld1_1e6_a2), float(p.sld2_1e6_a2), float(p.sld3_1e6_a2))
        if len(row) != 3:
            raise ValueError("Each SLD row must contain exactly three values.")
        slds.append(row)
    series_validation = validate_contrast_series(profiles, slds)
    prepared = [prepare_pdsp_data(p, preprocessing) for p in profiles]
    solid = float(initial.get("solid_fraction", 0.7))
    third = float(initial.get("third_fraction", 0.1))
    unc = float(initial.get("sld_uncertainty_1e6_a2", 0))
    xi = float(initial.get("correlation_length_nm", 10))
    calibration = float(initial.get("calibration_scale", 1))
    b0 = float(initial.get("background_cm1", 0))
    names = [
        "correlation_length_nm",
        "calibration_scale",
        *[f"background_{i+1}_cm1" for i in range(len(profiles))],
    ]
    x0 = np.array([xi, calibration, *([b0] * len(profiles))])
    lo = np.r_[1e-4, 0, np.full(len(profiles), -np.inf)]
    hi = np.r_[1e5, 10, np.full(len(profiles), np.inf)]
    sigmas = [np.maximum(d.processed_uncertainty, 1e-12) for d in prepared]

    def state(v, i):
        return ComponentState(
            solid, third, float(v[0]), float(v[1]), float(v[i + 2]), unc
        )

    def pred(v, i, q=None):
        return dab_component_intensity(
            prepared[i].q if q is None else q, state(v, i), slds[i]
        )[0]

    for _ in range(3 if fit_settings.use_d_q else 1):

        def residual(v):
            try:
                return np.concatenate(
                    [
                        (pred(v, i) - d.processed_intensity) / sigmas[i]
                        for i, d in enumerate(prepared)
                    ]
                )
            except Exception:  # noqa: BLE001
                return np.full(sum(len(d.q) for d in prepared), 1e9)

        result = least_squares(
            residual,
            x0,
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
        x0 = result.x
        if fit_settings.use_d_q:
            for i, d in enumerate(prepared):
                dq = np.where(np.isfinite(d.d_q) & (d.d_q >= 0), d.d_q, 0)
                h = np.maximum(d.q * 1e-5, 1e-8)
                sl = (
                    pred(x0, i, d.q + h) - pred(x0, i, np.maximum(d.q - h, 1e-12))
                ) / np.maximum(2 * h, 1e-12)
                sigmas[i] = np.sqrt(
                    np.maximum(d.processed_uncertainty, 1e-12) ** 2 + (sl * dq) ** 2
                )
    resid_all = np.concatenate(
        [
            (pred(x0, i) - d.processed_intensity) / sigmas[i]
            for i, d in enumerate(prepared)
        ]
    )
    jac = np.asarray(result.jac)
    hess = jac.T @ jac
    red = float(resid_all @ resid_all) / max(len(resid_all) - len(names), 1)
    cov = np.linalg.pinv(hess, rcond=1e-12) * red
    cond = float(np.linalg.cond(hess))
    out = []
    for i, (profile, d) in enumerate(zip(profiles, prepared, strict=True)):
        st = state(x0, i)
        y, details = dab_component_intensity(d.q, st, slds[i])
        resid = (d.processed_intensity - y) / sigmas[i]
        gradients = np.zeros((len(y), len(names)))
        for j in range(len(names)):
            step = max(abs(x0[j]) * 1e-5, 1e-7)
            a = x0.copy()
            b = x0.copy()
            a[j] = min(a[j] + step, hi[j])
            b[j] = max(b[j] - step, lo[j])
            gradients[:, j] = (pred(a, i) - pred(b, i)) / max(a[j] - b[j], 1e-12)
        param = np.sqrt(
            np.maximum(np.einsum("ij,jk,ik->i", gradients, cov, gradients), 0)
        )
        band = np.sqrt(param**2 + np.asarray(details["sld_property_sigma_cm1"]) ** 2)
        warnings = [*d.warnings, *series_validation.warnings, *component_warnings(d.q, st, slds[i])]
        if cond > 1e10:
            warnings.append(
                "Shared structural and contrast-scale parameters are covariance-ill-conditioned; the contrast series is not uniquely resolved."
            )
        stats = {
            "reduced_chi_square": red,
            "covariance_condition": cond,
            "parameter_names": names,
            "covariance": cov.tolist(),
            "d_q_used": bool(fit_settings.use_d_q),
            "joint_dataset_count": len(profiles),
        }
        results = {
            **asdict(st),
            **details,
            "sld_triplet_1e6_a2": slds[i],
            "shared_correlation_length_nm": float(x0[0]),
            "shared_calibration_scale": float(x0[1]),
            "dataset_index": i,
            "scattering_technique": profile.technique.value,
            "contrast_series_parameter": series_validation.varying_quantity,
            "contrast_series_value": series_validation.values[i],
        }
        z = np.zeros(1)
        a = PDSPAnalysis(
            model_name=model_name,
            algorithm=fit_settings.algorithm,
            q=d.q,
            measured_intensity=d.measured_intensity,
            processed_intensity=d.processed_intensity,
            processed_uncertainty=d.processed_uncertainty,
            effective_uncertainty=sigmas[i],
            fitted_intensity=y,
            fitted_intensity_lower=y - 1.96 * band,
            fitted_intensity_upper=y + 1.96 * band,
            weighted_residuals=resid,
            radius_nm=np.array([st.correlation_length_nm]),
            radius_edges_nm=np.array(
                [0.5 * st.correlation_length_nm, 1.5 * st.correlation_length_nm]
            ),
            number_probability=np.ones(1),
            number_density_cm3=z,
            volume_fraction_bin=np.array([st.third_fraction]),
            volume_fraction_lower=z,
            volume_fraction_upper=z,
            differential_volume_fraction_per_nm=z,
            logarithmic_volume_distribution=z,
            cumulative_volume_fraction=np.array([st.third_fraction]),
            area_density_per_nm=z,
            logarithmic_area_distribution=z,
            cumulative_area_fraction=np.ones(1),
            iq0_bin_cm1=z,
            background_cm1=st.background_cm1,
            results=results,
            statistics=stats,
            settings={
                "family": "Multiphase and Contrast-Variation Media",
                "model_id": model_id,
                "reference_provenance": str(
                    initial.get("reference_provenance", "user supplied")
                ),
                "densities_g_cm3": initial.get(
                    "densities_g_cm3",
                    [
                        getattr(profile, "density1_g_cm3", None),
                        getattr(profile, "density2_g_cm3", None),
                        getattr(profile, "density3_g_cm3", None),
                    ],
                ),
                "preprocessing": asdict(preprocessing),
                "contrast_series": series_validation.as_record(),
            },
            warnings=warnings,
        )
        profile.model_analysis = a
        out.append(a)
    return out


def write_contrast_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    a = profile.model_analysis
    if a is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_contrast_report.txt"
    curve = out / f"{stem}_contrast_curve.csv"
    meta = out / f"{stem}_contrast_metadata.json"
    report.write_text(
        "\n".join(
            [
                *report_header_lines(profile, f"scattering model: {a.model_name}"),
                f"Sample: {profile.name}",
                f"Model: {a.model_name}",
                f'Fractions: {a.results.get("fractions")}',
                f'SLD triplet (10^-6 A^-2): {a.results.get("sld_triplet_1e6_a2")}',
                f'Contrast variance (A^-4): {a.results.get("contrast_variance_a4")}',
                f'Theoretical invariant (A^-4): {a.results.get("theoretical_invariant_a4")}',
                f'Shared correlation length (nm): {a.results.get("shared_correlation_length_nm")}',
                f'Reference provenance: {a.settings.get("reference_provenance")}',
                "Pairwise morphology is not claimed unique from one one-dimensional contrast dataset.",
                "Warnings:",
                *([f"- {x}" for x in a.warnings] or ["- none"]),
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
                a.fitted_intensity,
                a.fitted_intensity_lower,
                a.fitted_intensity_upper,
                a.weighted_residuals,
                strict=True,
            )
        )
    sr = {
        k: (v.tolist() if isinstance(v, np.ndarray) else v)
        for k, v in a.results.items()
    }
    meta.write_text(
        json.dumps(
            {
                "sas_provenance": sas_report_metadata(profile, f"scattering model: {a.model_name}"),
                "model": a.model_name,
                "settings": a.settings,
                "results": sr,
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

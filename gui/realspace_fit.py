from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np

from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .pdsp import PDSPPreprocessingSettings, prepare_pdsp_data
from .realspace_media import (
    CORRELATION_ID,
    FINITE_IFT_ID,
    IFTSettings,
    finite_object_ift,
    isotropic_correlation,
    scan_dmax,
)


def fit_realspace_profiles(
    profiles: list[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    settings: dict[str, object],
) -> list[PDSPAnalysis]:
    analyses: list[PDSPAnalysis] = []
    for profile in profiles:
        data = prepare_pdsp_data(profile, preprocessing)
        if model_id == FINITE_IFT_ID:
            dmax = float(settings["dmax_nm"])
            bins = int(settings["r_bins"])
            positivity = bool(settings["positivity"])
            if bool(settings.get("scan_dmax", False)):
                low = float(settings["dmax_min_nm"])
                high = float(settings["dmax_max_nm"])
                count = int(settings["dmax_count"])
                if not 3 <= count <= 15 or low <= 0 or high <= low:
                    raise ValueError(
                        "Dmax scan settings are outside the qualified range."
                    )
                result = scan_dmax(
                    data.q,
                    data.processed_intensity,
                    data.processed_uncertainty,
                    data.d_q,
                    np.linspace(low, high, count),
                    bins,
                    positivity,
                )
            else:
                raw = settings.get("regularization")
                regularization = None if raw in (None, "") else float(raw)
                result = finite_object_ift(
                    data.q,
                    data.processed_intensity,
                    data.processed_uncertainty,
                    data.d_q,
                    IFTSettings(dmax, bins, regularization, positivity),
                )
            r = np.asarray(result["r_nm"], dtype=float)
            distribution = np.asarray(result["p_r"], dtype=float)
            sigma_r = np.asarray(result["p_sigma"], dtype=float)
            reconstructed = np.asarray(result["reconstructed_intensity"], dtype=float)
            reconstructed_sigma = np.asarray(result["reconstructed_sigma"], dtype=float)
            weighted_residuals = np.asarray(result["weighted_residuals"], dtype=float)
            effective_sigma = np.asarray(result["effective_uncertainty"], dtype=float)
            warnings = list(data.warnings)
            if float(result["effective_dof"]) > 0.8 * len(data.q):
                warnings.append(
                    "The inverse solution has high effective degrees of freedom and may be weakly regularized."
                )
            if data.q.min() * float(result["dmax_nm"]) * 10.0 > 1.0:
                warnings.append(
                    "The retained Q range does not strongly constrain the low-Q information needed for Dmax and I(0)."
                )
            results = {
                "r_nm": r,
                "p_r": distribution,
                "p_sigma": sigma_r,
                "dmax_nm": float(result["dmax_nm"]),
                "rg_nm": float(result["rg_nm"]),
                "i0_cm1": float(result["i0"]),
                "regularization": float(result["regularization"]),
                "regularization_scan": result["regularization_scan"],
                "dmax_scan": result.get("dmax_scan", []),
                "effective_dof": float(result["effective_dof"]),
                "gcv": float(result["gcv"]),
                "positivity": bool(result["positivity"]),
                "d_q_used": bool(result["d_q_used"]),
                "reconstructed_intensity": reconstructed,
            }
            statistics = {
                "gcv": float(result["gcv"]),
                "effective_dof": float(result["effective_dof"]),
                "d_q_used": bool(result["d_q_used"]),
                "regularization": float(result["regularization"]),
                "covariance": np.asarray(result["covariance"]).tolist(),
            }
            lower = reconstructed - 1.96 * reconstructed_sigma
            upper = reconstructed + 1.96 * reconstructed_sigma
        elif model_id == CORRELATION_ID:
            volume_fraction = settings.get("volume_fraction")
            if volume_fraction in (None, ""):
                volume_fraction = None
            else:
                volume_fraction = float(volume_fraction)
            result = isotropic_correlation(
                data.q,
                data.processed_intensity,
                data.processed_uncertainty,
                data.d_q,
                float(settings["r_max_nm"]),
                int(settings["r_bins"]),
                volume_fraction,
            )
            r = np.asarray(result["r_nm"], dtype=float)
            distribution = np.asarray(result["gamma_r"], dtype=float)
            sigma_r = np.asarray(result["gamma_sigma"], dtype=float)
            reconstructed = np.asarray(result["reconstructed_intensity"], dtype=float)
            effective_sigma = np.asarray(result["effective_uncertainty"], dtype=float)
            weighted_residuals = (
                data.processed_intensity - reconstructed
            ) / effective_sigma
            warnings = list(data.warnings)
            if data.q.min() * float(settings["r_max_nm"]) * 10.0 > 0.5:
                warnings.append(
                    "The low-Q limit is insufficiently covered for a long-range correlation interpretation."
                )
            if volume_fraction is None:
                warnings.append(
                    "Specific surface is omitted because no physical volume fraction was supplied."
                )
            results = {
                "r_nm": r,
                "gamma_r": distribution,
                "gamma_sigma": sigma_r,
                "characteristic_length_nm": float(result["characteristic_length_nm"]),
                "specific_surface_nm_inv": result["specific_surface_nm_inv"],
                "volume_fraction": volume_fraction,
                "taper_points": int(result["taper_points"]),
                "d_q_used": bool(result["d_q_used"]),
                "reconstructed_intensity": reconstructed,
            }
            statistics = {
                "d_q_used": bool(result["d_q_used"]),
                "taper_points": int(result["taper_points"]),
            }
            lower = reconstructed - 1.96 * effective_sigma
            upper = reconstructed + 1.96 * effective_sigma
        else:
            raise ValueError("Unknown real-space model.")
        norm = np.maximum(distribution, 0.0)
        norm_sum = float(np.trapezoid(norm, r)) if r.size > 1 else float(norm.sum())
        probability = norm / max(norm_sum, 1e-30)
        edges = np.linspace(
            0.0, float(r.max()) + (r[1] - r[0] if r.size > 1 else 1.0), r.size + 1
        )
        zeros = np.zeros_like(r)
        analysis = PDSPAnalysis(
            model_name=model_name,
            algorithm=(
                "Regularized real-space transform"
                if model_id == FINITE_IFT_ID
                else "Isotropic radial transform"
            ),
            q=data.q,
            measured_intensity=data.measured_intensity,
            processed_intensity=data.processed_intensity,
            processed_uncertainty=data.processed_uncertainty,
            effective_uncertainty=effective_sigma,
            fitted_intensity=reconstructed,
            fitted_intensity_lower=lower,
            fitted_intensity_upper=upper,
            weighted_residuals=weighted_residuals,
            radius_nm=r,
            radius_edges_nm=edges,
            number_probability=probability,
            number_density_cm3=zeros,
            volume_fraction_bin=zeros,
            volume_fraction_lower=zeros,
            volume_fraction_upper=zeros,
            differential_volume_fraction_per_nm=zeros,
            logarithmic_volume_distribution=zeros,
            cumulative_volume_fraction=np.cumsum(probability)
            / max(np.sum(probability), 1e-30),
            area_density_per_nm=zeros,
            logarithmic_area_distribution=zeros,
            cumulative_area_fraction=np.cumsum(probability)
            / max(np.sum(probability), 1e-30),
            iq0_bin_cm1=zeros,
            background_cm1=0.0,
            results=results,
            statistics=statistics,
            settings={
                "family": "Real-Space Porous-Media Analysis",
                "model_id": model_id,
                "realspace_settings": dict(settings),
                "preprocessing": asdict(preprocessing),
            },
            warnings=warnings,
        )
        profile.model_analysis = analysis
        analyses.append(analysis)
    return analyses


def write_realspace_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    analysis = profile.model_analysis
    if analysis is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_realspace_report.txt"
    curve = out / f"{stem}_realspace_curve.csv"
    real = out / f"{stem}_realspace_distribution.csv"
    meta = out / f"{stem}_realspace_metadata.json"
    lines = [*report_header_lines(profile, f"scattering model: {analysis.model_name}"), f"Sample: {profile.name}", f"Model: {analysis.model_name}"]
    if "p_r" in analysis.results:
        lines += [
            f"Dmax (nm): {analysis.results.get('dmax_nm')}",
            f"Rg (nm): {analysis.results.get('rg_nm')}",
            f"I(0) (cm^-1): {analysis.results.get('i0_cm1')}",
            f"Regularization: {analysis.results.get('regularization')}",
            f"Effective degrees of freedom: {analysis.results.get('effective_dof')}",
        ]
    else:
        lines += [
            f"Characteristic correlation length (nm): {analysis.results.get('characteristic_length_nm')}",
            f"Specific surface (nm^-1): {analysis.results.get('specific_surface_nm_inv')}",
            f"Volume fraction: {analysis.results.get('volume_fraction')}",
        ]
    lines += [
        "Finite-object p(r) and statistically isotropic correlation interpretations use separate assumption contracts.",
        "Chord-length and interface-distance outputs are omitted because this release does not expose an independently validated inversion for them.",
        "Warnings:",
        *([f"- {item}" for item in analysis.warnings] or ["- none"]),
    ]
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with curve.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["q_A_inv", "measured_cm1", "reconstructed_cm1", "effective_sigma_cm1"]
        )
        writer.writerows(
            zip(
                analysis.q,
                analysis.measured_intensity,
                analysis.fitted_intensity,
                analysis.effective_uncertainty,
                strict=True,
            )
        )
    r = np.asarray(analysis.results["r_nm"])
    values = np.asarray(analysis.results.get("p_r", analysis.results.get("gamma_r")))
    sigma = np.asarray(
        analysis.results.get("p_sigma", analysis.results.get("gamma_sigma"))
    )
    with real.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["r_nm", "value", "sigma"])
        writer.writerows(zip(r, values, sigma, strict=True))

    def convert(value):
        if isinstance(value, np.ndarray):
            return value.tolist()
        if isinstance(value, dict):
            return {key: convert(item) for key, item in value.items()}
        if isinstance(value, list):
            return [convert(item) for item in value]
        return value

    meta.write_text(
        json.dumps(
            {
                "sas_provenance": sas_report_metadata(profile, f"scattering model: {analysis.model_name}"),
                "settings": analysis.settings,
                "results": convert(analysis.results),
                "statistics": convert(analysis.statistics),
                "warnings": analysis.warnings,
            },
            indent=2,
            allow_nan=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return [report, curve, real, meta]

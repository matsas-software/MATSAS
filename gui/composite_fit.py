from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
from ._lazy import lazy_callable

from .composite_media import (
    CompositionGraph,
    composition_intensity,
    graph_from_kinds,
    graph_with_scales,
)
from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .pdsp import PDSPFitSettings, PDSPPreprocessingSettings, prepare_pdsp_data

# SciPy/pandas load on first use to keep application start-up fast.
lsq_linear = lazy_callable("scipy.optimize", "lsq_linear")


def _design(q: np.ndarray, graph: CompositionGraph) -> np.ndarray:
    columns = []
    for item in graph.components:
        single = CompositionGraph(
            (type(item)("c01", item.kind, 1.0, dict(item.parameters)),),
            (),
            0.0,
            graph.template_name,
        )
        columns.append(composition_intensity(q, single)[0])
    return np.column_stack([*columns, np.ones_like(q)])


def _fit_linear(
    design: np.ndarray, measured: np.ndarray, sigma: np.ndarray
) -> tuple[np.ndarray, np.ndarray, float]:
    weighted = design / sigma[:, None]
    target = measured / sigma
    lower = np.r_[np.zeros(design.shape[1] - 1), -np.inf]
    upper = np.full(design.shape[1], np.inf)
    result = lsq_linear(
        weighted, target, bounds=(lower, upper), lsmr_tol="auto", max_iter=1000
    )
    if not result.success:
        raise ValueError("Bounded component-scale fit did not converge.")
    residual = (design @ result.x - measured) / sigma
    return result.x, residual, float(residual @ residual)


def _profile_scores(
    design: np.ndarray, measured: np.ndarray, sigma: np.ndarray, optimum: np.ndarray
) -> dict[str, list[list[float]]]:
    out: dict[str, list[list[float]]] = {}
    component_count = design.shape[1] - 1
    for index in range(component_count):
        base = max(float(optimum[index]), 1e-12)
        rows = []
        for factor in np.linspace(0.0, 2.0, 9):
            fixed = base * float(factor)
            keep = [j for j in range(design.shape[1]) if j != index]
            adjusted = measured - fixed * design[:, index]
            _vector, _residual, score = _fit_linear(design[:, keep], adjusted, sigma)
            rows.append([fixed, score])
        out[f"c{index + 1:02d}"] = rows
    return out


def fit_composite_profiles(
    profiles: list[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_name: str,
    kinds: tuple[str, ...],
    template_name: str,
    background_cm1: float,
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    if not profiles:
        return []
    base_graph = graph_from_kinds(kinds, background_cm1, template_name)
    analyses: list[PDSPAnalysis] = []
    for profile in profiles:
        data = prepare_pdsp_data(profile, preprocessing)
        sigma = np.maximum(data.processed_uncertainty, 1e-12)
        design = _design(data.q, base_graph)
        progression = []
        vector = None
        residual = None
        score = None
        for count in range(1, len(base_graph.components) + 1):
            subset = np.column_stack([design[:, :count], design[:, -1]])
            trial, trial_residual, trial_score = _fit_linear(
                subset, data.processed_intensity, sigma
            )
            progression.append({"component_count": count, "chi_square": trial_score})
            if count == len(base_graph.components):
                vector, residual, score = trial, trial_residual, trial_score
        assert vector is not None and residual is not None and score is not None
        if fit_settings.use_d_q:
            for _ in range(3):
                pred = design @ vector
                slope = np.gradient(pred, data.q)
                dq = np.where(np.isfinite(data.d_q) & (data.d_q >= 0), data.d_q, 0.0)
                sigma = np.sqrt(
                    np.maximum(data.processed_uncertainty, 1e-12) ** 2
                    + (slope * dq) ** 2
                )
                vector, residual, score = _fit_linear(
                    design, data.processed_intensity, sigma
                )
        fitted_graph = graph_with_scales(base_graph, vector[:-1], vector[-1])
        fitted, details = composition_intensity(data.q, fitted_graph)
        weighted = design / sigma[:, None]
        normal = weighted.T @ weighted
        dof = max(len(data.q) - len(vector), 1)
        reduced = score / dof
        covariance = np.linalg.pinv(normal, rcond=1e-12) * reduced
        prediction_variance = np.maximum(
            np.einsum("ij,jk,ik->i", design, covariance, design), 0.0
        )
        band = np.sqrt(prediction_variance)
        n = len(data.q)
        k = len(vector)
        aic = n * np.log(max(score / n, 1e-300)) + 2 * k
        aicc = aic + 2 * k * (k + 1) / max(n - k - 1, 1)
        bic = n * np.log(max(score / n, 1e-300)) + k * np.log(max(n, 2))
        removal = {}
        for index, item in enumerate(base_graph.components):
            keep = [j for j in range(len(base_graph.components)) if j != index]
            reduced_design = np.column_stack([design[:, keep], design[:, -1]])
            _, _, reduced_score = _fit_linear(
                reduced_design, data.processed_intensity, sigma
            )
            removal[item.component_id] = reduced_score - score
        warnings = list(data.warnings) + list(details["warnings"])
        weak = [key for key, value in removal.items() if value < 2.0]
        if weak:
            warnings.append(
                "One or more components are weakly supported by component-removal diagnostics: "
                + ", ".join(weak)
            )
        condition = float(np.linalg.cond(normal))
        if condition > 1e10:
            warnings.append(
                "Composite covariance is ill-conditioned; component amplitudes are not uniquely separated."
            )
        scales = np.asarray(vector[:-1], dtype=float)
        weights = scales / max(scales.sum(), 1e-30)
        characteristic = np.array([float(index + 1) for index in range(len(scales))])
        edges = np.arange(0.5, len(scales) + 1.5, 1.0)
        zeros = np.zeros_like(scales)
        statistics = {
            "reduced_chi_square": reduced,
            "aicc": float(aicc),
            "bic": float(bic),
            "covariance_condition": condition,
            "parameter_names": [
                *[f"{item.component_id}_scale" for item in base_graph.components],
                "background_cm1",
            ],
            "covariance": covariance.tolist(),
            "component_removal_delta_chi_square": removal,
            "simple_to_complex_progression": progression,
            "profile_scale_scores": _profile_scores(
                design, data.processed_intensity, sigma, vector
            ),
            "d_q_used": bool(fit_settings.use_d_q),
        }
        results = {
            **details,
            "fitted_component_scales": {
                item.component_id: float(scales[i])
                for i, item in enumerate(base_graph.components)
            },
            "graph_topology": {
                "template_name": fitted_graph.template_name,
                "components": [asdict(item) for item in fitted_graph.components],
                "links": [asdict(link) for link in fitted_graph.links],
                "background_cm1": fitted_graph.background_cm1,
            },
        }
        analysis = PDSPAnalysis(
            model_name=model_name,
            algorithm="Bounded component scales",
            q=data.q,
            measured_intensity=data.measured_intensity,
            processed_intensity=data.processed_intensity,
            processed_uncertainty=data.processed_uncertainty,
            effective_uncertainty=sigma,
            fitted_intensity=fitted,
            fitted_intensity_lower=fitted - 1.96 * band,
            fitted_intensity_upper=fitted + 1.96 * band,
            weighted_residuals=(data.processed_intensity - fitted) / sigma,
            radius_nm=characteristic,
            radius_edges_nm=edges,
            number_probability=weights,
            number_density_cm3=zeros,
            volume_fraction_bin=weights,
            volume_fraction_lower=zeros,
            volume_fraction_upper=zeros,
            differential_volume_fraction_per_nm=zeros,
            logarithmic_volume_distribution=zeros,
            cumulative_volume_fraction=np.cumsum(weights),
            area_density_per_nm=zeros,
            logarithmic_area_distribution=zeros,
            cumulative_area_fraction=np.cumsum(weights),
            iq0_bin_cm1=zeros,
            background_cm1=float(vector[-1]),
            results=results,
            statistics=statistics,
            settings={
                "family": "Composite and Multicontinuum Media",
                "model_id": "bounded_composition",
                "template_name": template_name,
                "component_kinds": list(kinds),
                "preprocessing": asdict(preprocessing),
            },
            warnings=warnings,
        )
        profile.model_analysis = analysis
        analyses.append(analysis)
    return analyses


def write_composite_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    analysis = profile.model_analysis
    if analysis is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_composite_report.txt"
    curve = out / f"{stem}_composite_curve.csv"
    meta = out / f"{stem}_composite_metadata.json"
    report.write_text(
        "\n".join(
            [
                *report_header_lines(profile, f"scattering model: {analysis.model_name}"),
                f"Sample: {profile.name}",
                f"Model: {analysis.model_name}",
                f"Template: {analysis.results.get('template_name')}",
                f"Components: {analysis.results.get('component_kinds')}",
                f"Component scales: {analysis.results.get('fitted_component_scales')}",
                f"AICc: {analysis.statistics.get('aicc')}",
                f"BIC: {analysis.statistics.get('bic')}",
                f"Component-removal Δχ²: {analysis.statistics.get('component_removal_delta_chi_square')}",
                "Component scales are additive contributions; complexity is interpreted only with removal/profile/identifiability evidence.",
                "Warnings:",
                *([f"- {item}" for item in analysis.warnings] or ["- none"]),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    component = analysis.results["component_intensity"]
    component_ids = list(analysis.results["component_order"])
    with curve.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "q_A_inv",
                "measured_cm1",
                "total_cm1",
                *[f"{key}_cm1" for key in component_ids],
            ]
        )
        for i in range(len(analysis.q)):
            writer.writerow(
                [
                    analysis.q[i],
                    analysis.measured_intensity[i],
                    analysis.fitted_intensity[i],
                    *[component[key][i] for key in component_ids],
                ]
            )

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
    return [report, curve, meta]

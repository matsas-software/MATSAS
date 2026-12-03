from __future__ import annotations

# ruff: noqa: B023  # Loop-local closures are consumed synchronously before loop variables advance.
import csv
import itertools
import json
from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path

import numpy as np
from ._lazy import lazy_callable

from .core_shell_media import (
    CoreShellParameters,
    core_shell_intensity,
    core_shell_warnings,
)
from .contrast import apply_properties_slds
from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .pdsp import PDSPFitSettings, PDSPPreprocessingSettings, prepare_pdsp_data

# SciPy/pandas load on first use to keep application start-up fast.
least_squares = lazy_callable("scipy.optimize", "least_squares")


def _covariance(
    result, residual: np.ndarray, count: int
) -> tuple[np.ndarray, float, float]:
    jac = np.asarray(result.jac, dtype=float)
    reduced = float(residual @ residual) / max(len(residual) - count, 1)
    hessian = jac.T @ jac
    return (
        np.linalg.pinv(hessian, rcond=1e-12) * reduced,
        float(np.linalg.cond(hessian)),
        reduced,
    )


def _band(
    model,
    values: np.ndarray,
    covariance: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
) -> np.ndarray:
    base = model(values)
    gradient = np.zeros((len(base), len(values)))
    for index in range(len(values)):
        step = max(abs(float(values[index])) * 1e-5, 1e-7)
        high = values.copy()
        low = values.copy()
        high[index] = min(high[index] + step, upper[index])
        low[index] = max(low[index] - step, lower[index])
        denom = max(high[index] - low[index], 1e-12)
        try:
            gradient[:, index] = (model(high) - model(low)) / denom
        except Exception:  # noqa: BLE001
            gradient[:, index] = 0.0
    return np.sqrt(
        np.maximum(np.einsum("ij,jk,ik->i", gradient, covariance, gradient), 0.0)
    )


def _screen_start(
    x_panel, names, lower, upper, unpack, forward, prepared, sigma, model_id
):
    """Pick a data-informed starting point by scanning outer size, shell share and shell
    SLD on a coarse grid. Scale and background are solved linearly for each grid point,
    so the scan costs one forward evaluation per point."""

    q = np.asarray(prepared.q, dtype=float)
    y = np.asarray(prepared.processed_intensity, dtype=float)
    w = 1.0 / np.maximum(np.asarray(sigma, dtype=float), 1e-12)
    if q.size < 8 or not np.all(np.isfinite(y)):
        return None
    index = {name: i for i, name in enumerate(names)}
    base = unpack(x_panel)
    r_lo = max(0.5, 1.0 / (10.0 * float(q.max())))
    r_hi = min(2000.0, 4.0 / (10.0 * float(q.min())))
    if r_hi <= r_lo * 1.2:
        return None
    sphere = model_id.endswith("sphere")
    radii = np.geomspace(r_lo, r_hi, 14 if sphere else 7)
    shares = (0.1, 0.25, 0.5)
    widths = sorted({float(base["distribution_width"]), 0.25})
    core = float(base["core_sld_1e6_a2"])
    matrix = float(base["matrix_sld_1e6_a2"])
    span = matrix - core if abs(matrix - core) > 1e-6 else 1.0
    shell_slds = (core + 0.5 * span, core + 1.5 * span, core - 0.5 * span)
    if not sphere:
        shell_slds = shell_slds[:2]
    best = None
    for outer in radii:
        for share in shares:
            for shell_sld, width in itertools.product(shell_slds, widths):
                trial = dict(base)
                trial["distribution_width"] = width
                trial["shell_thickness_nm"] = float(outer * share)
                trial["core_radius_nm"] = float(outer * (1.0 - share))
                trial["shell_sld_1e6_a2"] = float(np.clip(shell_sld, lower[index["shell_sld_1e6_a2"]], upper[index["shell_sld_1e6_a2"]]))
                trial["scale"] = 1.0
                trial["background_cm1"] = 0.0
                try:
                    shape = forward(trial)
                except Exception:  # noqa: BLE001, S112 - invalid grid points are skipped
                    continue
                design = np.column_stack((shape * w, w))
                coef, *_ = np.linalg.lstsq(design, y * w, rcond=None)
                scale = float(np.clip(coef[0], 1e-9, upper[index["scale"]]))
                background = float(coef[1])
                cost = float(np.sum(((scale * shape + background - y) * w) ** 2))
                if np.isfinite(cost) and (best is None or cost < best[0]):
                    trial["scale"] = scale
                    trial["background_cm1"] = background
                    best = (cost, trial)
    if best is None:
        return None
    x = np.array([best[1][name] for name in names], dtype=float)
    return np.minimum(
        np.maximum(x, lower + np.where(np.isfinite(lower), 1e-9, 0.0)),
        upper - np.where(np.isfinite(upper), 1e-9, 0.0),
    )


def fit_core_shell_profiles(
    profiles: Iterable[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    distribution_mode: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    names = [
        "core_radius_nm",
        "shell_thickness_nm",
        "shell_sld_1e6_a2",
        "distribution_width",
        "scale",
        "background_cm1",
    ]
    defaults = {
        "core_radius_nm": 12.0,
        "shell_thickness_nm": 2.0,
        "core_sld_1e6_a2": 4.0,
        "shell_sld_1e6_a2": 2.0,
        "matrix_sld_1e6_a2": 6.0,
        "distribution_width": 0.08,
        "scale": 0.1,
        "background_cm1": 0.0,
        "aspect_ratio": 2.0,
        "shell_polar_ratio": 1.0,
        "cylinder_length_ratio": 5.0,
        "orientation_order": 48,
    }
    defaults.update(initial)
    lower = np.array([1e-4, 0.0, -20.0, 0.0, 0.0, -np.inf])
    upper = np.array([1e5, 1e5, 30.0, 0.50, 1.0, np.inf])
    completed: list[PDSPAnalysis] = []
    panel_defaults = dict(defaults)
    for profile in profiles:
        defaults = dict(panel_defaults)
        sld_source = apply_properties_slds(
            defaults, profile, "matrix_sld_1e6_a2", "core_sld_1e6_a2"
        )
        prepared = prepare_pdsp_data(profile, preprocessing)
        sigma0 = np.maximum(
            np.asarray(prepared.processed_uncertainty, dtype=float), 1e-12
        )
        sigma = sigma0.copy()

        def unpack(vector: np.ndarray) -> dict[str, float]:
            values = dict(defaults)
            values.update(
                {key: float(value) for key, value in zip(names, vector, strict=True)}
            )
            values["orientation_order"] = round(float(values["orientation_order"]))
            return values

        def parameters(values: dict[str, float]) -> CoreShellParameters:
            return CoreShellParameters(
                **{key: values[key] for key in CoreShellParameters.__dataclass_fields__}
            )

        def forward(
            values: dict[str, float], q: np.ndarray | None = None
        ) -> np.ndarray:
            return core_shell_intensity(
                prepared.q if q is None else q,
                model_id,
                parameters(values),
                distribution_mode,
            )[0]

        x = np.array([defaults[name] for name in names], dtype=float)
        x = np.minimum(
            np.maximum(x, lower + np.where(np.isfinite(lower), 1e-9, 0.0)),
            upper - np.where(np.isfinite(upper), 1e-9, 0.0),
        )
        def run_fit(x_start: np.ndarray):
            sigma = sigma0.copy()
            x = x_start.copy()
            result = None
            fitted = None
            for _ in range(3 if fit_settings.use_d_q else 1):

                def residual(vector: np.ndarray) -> np.ndarray:
                    values = unpack(vector)
                    try:
                        prediction = forward(values)
                    except Exception:  # noqa: BLE001
                        return np.full(prepared.q.shape, 1e9)
                    return (prediction - prepared.processed_intensity) / sigma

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
                values = unpack(x)
                fitted = forward(values)
                if fit_settings.use_d_q:
                    dq = np.where(
                        np.isfinite(prepared.d_q) & (prepared.d_q >= 0), prepared.d_q, 0.0
                    )
                    h = np.maximum(prepared.q * 1e-5, 1e-8)
                    slope = (
                        forward(values, prepared.q + h)
                        - forward(values, np.maximum(prepared.q - h, 0.0))
                    ) / np.maximum(2.0 * h, 1e-12)
                    sigma = np.sqrt(sigma0**2 + (slope * dq) ** 2)
            return result, fitted, sigma

        def start_cost(x_start: np.ndarray) -> float:
            try:
                prediction = forward(unpack(x_start))
            except Exception:  # noqa: BLE001
                return float("inf")
            value = float(
                np.sum(((prediction - prepared.processed_intensity) / sigma0) ** 2)
            )
            return value if np.isfinite(value) else float("inf")

        candidates = [("panel", x)]
        screened = _screen_start(
            x, names, lower, upper, unpack, forward, prepared, sigma0, model_id
        )
        if screened is not None and not np.allclose(screened, x):
            candidates.append(("screened", screened))
        # Fit from the better starting point first; try the other one only when the
        # first fit is still clearly inadequate (a likely local minimum).
        candidates.sort(key=lambda item: start_cost(item[1]))
        dof = max(prepared.q.size - len(names), 1)
        best = None
        for label, x_start in candidates:
            attempt = run_fit(x_start)
            cost = float(
                np.sum(((attempt[1] - prepared.processed_intensity) / sigma0) ** 2)
            )
            if best is None or cost < best[0]:
                best = (cost, label, attempt)
            if best[0] / dof < 2.0:
                break
        assert best is not None
        start_used = best[1]
        result, fitted, sigma = best[2]
        assert result is not None and fitted is not None
        values = unpack(result.x)
        params = parameters(values)
        details = core_shell_intensity(prepared.q, model_id, params, distribution_mode)[
            1
        ]
        residuals = (prepared.processed_intensity - fitted) / np.maximum(sigma, 1e-12)
        covariance, condition, reduced = _covariance(result, residuals, len(names))
        band = _band(
            lambda vector: forward(unpack(vector)), result.x, covariance, lower, upper
        )
        warnings = [
            *prepared.warnings,
            *core_shell_warnings(prepared.q, model_id, params, distribution_mode),
        ]
        if condition > 1e10:
            warnings.append(
                "The fitted size-thickness-SLD parameter set is poorly identifiable; covariance is ill-conditioned."
            )
        if (
            abs(values["shell_sld_1e6_a2"] - values["core_sld_1e6_a2"]) < 0.05
            or abs(values["shell_sld_1e6_a2"] - values["matrix_sld_1e6_a2"]) < 0.05
        ):
            warnings.append(
                "The fitted shell SLD is close to an adjacent domain; shell thickness may have weak contrast support."
            )
        count = len(names)
        chi = float(residuals @ residuals)
        results = {
            **values,
            **details,
            "sld_source": sld_source,
            "fit_start": start_used,
            "q_min_a_inv": float(prepared.q.min()),
            "q_max_a_inv": float(prepared.q.max()),
        }
        stats = {
            "chi_square": chi,
            "reduced_chi_square": reduced,
            "aicc": float(
                chi
                + 2 * count
                + 2 * count * (count + 1) / max(len(residuals) - count - 1, 1)
            ),
            "bic": float(chi + count * np.log(max(len(residuals), 1))),
            "covariance_condition": condition,
            "parameter_names": names,
            "covariance": covariance.tolist(),
            "d_q_used": bool(fit_settings.use_d_q),
        }
        coordinates = np.asarray(details["distribution_values_nm"], dtype=float)
        weights = np.asarray(details["distribution_weights"], dtype=float)
        edges = np.empty(len(coordinates) + 1)
        if len(coordinates) == 1:
            edges[:] = [max(0.0, coordinates[0] * 0.5), coordinates[0] * 1.5 + 1e-12]
        else:
            edges[1:-1] = 0.5 * (coordinates[:-1] + coordinates[1:])
            edges[0] = max(0.0, coordinates[0] - (edges[1] - coordinates[0]))
            edges[-1] = coordinates[-1] + (coordinates[-1] - edges[-2])
        zeros = np.zeros_like(coordinates)
        node_volume = weights * np.asarray(
            details["distribution_particle_volumes_a3"], dtype=float
        )
        node_area = weights * np.asarray(
            details["distribution_particle_areas_a2"], dtype=float
        )
        # Particle volume fraction per size node (scale is the total volume fraction) and
        # the normalized cumulative interfacial-area share, matching the PDSP conventions.
        volume_bin = float(values["scale"]) * node_volume / max(node_volume.sum(), 1e-300)
        cumulative_volume = np.cumsum(volume_bin)
        cumulative_area = np.cumsum(node_area) / max(node_area.sum(), 1e-300)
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
            weighted_residuals=residuals,
            radius_nm=coordinates,
            radius_edges_nm=edges,
            number_probability=weights,
            number_density_cm3=zeros,
            volume_fraction_bin=volume_bin,
            volume_fraction_lower=zeros,
            volume_fraction_upper=zeros,
            differential_volume_fraction_per_nm=zeros,
            logarithmic_volume_distribution=zeros,
            cumulative_volume_fraction=cumulative_volume,
            area_density_per_nm=zeros,
            logarithmic_area_distribution=zeros,
            cumulative_area_fraction=cumulative_area,
            iq0_bin_cm1=zeros,
            background_cm1=float(values["background_cm1"]),
            results=results,
            statistics=stats,
            settings={
                "family": "Core-Shell, Coatings, and Adsorbed Layers",
                "model_id": model_id,
                "distribution_mode": distribution_mode,
                "parameters": values,
                "preprocessing": asdict(preprocessing),
            },
            warnings=warnings,
        )
        profile.model_analysis = analysis
        completed.append(analysis)
    return completed


def write_core_shell_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    analysis = profile.model_analysis
    if analysis is None:
        raise ValueError("Profile has no completed model analysis.")
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    stem = "".join(
        char if char.isalnum() or char in "-_" else "_" for char in profile.name
    )
    report = output / f"{stem}_core_shell_report.txt"
    curve = output / f"{stem}_core_shell_curve.csv"
    distribution = output / f"{stem}_core_shell_distribution.csv"
    metadata = output / f"{stem}_core_shell_metadata.json"
    lines = [
        *report_header_lines(profile, f"scattering model: {analysis.model_name}"),
        f"Sample: {profile.name}",
        f"Model: {analysis.model_name}",
        f"Distribution mode: {analysis.settings.get('distribution_mode', '')}",
        "Equation: published core-shell excess-amplitude form with particle-volume normalization and deterministic orientation/distribution quadrature.",
        "Porous-media interpretation: core/shell may represent a pore or inclusion plus coating, alteration rim, or adsorbed layer; the scattering kernel itself is unchanged.",
        f"Core radius (nm): {analysis.results.get('core_radius_nm', float('nan')):.8g}",
        f"Shell thickness (nm): {analysis.results.get('shell_thickness_nm', float('nan')):.8g}",
        f"Shell SLD (10^-6 A^-2): {analysis.results.get('shell_sld_1e6_a2', float('nan')):.8g}",
        f"AICc: {analysis.statistics.get('aicc', float('nan')):.8g}; BIC: {analysis.statistics.get('bic', float('nan')):.8g}",
        "Uncertainty: size-thickness-SLD covariance plus effective-variance dQ treatment.",
        "Warnings:",
        *([f"- {item}" for item in analysis.warnings] or ["- none"]),
    ]
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with curve.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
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
        writer.writerows(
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
    with distribution.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                str(analysis.results.get("distribution_coordinate", "size_nm")),
                "probability",
            ]
        )
        writer.writerows(
            zip(analysis.radius_nm, analysis.number_probability, strict=True)
        )
    metadata.write_text(
        json.dumps(
            {
                "sas_provenance": sas_report_metadata(profile, f"scattering model: {analysis.model_name}"),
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
    return [report, curve, distribution, metadata]

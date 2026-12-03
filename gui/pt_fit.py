from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
from ._lazy import lazy_callable

from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .pdsp import PDSPFitSettings, PDSPPreprocessingSettings, prepare_pdsp_data
from .pt_media import (
    GAS_LAYER_ID,
    PTParameters,
    co2_density_for_state,
    pt_intensity,
    series_diagnostics,
)

# SciPy/pandas load on first use to keep application start-up fast.
least_squares = lazy_callable("scipy.optimize", "least_squares")

PROPERTIES_SOURCE = "Properties table"
PANEL_SOURCE = "Analysis panel"


def _finite(value) -> float | None:
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if np.isfinite(number) else None


def _state_inputs(profile, model_id: str, defaults: dict, legacy_density) -> tuple[dict, dict, dict]:
    """Per-state contrast inputs taken from the sample's Properties table.

    Phase 1 is always the solid matrix.  For P-T sorption, phase 2 is the free gas in
    the pore core and phase 3 the adsorbed (sorbed) gas at the pore wall.  For P-T
    exsolution/dissolution, phase 2 is the pore liquid and phase 3 the free gas.
    Blank Properties cells fall back to the Analysis-panel values or, for the gas, to
    the equation of state of the selected gas.
    """

    matrix = _finite(getattr(profile, "sld1_1e6_a2", None))
    overrides = {
        "matrix_sld_1e6_a2": matrix if matrix is not None else float(defaults["matrix_sld_1e6_a2"]),
    }
    sources = {"matrix_sld": PROPERTIES_SOURCE if matrix is not None else PANEL_SOURCE}
    if model_id == GAS_LAYER_ID:
        gas_sld = _finite(getattr(profile, "sld2_1e6_a2", None))
        gas_rho = _finite(getattr(profile, "density2_g_cm3", None))
        gas = {
            "gas_sld_override_1e6_a2": gas_sld,
            "gas_density_g_cm3": gas_rho,
            "sorbed_sld_override_1e6_a2": _finite(getattr(profile, "sld3_1e6_a2", None)),
            "sorbed_density_override_g_cm3": _finite(getattr(profile, "density3_g_cm3", None)),
        }
        sources["sorbed_phase"] = (
            PROPERTIES_SOURCE
            if gas["sorbed_sld_override_1e6_a2"] is not None
            or gas["sorbed_density_override_g_cm3"] is not None
            else PANEL_SOURCE
        )
    else:
        liquid = _finite(getattr(profile, "sld2_1e6_a2", None))
        overrides["liquid_sld_1e6_a2"] = (
            liquid if liquid is not None else float(defaults["liquid_sld_1e6_a2"])
        )
        sources["liquid_sld"] = PROPERTIES_SOURCE if liquid is not None else PANEL_SOURCE
        gas_sld = _finite(getattr(profile, "sld3_1e6_a2", None))
        gas_rho = _finite(getattr(profile, "density3_g_cm3", None))
        gas = {"gas_sld_override_1e6_a2": gas_sld, "gas_density_g_cm3": gas_rho}
    if gas["gas_sld_override_1e6_a2"] is None and gas["gas_density_g_cm3"] is None:
        # Projects saved before per-state Properties densities stored one entry for the series.
        gas["gas_density_g_cm3"] = co2_density_for_state(
            legacy_density, float(profile.pressure_mpa)
        )
    return overrides, gas, sources
from .sas import ScatteringTechnique


def fit_pt_profiles(
    profiles: list[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
    co2_density_g_cm3: dict[float, float] | float | None = None,
) -> list[PDSPAnalysis]:
    """Fit a pressure series.  ``co2_density_g_cm3`` is the legacy series-wide gas
    density entry; per-state Properties values take precedence over it."""
    if not profiles:
        return []
    prepared = [prepare_pdsp_data(p, preprocessing) for p in profiles]
    pressure = []
    temp = []
    for p in profiles:
        if p.pressure_mpa is None or p.temperature_c is None:
            raise ValueError(
                "Every pressure-temperature dataset requires pressure and temperature metadata."
            )
        pressure.append(float(p.pressure_mpa))
        temp.append(float(p.temperature_c) + 273.15)
    defaults = asdict(PTParameters())
    defaults.update(initial)
    state_overrides = []
    state_gas_inputs = []
    state_sld_sources = []
    state_techniques = []
    for p in profiles:
        override, gas_inputs, sources = _state_inputs(p, model_id, defaults, co2_density_g_cm3)
        state_overrides.append(override)
        state_gas_inputs.append(gas_inputs)
        state_sld_sources.append(sources)
        state_techniques.append(getattr(p, "technique", ScatteringTechnique.SANS))
    if model_id == GAS_LAYER_ID:
        names = ["layer_capacity_nm", "langmuir_pressure_mpa", "pore_radius_nm", "pore_fraction"]
        lo = [0.0, 0.01, 0.3, 0.0]
        hi = [20.0, 100.0, 1e3, 0.6]
    else:
        names = [
            "onset_mpa",
            "gas_fraction_slope",
            "radius_onset_nm",
            "radius_slope_nm_mpa",
        ]
        lo = [max(1e-3, min(pressure) - 1), 0, 0.05, 0]
        hi = [max(pressure) + 5, 0.5, 1e3, 1e3]
    names += ["matrix_scale_cm1", "background_cm1"]
    lo += [0, -np.inf]
    hi += [np.inf, np.inf]
    lo = np.asarray(lo, float)
    hi = np.asarray(hi, float)
    x = np.asarray([defaults[n] for n in names], float)
    x = np.minimum(
        np.maximum(x, lo + np.where(np.isfinite(lo), 1e-9, 0)),
        hi - np.where(np.isfinite(hi), 1e-9, 0),
    )
    sig = [np.maximum(d.processed_uncertainty, 1e-12) for d in prepared]

    def pars(v, i=None):
        z = {**defaults, **{k: float(a) for k, a in zip(names, v, strict=True)}}
        z["gas"] = str(defaults.get("gas", "CO2"))
        if i is not None:
            z.update(state_overrides[i])
        return PTParameters(**{k: z[k] for k in PTParameters.__dataclass_fields__})

    def state_intensity(q, i, parameters):
        return pt_intensity(
            q,
            pressure[i],
            temp[i],
            model_id,
            parameters,
            state_techniques[i],
            **state_gas_inputs[i],
        )

    def pred(v, i, q=None):
        return state_intensity(prepared[i].q if q is None else q, i, pars(v, i))[0]

    for _ in range(3 if fit_settings.use_d_q else 1):

        def residual(v):
            try:
                return np.concatenate(
                    [
                        (pred(v, i) - d.processed_intensity) / sig[i]
                        for i, d in enumerate(prepared)
                    ]
                )
            except Exception:  # noqa: BLE001
                return np.full(sum(len(d.q) for d in prepared), 1e9)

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
        if fit_settings.use_d_q:
            for i, d in enumerate(prepared):
                dq = np.where(np.isfinite(d.d_q) & (d.d_q >= 0), d.d_q, 0)
                h = np.maximum(d.q * 1e-5, 1e-8)
                sl = (
                    pred(x, i, d.q + h) - pred(x, i, np.maximum(d.q - h, 1e-12))
                ) / np.maximum(2 * h, 1e-12)
                sig[i] = np.sqrt(
                    np.maximum(d.processed_uncertainty, 1e-12) ** 2 + (sl * dq) ** 2
                )
    allres = np.concatenate(
        [(pred(x, i) - d.processed_intensity) / sig[i] for i, d in enumerate(prepared)]
    )
    jac = np.asarray(result.jac)
    h = jac.T @ jac
    red = float(allres @ allres) / max(len(allres) - len(names), 1)
    cov = np.linalg.pinv(h, rcond=1e-12) * red
    cond = float(np.linalg.cond(h))
    pfit = pars(x)
    fractions = []
    sorbed_amounts = []
    out = []
    for i, (profile, d) in enumerate(zip(profiles, prepared, strict=True)):
        y, details = state_intensity(d.q, i, pars(x, i))
        fractions.append(float(details["free_gas_fraction"]))
        sorbed_amounts.append(float(details.get("sorbed_volume_fraction", 0.0)))
        res = (d.processed_intensity - y) / sig[i]
        grad = np.zeros((len(y), len(names)))
        for j in range(len(names)):
            step = max(abs(x[j]) * 1e-5, 1e-7)
            a = x.copy()
            b = x.copy()
            a[j] = min(a[j] + step, hi[j])
            b[j] = max(b[j] - step, lo[j])
            grad[:, j] = (pred(a, i) - pred(b, i)) / max(a[j] - b[j], 1e-12)
        band = np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", grad, cov, grad), 0))
        prop_sigma = float(details["property_state"]["sld_sigma_1e6_a2"])
        gas_sld = abs(float(details["property_state"]["gas_sld_1e6_a2"]))
        free = np.asarray(
            details.get("pore_intensity_cm1", details["free_gas_intensity_cm1"])
        )
        band = np.sqrt(
            band**2 + (np.abs(free) * 2 * prop_sigma / max(gas_sld, 1e-12)) ** 2
        )
        warnings = list(d.warnings)
        if cond > 1e10:
            warnings.append(
                "Pressure-series covariance is ill-conditioned; layer capacity, Langmuir pressure and pore size are not uniquely separated."
                if model_id == GAS_LAYER_ID
                else "Pressure-series covariance is ill-conditioned; onset, population growth, and size evolution are not uniquely separated."
            )
        if model_id != GAS_LAYER_ID and details["free_gas_fraction"] == 0:
            warnings.append(
                "Free gas is absent under the fitted onset constraint at this state."
            )
        stats = {
            "reduced_chi_square": red,
            "covariance_condition": cond,
            "parameter_names": names,
            "covariance": cov.tolist(),
            "d_q_used": bool(fit_settings.use_d_q),
            "series_dataset_count": len(profiles),
        }
        results = {
            **details,
            "fitted_series_parameters": asdict(pfit),
            "pressure_mpa": pressure[i],
            "temperature_k": temp[i],
            "sld_source": state_sld_sources[i],
            "matrix_sld_1e6_a2": state_overrides[i]["matrix_sld_1e6_a2"],
            "gas": details["property_state"]["gas"],
            "gas_property_source": details["property_state"]["source"],
            "gas_density_g_cm3": details["property_state"]["gas_density_g_cm3"],
            "gas_sld_1e6_a2": details["property_state"]["gas_sld_1e6_a2"],
        }
        if model_id != GAS_LAYER_ID:
            results["liquid_sld_1e6_a2"] = state_overrides[i]["liquid_sld_1e6_a2"]
        rn = np.asarray(details["bubble_radius_nodes_nm"], float)
        rw = np.asarray(details["bubble_radius_weights"], float)
        edges = (
            np.r_[max(0.001, rn[0] * 0.8), (rn[:-1] + rn[1:]) / 2, rn[-1] * 1.2]
            if len(rn) > 1
            else np.array([rn[0] * 0.8, rn[0] * 1.2])
        )
        z = np.zeros_like(rn)
        aout = PDSPAnalysis(
            model_name=model_name,
            algorithm=fit_settings.algorithm,
            q=d.q,
            measured_intensity=d.measured_intensity,
            processed_intensity=d.processed_intensity,
            processed_uncertainty=d.processed_uncertainty,
            effective_uncertainty=sig[i],
            fitted_intensity=y,
            fitted_intensity_lower=y - 1.96 * band,
            fitted_intensity_upper=y + 1.96 * band,
            weighted_residuals=res,
            radius_nm=rn,
            radius_edges_nm=edges,
            number_probability=rw,
            number_density_cm3=z,
            volume_fraction_bin=rw * float(details["free_gas_fraction"]),
            volume_fraction_lower=z,
            volume_fraction_upper=z,
            differential_volume_fraction_per_nm=z,
            logarithmic_volume_distribution=z,
            cumulative_volume_fraction=np.cumsum(rw)
            * float(details["free_gas_fraction"]),
            area_density_per_nm=z,
            logarithmic_area_distribution=z,
            cumulative_area_fraction=np.cumsum(rw),
            iq0_bin_cm1=z,
            background_cm1=pfit.background_cm1,
            results=results,
            statistics=stats,
            settings={
                "family": "P-T Sorption Systems" if model_id == GAS_LAYER_ID else "P-T Exsolution/Dissolution Systems",
                "gas": details["property_state"]["gas"],
                "model_id": model_id,
                "property_source": details["property_state"]["source"],
                "evaluated_property_state": details["property_state"],
                "preprocessing": asdict(preprocessing),
            },
            warnings=warnings,
        )
        profile.model_analysis = aout
        out.append(aout)
    diag = (
        series_diagnostics(pressure, sorbed_amounts, increasing=True)
        if model_id == GAS_LAYER_ID
        else series_diagnostics(pressure, fractions)
    )
    for a in out:
        a.results["series_diagnostics"] = diag
    return out


def write_pt_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    a = profile.model_analysis
    if a is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_pt_report.txt"
    curve = out / f"{stem}_pt_curve.csv"
    dist = out / f"{stem}_pt_distributions.csv"
    meta = out / f"{stem}_pt_metadata.json"
    ps = a.results["property_state"]
    report.write_text(
        "\n".join(
            [
                *report_header_lines(profile, f"scattering model: {a.model_name}"),
                f"Sample: {profile.name}",
                f"Model: {a.model_name}",
                f'Pressure (MPa): {a.results.get("pressure_mpa")}',
                f'Temperature (K): {a.results.get("temperature_k")}',
                f'Gas: {ps.get("gas", "CO2")}',
                f'Free-gas density (g cm^-3): {ps.get("gas_density_g_cm3", ps.get("co2_density_g_cm3"))}',
                f'Free-gas SLD (10^-6 A^-2): {ps.get("gas_sld_1e6_a2", ps.get("co2_sld_1e6_a2"))}',
                f'Property source: {ps.get("source")}',
                *(
                    [
                        f'Sorbed-layer thickness (nm): {a.results.get("sorbed_layer_thickness_nm")}',
                        f'Sorbed-phase density (g cm^-3): {a.results.get("sorbed_density_g_cm3")}',
                        f'Sorbed-phase SLD (10^-6 A^-2): {a.results.get("sorbed_sld_1e6_a2")}',
                        f'Sorbed volume fraction: {a.results.get("sorbed_volume_fraction")}',
                        f'Free-gas (pore-core) volume fraction: {a.results.get("free_gas_fraction")}',
                        f'Excess sorbed mass (g per cm^3 sample): {a.results.get("excess_sorbed_mass_g_cm3")}',
                    ]
                    if "sorbed_layer_thickness_nm" in a.results
                    else [
                        f'Free-gas fraction: {a.results.get("free_gas_fraction")}',
                        f'Bubble median (nm): {a.results.get("bubble_median_nm")}',
                    ]
                ),
                f'Series diagnostics: {a.results.get("series_diagnostics")}',
                "Thermodynamic property evidence and scattering-inferred population evidence are reported separately.",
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
                "free_gas_cm1",
                "sorbed_layer_cm1",
                "matrix_cm1",
            ]
        )
        w.writerows(
            zip(
                a.q,
                a.measured_intensity,
                a.fitted_intensity,
                a.results["free_gas_intensity_cm1"],
                a.results["sorbed_layer_intensity_cm1"],
                a.results["matrix_intensity_cm1"],
                strict=True,
            )
        )
    with dist.open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(["distribution", "size_nm", "weight"])
        radius_label = "pore_radius" if "sorbed_layer_thickness_nm" in a.results else "bubble_radius"
        w.writerows(
            (radius_label, x, y)
            for x, y in zip(
                a.results["bubble_radius_nodes_nm"],
                a.results["bubble_radius_weights"],
                strict=True,
            )
        )
        w.writerows(
            ("layer_thickness", x, y)
            for x, y in zip(
                a.results["layer_thickness_nodes_nm"],
                a.results["layer_thickness_weights"],
                strict=True,
            )
        )

    def conv(v):
        return v.tolist() if isinstance(v, np.ndarray) else v

    meta.write_text(
        json.dumps(
            {
                "sas_provenance": sas_report_metadata(profile, f"scattering model: {a.model_name}"),
                "model": a.model_name,
                "settings": a.settings,
                "results": {k: conv(v) for k, v in a.results.items()},
                "statistics": a.statistics,
                "warnings": a.warnings,
            },
            indent=2,
            allow_nan=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return [report, curve, dist, meta]

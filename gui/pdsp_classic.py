"""Classic MATSAS (R2025 / Rezaeyan et al. 2021) output set for PDSP-family fits.

Derives, from a fitted :class:`PDSPAnalysis`, the quantities reported by the original MATSAS
paper (Rezaeyan, Pipich & Busch, 2021, J. Appl. Cryst. 54, 697-706):

* mass-normalised pore volume and pore area distributions (incremental, cumulative,
  differential dV/dD, dA/dD and logarithmic-differential dV/dlog D, dA/dlog D) using the grain
  (phase-1) density, Eqs. (16)-(18); f(r) is a number probability density (nm^-1) and the error
  sensitivity is dimensionless, so neither is normalised to mass;
* porosity, pore volume and SSA in total and split into micro-, meso- and macropores;
* the fractal number distribution f(r) and the slope of its power law;
* the scattering-curve slope m and the fractal dimensions Df = 6 + m (whole range),
  Ds = 6 + m_s (surface-fractal range) and Dp = -m_p (pore/mass-fractal range);
* the incoherent background, SSQ, chi-square and the error sensitivity dSSQ/dlog(IQ0).

Conventions (stated in the returned record):
  Eq. (16)  SSA      = (1/rho_g) * sum_k S_v,k             [m2 per g of grain]
  Eq. (17)  phi      = sum_k phi_k
  Eq. (18)  V_p      = (1/rho_g) * sum_k phi_k / (1 - phi_k) [cm3 per g of grain]
where phi_k is the fitted bin volume fraction and S_v,k the bin interfacial area per unit
sample volume.  SSQ is the mean squared log10 residual over the fitted points; the error
sensitivity is the derivative of SSQ with respect to log10 of each bin's IQ0 contribution.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .models import PDSPAnalysis, SANSProfile
from .shape_models import (
    analytical_sphere_bin_kernel,
    geometry_arrays,
    midpoint_kernel,
    normalize_model_name,
    pore_width_nm,
)

ANGSTROM_INV_TO_M2_CM3 = 1.0e4
DEFAULT_DP_RANGE_A_INV = (0.0003, 0.003)
DEFAULT_DS_RANGE_A_INV = (0.003, 0.03)
MIN_SLOPE_POINTS = 5
CLASSIC_REFERENCE = (
    "Rezaeyan, A., Pipich, V. & Busch, A. (2021). J. Appl. Cryst. 54, 697-706, "
    "doi:10.1107/S1600576721000674, Eqs. (5)-(6) and (16)-(18), Figs. 4-5, Table 2."
)


def _power_law_slope(q: np.ndarray, y: np.ndarray, q_range: tuple[float, float] | None) -> dict[str, float]:
    m = (q > 0) & (y > 0) & np.isfinite(y)
    if q_range is not None:
        m &= (q >= q_range[0]) & (q <= q_range[1])
    n = int(np.count_nonzero(m))
    if n < MIN_SLOPE_POINTS:
        return {"slope": float("nan"), "slope_uncertainty": float("nan"), "n_points": n,
                "q_min": float("nan"), "q_max": float("nan")}
    x = np.log10(q[m])
    z = np.log10(y[m])
    coef, cov = np.polyfit(x, z, 1, cov=True)
    return {"slope": float(coef[0]), "slope_uncertainty": float(np.sqrt(max(cov[0, 0], 0.0))),
            "n_points": n, "q_min": float(q[m].min()), "q_max": float(q[m].max())}


def _bin_kernel(profile: SANSProfile, analysis: PDSPAnalysis) -> np.ndarray | None:
    """Rebuild the per-bin intensity kernel used by the fit (fitted = kernel @ phi_bin)."""
    try:
        model_name = normalize_model_name(analysis.settings["model"]["model_name"])
    except (KeyError, TypeError, ValueError):
        return None
    res = analysis.results
    contrast = abs(float(profile.sld1_1e6_a2) - float(profile.sld2_1e6_a2)) * 1.0e-6
    q = np.asarray(analysis.q, float)
    edges_A = np.asarray(analysis.radius_edges_nm, float) * 10.0
    radius_A = np.asarray(analysis.radius_nm, float) * 10.0
    primary = float(res.get("fitted_primary_aspect_ratio", res.get("aspect_ratio", 1.0)) or 1.0)
    secondary = float(res.get("fitted_secondary_aspect_ratio", res.get("secondary_aspect_ratio", 1.0)) or 1.0)
    if "Analytical" in model_name or "RA-PDSP" in model_name:
        return analytical_sphere_bin_kernel(q, edges_A, contrast)
    return midpoint_kernel(
        model_name, q, radius_A, contrast, primary, secondary,
        int(res.get("orientation_quadrature_order", 32)), int(res.get("azimuth_quadrature_order", 48)),
    )


def classic_matsas_outputs(
    profile: SANSProfile,
    analysis: PDSPAnalysis,
    *,
    dp_range_a_inv: tuple[float, float] | None = DEFAULT_DP_RANGE_A_INV,
    ds_range_a_inv: tuple[float, float] | None = DEFAULT_DS_RANGE_A_INV,
) -> dict[str, Any]:
    """Return the R2025-style scalar results and size-resolved arrays for a PDSP-family fit."""
    if profile.density1_g_cm3 is None or float(profile.density1_g_cm3) <= 0:
        raise ValueError("The grain (phase-1) density is required for mass-normalised results.")
    rho_g = float(profile.density1_g_cm3)
    absolute = profile.absolute_scale is True
    res = analysis.results
    model_name = normalize_model_name(analysis.settings.get("model", {}).get("model_name", res.get("model_name", "")))
    r = np.asarray(analysis.radius_nm, float)
    edges = np.asarray(analysis.radius_edges_nm, float)
    phi_k = np.asarray(analysis.volume_fraction_bin, float)
    dlog = np.diff(np.log10(edges))
    primary = float(res.get("fitted_primary_aspect_ratio", res.get("aspect_ratio", 1.0)) or 1.0)
    secondary = float(res.get("fitted_secondary_aspect_ratio", res.get("secondary_aspect_ratio", 1.0)) or 1.0)
    geom = geometry_arrays(model_name, r, primary, secondary)
    volume_A3 = np.asarray(geom.volume_A3, float)
    surface_A2 = np.asarray(geom.surface_A2, float)
    number_A3 = np.divide(phi_k, volume_A3, out=np.zeros_like(phi_k), where=volume_A3 > 0)
    sv_k = number_A3 * surface_A2 * ANGSTROM_INV_TO_M2_CM3  # m2 per cm3 of sample

    # Eqs. (16)-(18)
    ssa_k = sv_k / rho_g  # m2/g
    vp_k = phi_k / (rho_g * np.clip(1.0 - phi_k, 1e-12, None))  # cm3/g
    width = pore_width_nm(model_name, r, primary, secondary)
    classes = {"micro": width < 2.0, "meso": (width >= 2.0) & (width <= 50.0), "macro": width > 50.0}

    # fractal number distribution f(r) (probability density per nm) and its power-law slope
    n_k = number_A3
    widths = np.diff(edges)
    total_n = float(np.sum(n_k))
    f_r = np.divide(n_k, total_n * widths, out=np.zeros_like(n_k), where=(widths > 0) & (total_n > 0))
    fr_fit = _power_law_slope(r, f_r, None)

    # scattering-curve slopes and fractal dimensions (MATSAS 2021 conventions)
    q = np.asarray(analysis.q, float)
    y = np.asarray(analysis.processed_intensity, float)
    whole = _power_law_slope(q, y, None)
    s_fit = _power_law_slope(q, y, ds_range_a_inv)
    p_fit = _power_law_slope(q, y, dp_range_a_inv)

    # SSQ, chi-square and error sensitivity dSSQ/dlog10(IQ0_k)
    fit = np.asarray(analysis.fitted_intensity, float)
    good = (y > 0) & (fit > 0)
    diff = np.log10(fit[good]) - np.log10(y[good])
    ssq = float(np.mean(diff**2)) if diff.size else float("nan")
    stats = analysis.statistics or {}
    chi2 = stats.get("global_joint_reduced_chi_squared", stats.get("reduced_chi_squared", stats.get("reduced_chi_square")))
    sensitivity = np.full(phi_k.shape, np.nan)
    kernel = _bin_kernel(profile, analysis)
    if kernel is not None and kernel.shape == (q.size, phi_k.size) and diff.size:
        contrib = kernel[good, :] * phi_k[None, :]
        rel = contrib / fit[good][:, None]
        sensitivity = 2.0 * (diff[:, None] * rel).sum(axis=0) / diff.size

    scal: dict[str, Any] = {
        "classic_reference": CLASSIC_REFERENCE,
        "grain_density_g_cm3": rho_g,
        "absolute_scale": absolute,
        "slope_m": whole["slope"], "slope_m_uncertainty": whole["slope_uncertainty"],
        "Df": 6.0 + whole["slope"] if np.isfinite(whole["slope"]) else float("nan"),
        "Ds": 6.0 + s_fit["slope"] if np.isfinite(s_fit["slope"]) else float("nan"),
        "Ds_q_range_a_inv": (s_fit["q_min"], s_fit["q_max"]), "Ds_n_points": s_fit["n_points"],
        "Dp": -p_fit["slope"] if np.isfinite(p_fit["slope"]) else float("nan"),
        "Dp_q_range_a_inv": (p_fit["q_min"], p_fit["q_max"]), "Dp_n_points": p_fit["n_points"],
        "fr_power_law_slope": fr_fit["slope"],
        "fr_fractal_dimension": -fr_fit["slope"] - 1.0 if np.isfinite(fr_fit["slope"]) else float("nan"),
        "incoherent_background_cm1": float(analysis.background_cm1),
        "SSQ_log10": ssq,
        "chi2_reduced": float(chi2) if isinstance(chi2, (int, float)) else float("nan"),
        "porosity_eq17": float(np.sum(phi_k)),
        "pore_volume_eq18_cm3_g": float(np.sum(vp_k)),
        "SSA_eq16_m2_g": float(np.sum(ssa_k)),
    }
    # domain checks from MATSAS 2021: 2 <= Ds <= 3, 1 < Dp < 3, and a slope range of at least half a decade
    for key, fit_, lo, hi in (("Ds", s_fit, 2.0, 3.0), ("Dp", p_fit, 1.0, 3.0)):
        span_ok = np.isfinite(fit_["q_min"]) and np.log10(fit_["q_max"] / fit_["q_min"]) >= 0.5
        if not span_ok:
            scal[key] = float("nan")
        scal[f"{key}_within_fractal_domain"] = bool(np.isfinite(scal[key]) and lo <= scal[key] <= hi)
    scal["Df_within_fractal_domain"] = bool(np.isfinite(scal["Df"]) and 2.0 <= scal["Df"] <= 3.0)
    scal["Ds_uncertainty"] = s_fit["slope_uncertainty"] if np.isfinite(scal["Ds"]) else float("nan")
    scal["Dp_uncertainty"] = p_fit["slope_uncertainty"] if np.isfinite(scal["Dp"]) else float("nan")
    # 1-sigma errors: propagate the MATSAS posterior relative errors of porosity / SSA to Eqs. (16)-(18)
    for key, src in (("porosity_eq17", "porosity"), ("pore_volume_eq18_cm3_g", "pore_volume_cm3_g_phase1"),
                     ("SSA_eq16_m2_g", "specific_surface_area_m2_g_phase1")):
        v, u = res.get(src), res.get(f"{src}_uncertainty")
        rel = (u / v) if isinstance(v, (int, float)) and isinstance(u, (int, float)) and v else float("nan")
        scal[f"{key}_uncertainty"] = scal[key] * rel if np.isfinite(rel) else float("nan")
    for name, sel in classes.items():
        scal[f"porosity_{name}"] = float(np.sum(phi_k[sel]))
        scal[f"pore_volume_{name}_cm3_g"] = float(np.sum(vp_k[sel]))
        scal[f"SSA_{name}_m2_g"] = float(np.sum(ssa_k[sel]))
    arrays = {
        "radius_nm": r, "diameter_nm": 2.0 * r, "pore_width_nm": width,
        "phi_bin": phi_k,
        "pore_volume_increment_cm3_g": vp_k,
        "pore_volume_cumulative_cm3_g": np.cumsum(vp_k),
        "dV_dlogD_cm3_g": np.divide(vp_k, dlog, out=np.zeros_like(vp_k), where=dlog > 0),
        "pore_area_increment_m2_g": ssa_k,
        "pore_area_cumulative_m2_g": np.cumsum(ssa_k),
        "dA_dlogD_m2_g": np.divide(ssa_k, dlog, out=np.zeros_like(ssa_k), where=dlog > 0),
        # differential (per nm of pore diameter D = 2r) distributions per gram of grain
        "dV_dD_cm3_g_nm": np.divide(vp_k, 2.0 * widths, out=np.zeros_like(vp_k), where=widths > 0),
        "dA_dD_m2_g_nm": np.divide(ssa_k, 2.0 * widths, out=np.zeros_like(ssa_k), where=widths > 0),
        "f_r_per_nm": f_r,
        "error_sensitivity_dSSQ_dlogIQ0": sensitivity,
    }
    if not absolute:
        scal["note"] = ("Relative or unverified intensity scale: porosity, pore volume and SSA are in arbitrary "
                        "units (MATSAS 2021, Section 5); only distribution shapes and fractal dimensions are physical.")
    return {"scalars": scal, "arrays": arrays}


# Public result names, following the naming of the other MATSAS results (internal name -> result key).
RESULT_NAMES = {
    "grain_density_g_cm3": "grain_density_g_cm3",
    "slope_m": "scattering_slope_m",
    "slope_m_uncertainty": "scattering_slope_m_uncertainty",
    "Df": "fractal_dimension_Df",
    "Df_within_fractal_domain": "fractal_dimension_Df_within_domain",
    "Ds": "surface_fractal_dimension_Ds",
    "Ds_uncertainty": "surface_fractal_dimension_Ds_uncertainty",
    "Ds_q_range_a_inv": "surface_fractal_dimension_Ds_Q_range_A-1",
    "Ds_n_points": "surface_fractal_dimension_Ds_n_points",
    "Ds_within_fractal_domain": "surface_fractal_dimension_Ds_within_domain",
    "Dp": "pore_fractal_dimension_Dp",
    "Dp_uncertainty": "pore_fractal_dimension_Dp_uncertainty",
    "Dp_q_range_a_inv": "pore_fractal_dimension_Dp_Q_range_A-1",
    "Dp_n_points": "pore_fractal_dimension_Dp_n_points",
    "Dp_within_fractal_domain": "pore_fractal_dimension_Dp_within_domain",
    "fr_power_law_slope": "fr_power_law_slope",
    "fr_fractal_dimension": "fr_fractal_dimension",
    "incoherent_background_cm1": "incoherent_background_cm-1",
    "SSQ_log10": "fit_SSQ_log10",
    "porosity_micro": "porosity_micro",
    "porosity_meso": "porosity_meso",
    "porosity_macro": "porosity_macro",
    "pore_volume_eq18_cm3_g": "pore_volume_cm3_g_grain",
    "pore_volume_eq18_cm3_g_uncertainty": "pore_volume_cm3_g_grain_uncertainty",
    "pore_volume_micro_cm3_g": "pore_volume_micro_cm3_g_grain",
    "pore_volume_meso_cm3_g": "pore_volume_meso_cm3_g_grain",
    "pore_volume_macro_cm3_g": "pore_volume_macro_cm3_g_grain",
    "SSA_eq16_m2_g": "specific_surface_area_m2_g_grain",
    "SSA_eq16_m2_g_uncertainty": "specific_surface_area_m2_g_grain_uncertainty",
    "SSA_micro_m2_g": "specific_surface_area_micro_m2_g_grain",
    "SSA_meso_m2_g": "specific_surface_area_meso_m2_g_grain",
    "SSA_macro_m2_g": "specific_surface_area_macro_m2_g_grain",
}


def public_results(scalars: dict) -> dict:
    """Scalars under their public result names; values already reported elsewhere are omitted."""
    out = {}
    for key, name in RESULT_NAMES.items():
        if key in scalars:
            value = scalars[key]
            if isinstance(value, tuple):
                value = f"{value[0]:.6g}-{value[1]:.6g}"
            out[name] = value
    return out


def write_classic_matsas_report(profile: SANSProfile, output_directory) -> list:
    """Write the classic (MATSAS 2021) Table-2 scalars and Fig.-4/5 distributions as CSV files."""
    import csv
    from pathlib import Path

    from .reports import safe_stem

    analysis = profile.model_analysis
    if analysis is None:
        raise ValueError("Profile has not been fitted with a scattering model.")
    out = classic_matsas_outputs(profile, analysis)
    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    stem = safe_stem(profile.name)
    scalar_path = output / f"{stem}_pore_metrics_summary.csv"
    dist_path = output / f"{stem}_pore_metrics_distributions.csv"
    with open(scalar_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["quantity", "value"])
        for k, v in public_results(out["scalars"]).items():
            w.writerow([k, v])
    arrays = out["arrays"]
    keys = list(arrays)
    with open(dist_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for i in range(len(arrays["radius_nm"])):
            w.writerow([float(arrays[k][i]) for k in keys])
    return [scalar_path, dist_path]

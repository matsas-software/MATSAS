from __future__ import annotations

# ruff: noqa: B023  # Loop-local closures are consumed synchronously before loop variables advance.
import csv
import json
from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path

import numpy as np
from ._lazy import lazy_callable

from .layered_media import (
    CAILLE_ID,
    FINITE_STACK_ID,
    LAMELLA_ID,
    LayeredParameters,
    layered_intensity,
    layered_warnings,
)
from .contrast import apply_properties_slds
from .models import PDSPAnalysis, SANSProfile
from .report_schema import report_header_lines, sas_report_metadata
from .pdsp import PDSPFitSettings, PDSPPreprocessingSettings, prepare_pdsp_data

# SciPy/pandas load on first use to keep application start-up fast.
least_squares = lazy_callable("scipy.optimize", "least_squares")
find_peaks = lazy_callable("scipy.signal", "find_peaks")


def _cov(result, resid, k):
    j = np.asarray(result.jac)
    red = float(resid @ resid) / max(len(resid) - k, 1)
    h = j.T @ j
    return np.linalg.pinv(h, rcond=1e-12) * red, float(np.linalg.cond(h)), red


def _band(model, x, cov, lo, hi):
    base = model(x)
    g = np.zeros((len(base), len(x)))
    for i in range(len(x)):
        h = max(abs(float(x[i])) * 1e-5, 1e-7)
        a = x.copy()
        b = x.copy()
        a[i] = min(a[i] + h, hi[i])
        b[i] = max(b[i] - h, lo[i])
        den = max(a[i] - b[i], 1e-12)
        try:
            g[:, i] = (model(a) - model(b)) / den
        except Exception:  # noqa: BLE001
            g[:, i] = 0
    return np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", g, cov, g), 0))


def _clip(x, lo, hi):
    return np.minimum(
        np.maximum(x, lo + np.where(np.isfinite(lo), 1e-9, 0)),
        hi - np.where(np.isfinite(hi), 1e-9, 0),
    )


def _screen_start(
    model_id, names, lo, hi, unpack, x_panel, d, sigma, current_n, fit_count, keep=6
):
    """Grid search for starting points. Scale and background are solved linearly at
    every grid point; disorder-type parameters keep their panel values.

    A coarse pass over repeat spacing, wall share and (when fitted) layer count finds
    candidate basins with clearly different spacings; each is then refined on a finer
    local grid that includes every plausible layer count, because stack intensities
    are sharply structured. Returns a list of (vector, n) starting points."""

    q = np.asarray(d.q, float)
    y = np.asarray(d.processed_intensity, float)
    w = 1.0 / np.maximum(np.asarray(sigma, float), 1e-12)
    if q.size < 8 or not np.all(np.isfinite(y)):
        return []
    d_lo = max(0.3, 2 * np.pi / (10 * float(q.max())))
    d_hi = min(5000.0, 2 * np.pi / (10 * float(q.min())))
    if d_hi <= d_lo * 1.2:
        return []
    index = {name: i for i, name in enumerate(names)}
    panel = unpack(x_panel)
    scale_max = hi[index["scale"]]

    def evaluate(spacing, share, n):
        trial = dict(panel)
        trial["n_layers"] = int(n)
        trial["thickness_nm"] = float(spacing * share)
        if "gap_nm" in index:
            trial["gap_nm"] = float(spacing * (1 - share))
        unit = {
            k: (1.0 if k == "scale" else 0.0 if k == "background_cm1" else trial[k])
            for k in LayeredParameters.__dataclass_fields__
        }
        try:
            shape = layered_intensity(q, model_id, LayeredParameters(**unit))[0]
        except Exception:  # noqa: BLE001
            return None
        design = np.column_stack((shape * w, w))
        coef, *_ = np.linalg.lstsq(design, y * w, rcond=None)
        scale = float(np.clip(coef[0], 1e-9, scale_max))
        cost = float(np.sum(((scale * shape + coef[1] - y) * w) ** 2))
        if not np.isfinite(cost):
            return None
        trial["scale"] = scale
        trial["background_cm1"] = float(coef[1])
        return cost, float(spacing), float(share), int(n), trial

    lamella = model_id == LAMELLA_ID
    fixed_n = current_n[0]
    spacings = np.geomspace(d_lo, d_hi, max(40, int(np.log(d_hi / d_lo) / 0.03)))
    shares = (1.0,) if lamella else (0.2, 0.35, 0.5, 0.7)
    counts = (2, 4, 8, 16, 32) if fit_count else (fixed_n,)
    all_counts = (
        sorted({*range(1, 41), *np.round(np.geomspace(45, 500, 14)).astype(int)})
        if fit_count
        else [fixed_n]
    )
    coarse = [
        point
        for spacing in spacings
        for share in shares
        for n in counts
        if (point := evaluate(spacing, share, n)) is not None
    ]
    coarse.sort(key=lambda item: item[0])
    seeds = []
    for point in coarse:
        if all(abs(point[1] / other[1] - 1) > 0.1 for other in seeds):
            seeds.append(point)
        if len(seeds) >= keep:
            break
    if not lamella:
        # Bragg peaks in I*q^2 give direct spacing candidates (first to third order).
        z = (y - float(np.min(y)) + 1e-12 * max(float(np.max(np.abs(y))), 1.0)) * q * q
        peaks, props = find_peaks(np.log(np.maximum(z, 1e-300)), prominence=0.1)
        order = np.argsort(props["prominences"])[::-1][:3]
        for peak in peaks[order]:
            for harmonic in (1, 2, 3):
                spacing = harmonic * 2 * np.pi / (10 * float(q[peak]))
                if d_lo <= spacing <= d_hi and all(
                    abs(spacing / other[1] - 1) > 0.05 for other in seeds
                ):
                    best_share = None
                    for share in shares:
                        for n in counts:
                            point = evaluate(spacing, share, n)
                            if point is not None and (
                                best_share is None or point[0] < best_share[0]
                            ):
                                best_share = point
                    if best_share is not None:
                        seeds.append(best_share)
    refined = []
    for _cost, spacing, share, _n, _trial in seeds:
        best = None
        local_shares = (
            (1.0,)
            if lamella
            else np.clip(share + np.array([-0.12, -0.06, 0.0, 0.06, 0.12]), 0.05, 0.95)
        )
        for factor in np.linspace(0.95, 1.05, 7):
            for local_share in local_shares:
                for n in all_counts:
                    point = evaluate(spacing * factor, local_share, n)
                    if point is not None and (best is None or point[0] < best[0]):
                        best = point
        if best is not None:
            refined.append(best)
    refined.sort(key=lambda item: item[0])
    return [
        (_clip(np.array([point[4][k] for k in names], float), lo, hi), point[3])
        for point in refined
    ]


def fit_layered_profiles(
    profiles: Iterable[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_id: str,
    model_name: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    defaults = {
        "thickness_nm": 3.0,
        "gap_nm": 5.0,
        "n_layers": 10.0,
        "disorder": 0.04,
        "caille_parameter": 0.05,
        "layer_sld_1e6_a2": 4.0,
        "gap_sld_1e6_a2": 6.0,
        "scale": 0.1,
        "background_cm1": 0.0,
        "thickness_width": 0.05,
    }
    defaults.update(initial)
    if model_id == LAMELLA_ID:
        names = ["thickness_nm", "thickness_width", "scale", "background_cm1"]
        lo = np.array([1e-4, 0, 0, -np.inf])
        hi = np.array([1e5, 0.5, 1, np.inf])
    elif model_id == CAILLE_ID:
        names = [
            "thickness_nm",
            "gap_nm",
            "caille_parameter",
            "scale",
            "background_cm1",
        ]
        lo = np.array([1e-4, 0, 0, 0, -np.inf])
        hi = np.array([1e5, 1e5, 0.8, 1, np.inf])
    else:
        names = ["thickness_nm", "gap_nm", "disorder", "scale", "background_cm1"]
        lo = np.array([1e-4, 0, 0, 0, -np.inf])
        hi = np.array([1e5, 1e5, 0.5, 1, np.inf])
    done = []
    panel_defaults = dict(defaults)
    hi_base = hi.copy()
    for profile in profiles:
        defaults = dict(panel_defaults)
        # The scale is a sheet volume fraction (<= 1) only for absolute intensities; on a
        # relative or unverified scale it is an arbitrary amplitude and must not be capped.
        hi = hi_base.copy()
        if getattr(profile, "absolute_scale", None) is not True:
            hi[names.index("scale")] = np.inf
        sld_source = apply_properties_slds(
            defaults, profile, "layer_sld_1e6_a2", "gap_sld_1e6_a2"
        )
        d = prepare_pdsp_data(profile, preprocessing)
        sigma0 = np.maximum(d.processed_uncertainty, 1e-12)
        sigma = sigma0.copy()

        fit_count = model_id != LAMELLA_ID and bool(defaults.get("fit_n_layers", True))
        current_n = [round(defaults["n_layers"])]

        def unpack(v):
            x = {**defaults, **{k: float(z) for k, z in zip(names, v, strict=True)}}
            x["n_layers"] = current_n[0]
            return x

        def pars(v):
            return LayeredParameters(
                **{k: v[k] for k in LayeredParameters.__dataclass_fields__}
            )

        def forward(v, q=None):
            return layered_intensity(d.q if q is None else q, model_id, pars(v))[0]

        def chi_square(prediction):
            return float(np.sum(((prediction - d.processed_intensity) / sigma0) ** 2))

        def run_fit(x_start, passes):
            sigma = sigma0.copy()
            x = x_start.copy()
            result = None
            fitted = None
            for _ in range(passes):

                def residual(v):
                    try:
                        return (forward(unpack(v)) - d.processed_intensity) / sigma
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
                vals = unpack(x)
                fitted = forward(vals)
                if fit_settings.use_d_q:
                    dq = np.where(np.isfinite(d.d_q) & (d.d_q >= 0), d.d_q, 0)
                    h = np.maximum(d.q * 1e-5, 1e-8)
                    slope = (
                        forward(vals, d.q + h)
                        - forward(vals, np.maximum(d.q - h, 1e-12))
                    ) / np.maximum(2 * h, 1e-12)
                    sigma = np.sqrt(sigma0**2 + (slope * dq) ** 2)
            return result, fitted, sigma

        def forward_relaxed(vector, n_value):
            # Linear interpolation between neighbouring integer layer counts gives a
            # continuous objective in n for the local search; n is rounded afterwards.
            low = int(np.floor(n_value))
            frac = n_value - low
            current_n[0] = low
            out = forward(unpack(vector))
            if frac > 1e-9:
                current_n[0] = low + 1
                out = (1 - frac) * out + frac * forward(unpack(vector))
            return out

        def run_relaxed(x_start, n_start):
            def residual(v):
                try:
                    prediction = forward_relaxed(v[:-1], float(v[-1]))
                except Exception:  # noqa: BLE001
                    return np.full(d.q.shape, 1e9)
                return (prediction - d.processed_intensity) / sigma0

            result = least_squares(
                residual,
                np.r_[x_start, float(n_start)],
                bounds=(np.r_[lo, 1.0], np.r_[hi, 499.0]),
                max_nfev=fit_settings.max_iterations,
                xtol=fit_settings.tolerance,
                ftol=fit_settings.tolerance,
                gtol=fit_settings.tolerance,
            )
            return result.x[:-1], float(result.x[-1]), 2.0 * float(result.cost)

        x = np.array([defaults[k] for k in names], float)
        x = _clip(x, lo, hi)
        passes = 3 if fit_settings.use_d_q else 1
        # Starting point: the panel values or a coarse data-driven scan, whichever
        # matches the data better; the other start is tried if the fit stays poor.
        candidates = [("panel", x, current_n[0])]
        candidates += [
            ("screened", vector, n)
            for vector, n in _screen_start(
                model_id, names, lo, hi, unpack, x, d, sigma0, current_n, fit_count, keep=8
            )
        ]
        best = None
        for label, x_start, n_start in candidates:
            try:
                if fit_count:
                    # Fit at the screened integer count first, then let the relaxed
                    # search move n from there; keep whichever matches better.
                    current_n[0] = n_start
                    fixed = run_fit(x_start, 1)
                    cost = chi_square(fixed[1])
                    attempt = (fixed[0].x, float(n_start))
                    x_found, n_found, relaxed_cost = run_relaxed(fixed[0].x, n_start)
                    if relaxed_cost < cost:
                        cost, attempt = relaxed_cost, (x_found, n_found)
                else:
                    current_n[0] = n_start
                    attempt = run_fit(x_start, passes)
                    cost = chi_square(attempt[1])
            except Exception:  # noqa: BLE001, S112 - a failed start is skipped
                continue
            if np.isfinite(cost) and (best is None or cost < best[0]):
                best = (cost, label, n_start, attempt)
        if best is None:
            raise ValueError(
                "The layered model could not be evaluated from any starting point."
            )
        start_used = best[1]
        count_scan: list[list[float]] = []
        if fit_count:
            # The layer count is an integer: after the relaxed search, the integers
            # around the relaxed optimum are refitted and the lowest chi-square wins.
            x_best, n_relaxed = best[3]
            scores: dict[int, tuple[float, np.ndarray]] = {}
            centre = round(n_relaxed)
            span = max(3, int(0.1 * centre))
            for n in range(max(1, centre - span), min(500, centre + span) + 1):
                current_n[0] = n
                try:
                    attempt = run_fit(x_best, 1)
                    scores[n] = (chi_square(attempt[1]), attempt[0].x)
                except Exception:  # noqa: BLE001
                    scores[n] = (float("inf"), x_best)
            n_best = min(scores, key=lambda n: scores[n][0])
            count_scan = [[float(n), float(scores[n][0])] for n in sorted(scores)]
            current_n[0] = n_best
            result, fitted, sigma = run_fit(scores[n_best][1], passes)
        else:
            current_n[0] = best[2]
            result, fitted, sigma = best[3]
        assert result is not None and fitted is not None
        vals = unpack(result.x)
        p = pars(vals)
        details = layered_intensity(d.q, model_id, p)[1]
        resid = (d.processed_intensity - fitted) / np.maximum(sigma, 1e-12)
        cov, cond, red = _cov(result, resid, len(names))
        band = _band(lambda v: forward(unpack(v)), result.x, cov, lo, hi)
        warnings = [*d.warnings, *layered_warnings(d.q, model_id, p)]
        if cond > 1e10:
            warnings.append(
                "The layered parameter covariance is ill-conditioned; report intervals as non-unique."
            )
        chi = float(resid @ resid)
        k = len(names) + int(fit_count)
        stats = {
            "chi_square": chi,
            "reduced_chi_square": red,
            "aicc": float(chi + 2 * k + 2 * k * (k + 1) / max(len(resid) - k - 1, 1)),
            "bic": float(chi + k * np.log(max(len(resid), 1))),
            "covariance_condition": cond,
            "parameter_names": names,
            "covariance": cov.tolist(),
            "d_q_used": bool(fit_settings.use_d_q),
            "n_layers_scan": count_scan,
        }
        results = {
            **vals,
            **details,
            "sld_source": sld_source,
            "n_layers_fitted": fit_count,
            "fit_start": start_used,
            "q_min_a_inv": float(d.q.min()),
            "q_max_a_inv": float(d.q.max()),
        }
        coord = np.asarray(details["thickness_distribution_nm"], float)
        weights = np.asarray(details["thickness_weights"], float)
        edges = (
            np.array([max(0, coord[0] * 0.5), coord[-1] * 1.5 + 1e-12])
            if len(coord) == 1
            else np.r_[
                max(0, coord[0] - (coord[1] - coord[0]) / 2),
                (coord[:-1] + coord[1:]) / 2,
                coord[-1] + (coord[-1] - coord[-2]) / 2,
            ]
        )
        z = np.zeros_like(coord)
        cum = np.cumsum(weights)
        a = PDSPAnalysis(
            model_name=model_name,
            algorithm=fit_settings.algorithm,
            q=d.q,
            measured_intensity=d.measured_intensity,
            processed_intensity=d.processed_intensity,
            processed_uncertainty=d.processed_uncertainty,
            effective_uncertainty=sigma,
            fitted_intensity=fitted,
            fitted_intensity_lower=fitted - 1.96 * band,
            fitted_intensity_upper=fitted + 1.96 * band,
            weighted_residuals=resid,
            radius_nm=coord,
            radius_edges_nm=edges,
            number_probability=weights,
            number_density_cm3=z,
            volume_fraction_bin=z,
            volume_fraction_lower=z,
            volume_fraction_upper=z,
            differential_volume_fraction_per_nm=z,
            logarithmic_volume_distribution=z,
            cumulative_volume_fraction=cum,
            area_density_per_nm=z,
            logarithmic_area_distribution=z,
            cumulative_area_fraction=cum,
            iq0_bin_cm1=z,
            background_cm1=float(vals["background_cm1"]),
            results=results,
            statistics=stats,
            settings={
                "family": "Layered, Slit-Pore, and Clay Structures",
                "model_id": model_id,
                "parameters": vals,
                "preprocessing": asdict(preprocessing),
            },
            warnings=warnings,
        )
        profile.model_analysis = a
        done.append(a)
    return done


def fit_swelling_series(
    profiles: list[SANSProfile],
    preprocessing: PDSPPreprocessingSettings,
    model_name: str,
    initial: dict[str, float],
    fit_settings: PDSPFitSettings,
) -> list[PDSPAnalysis]:
    if len(profiles) < 2:
        return fit_layered_profiles(
            profiles, preprocessing, FINITE_STACK_ID, model_name, initial, fit_settings
        )
    prepared = [prepare_pdsp_data(p, preprocessing) for p in profiles]
    n = round(initial.get("n_layers", 10))
    sld = float(initial.get("layer_sld_1e6_a2", 4))
    gap_sld = float(initial.get("gap_sld_1e6_a2", 6))
    disorder = float(initial.get("disorder", 0.03))
    scale = float(initial.get("scale", 0.1))
    bg = float(initial.get("background_cm1", 0))
    t0 = float(initial.get("thickness_nm", 3))
    gaps = [
        float(initial.get(f"gap_{i+1}_nm", initial.get("gap_nm", 5 + i)))
        for i in range(len(profiles))
    ]
    x0 = np.array([t0, *gaps])
    lo = np.r_[1e-4, np.zeros(len(gaps))]
    hi = np.r_[1e5, np.full(len(gaps), 1e5)]
    sigmas = [np.maximum(d.processed_uncertainty, 1e-12) for d in prepared]
    state_slds = []
    for profile in profiles:
        state = {"layer_sld_1e6_a2": sld, "gap_sld_1e6_a2": gap_sld}
        apply_properties_slds(state, profile, "layer_sld_1e6_a2", "gap_sld_1e6_a2")
        state_slds.append((state["layer_sld_1e6_a2"], state["gap_sld_1e6_a2"]))

    def pred(v, i):
        layer_sld_i, gap_sld_i = state_slds[i]
        return layered_intensity(
            prepared[i].q,
            FINITE_STACK_ID,
            LayeredParameters(
                v[0], v[i + 1], n, disorder, 0.05, layer_sld_i, gap_sld_i, scale, bg, 0
            ),
        )[0]

    def residual(v):
        return np.concatenate(
            [
                (pred(v, i) - d.processed_intensity) / sigmas[i]
                for i, d in enumerate(prepared)
            ]
        )

    result = least_squares(
        residual,
        x0,
        bounds=(lo, hi),
        max_nfev=fit_settings.max_iterations,
        xtol=fit_settings.tolerance,
        ftol=fit_settings.tolerance,
        gtol=fit_settings.tolerance,
    )
    v = result.x
    out = []
    for i, (profile, d) in enumerate(zip(profiles, prepared, strict=True)):
        local = {
            **initial,
            "thickness_nm": float(v[0]),
            "gap_nm": float(v[i + 1]),
            "n_layers": n,
            "disorder": disorder,
            "layer_sld_1e6_a2": sld,
            "gap_sld_1e6_a2": gap_sld,
            "scale": scale,
            "background_cm1": bg,
        }
        a = fit_layered_profiles(
            [profile],
            preprocessing,
            FINITE_STACK_ID,
            model_name,
            local,
            PDSPFitSettings(
                **{**asdict(fit_settings), "max_iterations": 1, "use_d_q": False}
            ),
        )[0]
        a.settings["global_series_link"] = {
            "shared_wall_thickness_nm": float(v[0]),
            "state_specific_aperture_nm": [float(x) for x in v[1:]],
            "state_index": i,
        }
        out.append(a)
    return out


def write_layered_reports(profile: SANSProfile, output_dir: Path) -> list[Path]:
    a = profile.model_analysis
    if a is None:
        raise ValueError("Profile has no completed model analysis.")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = "".join(c if c.isalnum() or c in "-_" else "_" for c in profile.name)
    report = out / f"{stem}_layered_report.txt"
    curve = out / f"{stem}_layered_curve.csv"
    meta = out / f"{stem}_layered_metadata.json"
    report.write_text(
        "\n".join(
            [
                *report_header_lines(profile, f"scattering model: {a.model_name}"),
                f"Sample: {profile.name}",
                f"Model: {a.model_name}",
                f'Layer thickness (nm): {a.results.get("layer_thickness_nm",float("nan")):.8g}',
                f'Pore aperture (nm): {a.results.get("pore_aperture_nm",float("nan")):.8g}',
                f'Repeat spacing (nm): {a.results.get("repeat_spacing_nm")}',
                f'Layer count: {a.results.get("layer_count")}',
                f'Disorder/Caille: {a.results.get("disorder")}/{a.results.get("caille_parameter")}',
                "Infinite-sheet normalization and finite-stack assumptions are recorded in the model registry.",
                "Uncertainty: covariance with dQ effective variance.",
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

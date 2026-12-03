from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import csv

import numpy as np
from ._lazy import LazyModule, lazy_callable

from .models import SASProfile
from .sas import IntensityScale, ScatteringTechnique

# SciPy/pandas load on first use to keep application start-up fast.
pd = LazyModule("pandas")
minimize_scalar = lazy_callable("scipy.optimize", "minimize_scalar")

KEEP_SCALES = "Keep current scales"
FIT_MULTIPLICATIVE = "Fit multiplicative factor"
MANUAL_FACTOR = "Manual factor"
SCALING_OPTIONS = (KEEP_SCALES, FIT_MULTIPLICATIVE, MANUAL_FACTOR)

WEIGHTED_BLEND = "Uncertainty-weighted blend"
PREFER_LOWER_Q = "Prefer lower-q profile"
PREFER_HIGHER_Q = "Prefer higher-q profile"
CUT_MIDPOINT = "Cut at midpoint"
MANUAL_TRANSITION = "Manual transition q"
OVERLAP_OPTIONS = (
    WEIGHTED_BLEND,
    PREFER_LOWER_Q,
    PREFER_HIGHER_Q,
    CUT_MIDPOINT,
    MANUAL_TRANSITION,
)

INSTRUMENT_MODES: dict[ScatteringTechnique, tuple[str, ...]] = {
    ScatteringTechnique.SANS: ("SANS", "VSANS", "USANS"),
    ScatteringTechnique.SAXS: ("SAXS", "WSAXS", "USAXS"),
}


@dataclass(frozen=True)
class MergeDiagnostics:
    overlap_qmin: float
    overlap_qmax: float
    scale_a: float
    scale_b: float
    scale_factor_fitted: float
    reference: str
    scaling_method: str
    overlap_method: str
    transition_q: float | None
    rms_relative_mismatch: float
    points_in_overlap: int


@dataclass(frozen=True)
class MergeResult:
    profile: SASProfile
    diagnostics: MergeDiagnostics


def allowed_instrument_modes(technique: ScatteringTechnique | str) -> tuple[str, ...]:
    return INSTRUMENT_MODES[ScatteringTechnique.parse(technique)]


def _finite_sigma(values: np.ndarray) -> np.ndarray:
    sigma = np.asarray(values, dtype=float)
    finite_positive = np.isfinite(sigma) & (sigma > 0)
    if np.any(finite_positive):
        fallback = float(np.nanmedian(sigma[finite_positive]))
    else:
        fallback = 1.0
    return np.where(finite_positive, sigma, fallback)


def _interp_log_q(q_source: np.ndarray, values: np.ndarray, q_target: np.ndarray) -> np.ndarray:
    return np.interp(np.log(q_target), np.log(q_source), values)


def overlap_interval(profile_a: SASProfile, profile_b: SASProfile) -> tuple[float, float]:
    qmin = max(float(np.min(profile_a.q)), float(np.min(profile_b.q)))
    qmax = min(float(np.max(profile_a.q)), float(np.max(profile_b.q)))
    if not qmin < qmax:
        raise ValueError("The selected profiles do not have an overlapping q range.")
    return qmin, qmax


def _overlap_grid(profile_a: SASProfile, profile_b: SASProfile) -> np.ndarray:
    qmin, qmax = overlap_interval(profile_a, profile_b)
    qa = profile_a.q[(profile_a.q >= qmin) & (profile_a.q <= qmax)]
    qb = profile_b.q[(profile_b.q >= qmin) & (profile_b.q <= qmax)]
    count = max(12, min(200, max(qa.size, qb.size, 12)))
    return np.geomspace(qmin, qmax, count)


def fit_multiplicative_factor(reference: SASProfile, moving: SASProfile) -> tuple[float, float, int]:
    """Fit one multiplicative intensity factor in the shared q interval."""

    grid = _overlap_grid(reference, moving)
    ref_i = _interp_log_q(reference.q, reference.intensity, grid)
    mov_i = _interp_log_q(moving.q, moving.intensity, grid)
    ref_s = _interp_log_q(reference.q, _finite_sigma(reference.d_intensity), grid)
    mov_s = _interp_log_q(moving.q, _finite_sigma(moving.d_intensity), grid)
    finite = np.isfinite(ref_i) & np.isfinite(mov_i) & np.isfinite(ref_s) & np.isfinite(mov_s)
    if np.count_nonzero(finite) < 3:
        raise ValueError("At least three finite overlap points are required to fit a merge scale factor.")
    ref_i = ref_i[finite]
    mov_i = mov_i[finite]
    ref_s = ref_s[finite]
    mov_s = mov_s[finite]

    nonzero = np.abs(mov_i) > np.finfo(float).eps
    initial_ratios = ref_i[nonzero] / mov_i[nonzero]
    positive_ratios = initial_ratios[np.isfinite(initial_ratios) & (initial_ratios > 0)]
    initial = float(np.median(positive_ratios)) if positive_ratios.size else 1.0
    lower = max(1.0e-8, initial / 100.0)
    upper = max(lower * 10.0, initial * 100.0)

    def objective(scale: float) -> float:
        denominator = ref_s**2 + (scale * mov_s) ** 2
        denominator = np.maximum(denominator, np.finfo(float).tiny)
        return float(np.mean((ref_i - scale * mov_i) ** 2 / denominator))

    fitted = minimize_scalar(objective, bounds=(lower, upper), method="bounded")
    if not fitted.success or not np.isfinite(fitted.x) or fitted.x <= 0:
        raise ValueError("Unable to determine a stable multiplicative scale factor in the overlap.")
    scale = float(fitted.x)
    denominator = np.maximum(np.abs(ref_i), np.nanmedian(np.abs(ref_i)) * 1.0e-12 + 1.0e-30)
    rms_relative = float(np.sqrt(np.mean(((ref_i - scale * mov_i) / denominator) ** 2)))
    return scale, rms_relative, int(ref_i.size)


def _scaled_arrays(profile: SASProfile, scale: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    return (
        np.asarray(profile.q, dtype=float),
        np.asarray(profile.intensity, dtype=float) * scale,
        np.asarray(profile.d_intensity, dtype=float) * abs(scale),
        np.asarray(profile.d_q, dtype=float),
    )


def _blend_values(
    ia: np.ndarray,
    sa: np.ndarray,
    ib: np.ndarray,
    sb: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    valid_a = np.isfinite(sa) & (sa > 0)
    valid_b = np.isfinite(sb) & (sb > 0)
    both = valid_a & valid_b
    out_i = np.empty_like(ia, dtype=float)
    out_s = np.full_like(ia, np.nan, dtype=float)
    if np.any(both):
        wa = 1.0 / sa[both] ** 2
        wb = 1.0 / sb[both] ** 2
        out_i[both] = (wa * ia[both] + wb * ib[both]) / (wa + wb)
        out_s[both] = np.sqrt(1.0 / (wa + wb))
    only_a = valid_a & ~valid_b
    only_b = valid_b & ~valid_a
    neither = ~valid_a & ~valid_b
    out_i[only_a] = ia[only_a]
    out_s[only_a] = sa[only_a]
    out_i[only_b] = ib[only_b]
    out_s[only_b] = sb[only_b]
    out_i[neither] = 0.5 * (ia[neither] + ib[neither])
    return out_i, out_s


def _blend_overlap(
    low: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    high: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    qmin: float,
    qmax: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    lq, li, ldi, ldq = low
    hq, hi, hdi, hdq = high
    q_grid = np.unique(
        np.concatenate(
            (
                lq[(lq >= qmin) & (lq <= qmax)],
                hq[(hq >= qmin) & (hq <= qmax)],
            )
        )
    )
    if q_grid.size < 2:
        q_grid = np.geomspace(qmin, qmax, 12)
    li_g = _interp_log_q(lq, li, q_grid)
    hi_g = _interp_log_q(hq, hi, q_grid)
    ldi_g = _interp_log_q(lq, ldi, q_grid)
    hdi_g = _interp_log_q(hq, hdi, q_grid)
    ldq_g = _interp_log_q(lq, ldq, q_grid)
    hdq_g = _interp_log_q(hq, hdq, q_grid)
    intensity, d_intensity = _blend_values(li_g, ldi_g, hi_g, hdi_g)
    stacked_dq = np.vstack((ldq_g, hdq_g))
    finite_counts = np.sum(np.isfinite(stacked_dq), axis=0)
    d_q = np.full(q_grid.shape, np.nan, dtype=float)
    valid_dq = finite_counts > 0
    if np.any(valid_dq):
        d_q[valid_dq] = np.nansum(stacked_dq[:, valid_dq], axis=0) / finite_counts[valid_dq]
    return q_grid, intensity, d_intensity, d_q


def _combine_sections(
    sections: Iterable[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    arrays = list(sections)
    q = np.concatenate([item[0] for item in arrays])
    intensity = np.concatenate([item[1] for item in arrays])
    d_intensity = np.concatenate([item[2] for item in arrays])
    d_q = np.concatenate([item[3] for item in arrays])
    order = np.argsort(q)
    q = q[order]
    intensity = intensity[order]
    d_intensity = d_intensity[order]
    d_q = d_q[order]
    unique_q, inverse = np.unique(q, return_inverse=True)
    if unique_q.size == q.size:
        return q, intensity, d_intensity, d_q
    out_i = np.empty(unique_q.size, dtype=float)
    out_di = np.empty(unique_q.size, dtype=float)
    out_dq = np.empty(unique_q.size, dtype=float)
    for index in range(unique_q.size):
        selected = inverse == index
        values_i = intensity[selected]
        values_di = d_intensity[selected]
        if selected.sum() == 1:
            out_i[index] = values_i[0]
            out_di[index] = values_di[0]
        else:
            blend_i, blend_di = _blend_values(
                np.array([values_i[0]]), np.array([values_di[0]]),
                np.array([values_i[-1]]), np.array([values_di[-1]]),
            )
            out_i[index] = blend_i[0]
            out_di[index] = blend_di[0]
        dq_values = d_q[selected]
        out_dq[index] = np.nanmean(dq_values) if np.any(np.isfinite(dq_values)) else np.nan
    return unique_q, out_i, out_di, out_dq


def _merged_intensity_scale(a: SASProfile, b: SASProfile, scaling_method: str, reference: str) -> IntensityScale:
    if a.intensity_scale is IntensityScale.ABSOLUTE and b.intensity_scale is IntensityScale.ABSOLUTE:
        return IntensityScale.ABSOLUTE
    reference_profile = a if reference == "A" else b
    if scaling_method != KEEP_SCALES and reference_profile.intensity_scale is IntensityScale.ABSOLUTE:
        return IntensityScale.ABSOLUTE
    if a.intensity_scale is IntensityScale.RELATIVE or b.intensity_scale is IntensityScale.RELATIVE:
        return IntensityScale.RELATIVE
    return IntensityScale.UNKNOWN


def merge_profiles(
    profile_a: SASProfile,
    profile_b: SASProfile,
    *,
    output_name: str,
    reference: str = "B",
    scaling_method: str = FIT_MULTIPLICATIVE,
    manual_factor: float | None = None,
    overlap_method: str = WEIGHTED_BLEND,
    transition_q: float | None = None,
    mode_a: str | None = None,
    mode_b: str | None = None,
) -> MergeResult:
    if profile_a is profile_b:
        raise ValueError("Choose two different profiles to merge.")
    if profile_a.technique is not profile_b.technique:
        raise ValueError("Only profiles from the same scattering technique can be merged.")
    probe = profile_a.technique
    allowed_modes = allowed_instrument_modes(probe)
    if mode_a is not None and mode_a not in allowed_modes:
        raise ValueError(f"Instrument mode {mode_a!r} is not valid for {probe.value}.")
    if mode_b is not None and mode_b not in allowed_modes:
        raise ValueError(f"Instrument mode {mode_b!r} is not valid for {probe.value}.")
    if mode_a is not None and mode_b is not None and mode_a == mode_b:
        raise ValueError("Choose different instrument/q-range modes for the two profiles.")
    if scaling_method not in SCALING_OPTIONS:
        raise ValueError(f"Unsupported scaling method {scaling_method!r}.")
    if overlap_method not in OVERLAP_OPTIONS:
        raise ValueError(f"Unsupported overlap method {overlap_method!r}.")
    if reference not in {"A", "B"}:
        raise ValueError("Reference must be profile A or B.")
    qmin, qmax = overlap_interval(profile_a, profile_b)

    # Guard known sample-state mismatches instead of silently stitching them.
    for attribute, label, tolerance in (
        ("pressure_mpa", "pressure", 1.0e-9),
        ("temperature_c", "temperature", 1.0e-9),
    ):
        value_a = getattr(profile_a, attribute)
        value_b = getattr(profile_b, attribute)
        if value_a is not None and value_b is not None and not np.isclose(value_a, value_b, atol=tolerance, rtol=0.0):
            raise ValueError(f"The selected profiles have different {label} metadata and cannot be merged as one sample state.")

    if scaling_method == KEEP_SCALES:
        fitted = 1.0
        mismatch = float("nan")
        points = int(_overlap_grid(profile_a, profile_b).size)
    elif scaling_method == MANUAL_FACTOR:
        if manual_factor is None or not np.isfinite(float(manual_factor)) or float(manual_factor) <= 0:
            raise ValueError("Manual merge factor must be positive and finite.")
        fitted = float(manual_factor)
        mismatch = float("nan")
        points = int(_overlap_grid(profile_a, profile_b).size)
    else:
        ref_profile = profile_a if reference == "A" else profile_b
        moving_profile = profile_b if reference == "A" else profile_a
        fitted, mismatch, points = fit_multiplicative_factor(ref_profile, moving_profile)

    if reference == "A":
        scale_a, scale_b = 1.0, fitted
    else:
        scale_a, scale_b = fitted, 1.0
    if scaling_method == KEEP_SCALES:
        scale_a = scale_b = 1.0

    arrays_a = _scaled_arrays(profile_a, scale_a)
    arrays_b = _scaled_arrays(profile_b, scale_b)
    midpoint = float(np.sqrt(qmin * qmax))
    if overlap_method == MANUAL_TRANSITION:
        if transition_q is None or not np.isfinite(float(transition_q)):
            raise ValueError("Enter a finite transition q for manual transition merging.")
        transition = float(transition_q)
        if not qmin <= transition <= qmax:
            raise ValueError("Manual transition q must lie inside the detected overlap.")
    elif overlap_method == CUT_MIDPOINT:
        transition = midpoint
    else:
        transition = None

    # Define lower- and higher-q datasets independently of A/B selection order.
    if float(np.min(profile_a.q)) <= float(np.min(profile_b.q)):
        low, high = arrays_a, arrays_b
        low_name, high_name = "A", "B"
    else:
        low, high = arrays_b, arrays_a
        low_name, high_name = "B", "A"
    lq, li, ldi, ldq = low
    hq, hi, hdi, hdq = high

    low_before = lq < qmin
    high_after = hq > qmax
    sections: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = [
        (lq[low_before], li[low_before], ldi[low_before], ldq[low_before])
    ]
    if overlap_method == WEIGHTED_BLEND:
        sections.append(_blend_overlap(low, high, qmin, qmax))
    elif overlap_method == PREFER_LOWER_Q:
        selected = (lq >= qmin) & (lq <= qmax)
        sections.append((lq[selected], li[selected], ldi[selected], ldq[selected]))
    elif overlap_method == PREFER_HIGHER_Q:
        selected = (hq >= qmin) & (hq <= qmax)
        sections.append((hq[selected], hi[selected], hdi[selected], hdq[selected]))
    else:
        assert transition is not None
        low_selected = (lq >= qmin) & (lq <= transition)
        high_selected = (hq > transition) & (hq <= qmax)
        sections.extend(
            (
                (lq[low_selected], li[low_selected], ldi[low_selected], ldq[low_selected]),
                (hq[high_selected], hi[high_selected], hdi[high_selected], hdq[high_selected]),
            )
        )
    sections.append((hq[high_after], hi[high_after], hdi[high_after], hdq[high_after]))
    q, intensity, d_intensity, d_q = _combine_sections(sections)
    if q.size < 3:
        raise ValueError("The proposed merge does not contain enough q points.")

    merge_metadata = {
        "profile_a": profile_a.name,
        "profile_b": profile_b.name,
        "mode_a": mode_a or "unspecified",
        "mode_b": mode_b or "unspecified",
        "reference": reference,
        "scaling_method": scaling_method,
        "scale_a": scale_a,
        "scale_b": scale_b,
        "overlap_method": overlap_method,
        "overlap_qmin_A-1": qmin,
        "overlap_qmax_A-1": qmax,
        "transition_q_A-1": transition,
        "rms_relative_mismatch": mismatch,
        "low_q_profile": low_name,
        "high_q_profile": high_name,
    }
    sample_metadata = dict(profile_a.sample_metadata)
    sample_metadata.update({key: value for key, value in profile_b.sample_metadata.items() if key not in sample_metadata})
    acquisition_metadata = {
        "merge": merge_metadata,
        "source_a_acquisition": dict(profile_a.acquisition_metadata),
        "source_b_acquisition": dict(profile_b.acquisition_metadata),
    }
    same_wavelength = (
        profile_a.wavelength_a is not None
        and profile_b.wavelength_a is not None
        and np.isclose(profile_a.wavelength_a, profile_b.wavelength_a, rtol=1.0e-9, atol=0.0)
    )
    same_energy = (
        profile_a.xray_energy_kev is not None
        and profile_b.xray_energy_kev is not None
        and np.isclose(profile_a.xray_energy_kev, profile_b.xray_energy_kev, rtol=1.0e-9, atol=0.0)
    )
    merged = SASProfile(
        name=str(output_name).strip() or f"{profile_a.name}_{profile_b.name}_merged",
        q=q,
        intensity=intensity,
        d_intensity=d_intensity,
        d_q=d_q,
        technique=probe,
        intensity_scale=_merged_intensity_scale(profile_a, profile_b, scaling_method, reference),
        sample_metadata=sample_metadata,
        acquisition_metadata=acquisition_metadata,
        wavelength_a=profile_a.wavelength_a if same_wavelength else None,
        xray_energy_kev=profile_a.xray_energy_kev if same_energy else None,
        pressure_mpa=profile_a.pressure_mpa if profile_a.pressure_mpa is not None else profile_b.pressure_mpa,
        temperature_c=profile_a.temperature_c if profile_a.temperature_c is not None else profile_b.temperature_c,
        source_provenance=f"MATSAS merge of {profile_a.name} and {profile_b.name}",
        reduction_state="merged_reduced_1d",
    )
    diagnostics = MergeDiagnostics(
        overlap_qmin=qmin,
        overlap_qmax=qmax,
        scale_a=float(scale_a),
        scale_b=float(scale_b),
        scale_factor_fitted=float(fitted),
        reference=reference,
        scaling_method=scaling_method,
        overlap_method=overlap_method,
        transition_q=transition,
        rms_relative_mismatch=mismatch,
        points_in_overlap=points,
    )
    return MergeResult(merged, diagnostics)


def _merged_profile_metadata(profile: SASProfile) -> list[tuple[str, object]]:
    """Return ordered profile/merge metadata for text and workbook exports."""

    rows: list[tuple[str, object]] = [
        ("technique", profile.technique.value),
        ("intensity_scale", profile.intensity_scale.value),
        ("reduction_state", profile.reduction_state),
        ("source_provenance", profile.source_provenance),
    ]
    merge = profile.acquisition_metadata.get("merge", {})
    if isinstance(merge, dict):
        for key in (
            "profile_a",
            "profile_b",
            "mode_a",
            "mode_b",
            "reference",
            "scaling_method",
            "scale_a",
            "scale_b",
            "overlap_method",
            "overlap_qmin_A-1",
            "overlap_qmax_A-1",
            "transition_q_A-1",
            "rms_relative_mismatch",
        ):
            if key in merge and merge[key] is not None:
                rows.append((f"merge_{key}", merge[key]))
    return rows


def merged_profile_text(profile: SASProfile) -> str:
    """Serialize a merged profile as tab-delimited reduced 1-D text with provenance."""

    lines = [f"# {key}: {value}" for key, value in _merged_profile_metadata(profile)]
    lines.append("# Q_A-1\tI\tdI\tdQ_A-1")
    for q, intensity, d_intensity, d_q in zip(
        profile.q,
        profile.intensity,
        profile.d_intensity,
        profile.d_q,
        strict=True,
    ):
        lines.append(f"{q:.12g}\t{intensity:.12g}\t{d_intensity:.12g}\t{d_q:.12g}")
    return "\n".join(lines) + "\n"


def _export_csv(profile: SASProfile, output: Path) -> None:
    with output.open("w", encoding="utf-8", newline="") as handle:
        for key, value in _merged_profile_metadata(profile):
            handle.write(f"# {key}: {value}\n")
        writer = csv.writer(handle)
        writer.writerow(("Q_A-1", "I", "dI", "dQ_A-1"))
        for row in zip(
            profile.q,
            profile.intensity,
            profile.d_intensity,
            profile.d_q,
            strict=True,
        ):
            writer.writerow(tuple(f"{float(value):.12g}" for value in row))


def _export_xlsx(profile: SASProfile, output: Path) -> None:
    data = pd.DataFrame(
        {
            "Q_A-1": profile.q,
            "I": profile.intensity,
            "dI": profile.d_intensity,
            "dQ_A-1": profile.d_q,
        }
    )
    metadata = pd.DataFrame(_merged_profile_metadata(profile), columns=("key", "value"))
    with pd.ExcelWriter(output, engine="openpyxl") as writer:
        data.to_excel(writer, index=False, sheet_name="Profile")
        metadata.to_excel(writer, index=False, sheet_name="Metadata")


def export_merged_profile(profile: SASProfile, path: str | Path) -> Path:
    """Export a merged profile in a supported reduced-data format.

    Text/ASCII/DAT use tab-delimited ASCII with provenance comments, CSV uses
    comma-delimited data with the same provenance comments, and XLSX stores the
    numerical profile and metadata on separate sheets. Legacy XLS is readable
    on import but is intentionally not emitted; callers should choose XLSX.
    """

    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    suffix = output.suffix.lower()
    if suffix in {".txt", ".dat", ".asc", ".ascii"}:
        output.write_text(merged_profile_text(profile), encoding="utf-8")
    elif suffix == ".csv":
        _export_csv(profile, output)
    elif suffix == ".xlsx":
        _export_xlsx(profile, output)
    elif suffix == ".xls":
        raise ValueError("Legacy .xls export is not supported; choose .xlsx instead.")
    else:
        raise ValueError(
            "Unsupported merged-profile export format. Choose TXT, DAT, ASCII, CSV, or XLSX."
        )
    return output

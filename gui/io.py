from __future__ import annotations

import re
from pathlib import Path

import numpy as np
from ._lazy import LazyModule

from .models import SASProfile, SANSProfile
from .sas import IntensityScale, ScatteringTechnique

# SciPy/pandas load on first use to keep application start-up fast.
pd = LazyModule("pandas")

_FLOAT_RE = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][-+]?\d+)?")


def _normalise_columns(rows: list[list[float]]) -> tuple[np.ndarray, ...]:
    valid = [row[:4] for row in rows if len(row) >= 2]
    if not valid:
        raise ValueError("No rows containing at least Q and I were found.")

    array = np.full((len(valid), 4), np.nan, dtype=float)
    for i, row in enumerate(valid):
        array[i, : len(row)] = row

    q, intensity, d_intensity, d_q = array.T
    mask = np.isfinite(q) & np.isfinite(intensity) & (q > 0)
    q = q[mask]
    intensity = intensity[mask]
    d_intensity = d_intensity[mask]
    d_q = d_q[mask]

    if q.size < 3:
        raise ValueError("At least three valid rows with positive Q are required.")

    order = np.argsort(q)
    q = q[order]
    intensity = intensity[order]
    d_intensity = d_intensity[order]
    d_q = d_q[order]

    # Collapse duplicate Q values to avoid zero-width integration intervals.
    unique_q, inverse = np.unique(q, return_inverse=True)
    if unique_q.size != q.size:
        i_out = np.empty_like(unique_q)
        di_out = np.empty_like(unique_q)
        dq_out = np.empty_like(unique_q)
        for idx in range(unique_q.size):
            selected = inverse == idx
            i_out[idx] = np.nanmean(intensity[selected])
            di_vals = d_intensity[selected]
            dq_vals = d_q[selected]
            di_out[idx] = (
                np.nanmean(di_vals) if np.any(np.isfinite(di_vals)) else np.nan
            )
            dq_out[idx] = (
                np.nanmean(dq_vals) if np.any(np.isfinite(dq_vals)) else np.nan
            )
        q, intensity, d_intensity, d_q = unique_q, i_out, di_out, dq_out

    return q, intensity, d_intensity, d_q


def parse_numeric_text(text: str) -> tuple[np.ndarray, ...]:
    rows: list[list[float]] = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith(("#", "!", "//")):
            continue
        raw_tokens = re.split(r"[,;\t\s]+", stripped)
        numeric_tokens: list[float] = []
        for token in raw_tokens:
            cleaned = token.strip().replace("D", "E").replace("d", "e")
            if _FLOAT_RE.fullmatch(cleaned):
                numeric_tokens.append(float(cleaned))
        if len(numeric_tokens) >= 2:
            rows.append(numeric_tokens[:4])
    return _normalise_columns(rows)



_METADATA_RE = re.compile(r"^\s*(?:#|!|//)\s*([A-Za-z0-9_. -]+?)\s*[:=]\s*(.*?)\s*$")


def parse_profile_metadata(text: str) -> dict[str, str]:
    """Extract lightweight key/value metadata from reduced 1-D SAS text files."""
    result: dict[str, str] = {}
    for line in text.splitlines():
        match = _METADATA_RE.match(line)
        if not match:
            continue
        key = re.sub(r"[^a-z0-9]+", "_", match.group(1).strip().lower()).strip("_")
        if key:
            result[key] = match.group(2).strip()
    return result


def _meta_float(metadata: dict[str, str], *keys: str) -> float | None:
    for key in keys:
        raw = metadata.get(key)
        if raw is None or raw == "":
            continue
        match = _FLOAT_RE.search(raw.replace("D", "E").replace("d", "e"))
        if match:
            return float(match.group(0))
    return None


def _meta_text(metadata: dict[str, str], *keys: str) -> str | None:
    for key in keys:
        value = metadata.get(key)
        if value is not None and str(value).strip():
            return str(value).strip()
    return None


def read_sas_profile_file(
    path: str | Path,
    *,
    technique: ScatteringTechnique | str,
    intensity_scale: IntensityScale | str = IntensityScale.UNKNOWN,
    wavelength_a: float | None = None,
    xray_energy_kev: float | None = None,
    source_provenance: str = "reduced_1d/imported",
) -> SASProfile:
    """Read a reduced 1-D SANS/SAXS profile with explicit probe and scale metadata."""
    file_path = Path(path)
    suffix = file_path.suffix.lower()
    probe = ScatteringTechnique.parse(technique)
    scale = IntensityScale.parse(intensity_scale)
    metadata: dict[str, str] = {}

    if suffix in {".xlsx", ".xls"}:
        frame = pd.read_excel(file_path, header=None)
        numeric = frame.apply(pd.to_numeric, errors="coerce")
        rows = []
        for row in numeric.itertuples(index=False, name=None):
            first_four = list(row[:4])
            if len(first_four) >= 2 and pd.notna(first_four[0]) and pd.notna(first_four[1]):
                values = [float(first_four[0]), float(first_four[1])]
                values.extend(float(v) if pd.notna(v) else float("nan") for v in first_four[2:4])
                rows.append(values)
        q, intensity, d_intensity, d_q = _normalise_columns(rows)
    else:
        text = file_path.read_text(encoding="utf-8", errors="ignore")
        metadata = parse_profile_metadata(text)
        q, intensity, d_intensity, d_q = parse_numeric_text(text)

    declared_probe = metadata.get("technique") or metadata.get("scattering_technique")
    if declared_probe and ScatteringTechnique.parse(declared_probe) is not probe:
        raise ValueError(
            f"File metadata declares {declared_probe}, but the import was requested as {probe.value}."
        )
    declared_scale = metadata.get("intensity_scale") or metadata.get("scale")
    if declared_scale:
        scale = IntensityScale.parse(declared_scale)

    file_wavelength = _meta_float(metadata, "wavelength_a", "wavelength", "lambda_a")
    file_energy = _meta_float(metadata, "xray_energy_kev", "energy_kev", "x_ray_energy_kev")
    if wavelength_a is None:
        wavelength_a = file_wavelength
    if xray_energy_kev is None:
        xray_energy_kev = file_energy

    sample_metadata: dict[str, object] = {}
    acquisition_metadata: dict[str, object] = {}
    thickness = _meta_float(metadata, "sample_thickness_mm", "thickness_mm")
    transmission = _meta_float(metadata, "transmission", "sample_transmission")
    if thickness is not None:
        sample_metadata["thickness_mm"] = thickness
    if transmission is not None:
        acquisition_metadata["transmission"] = transmission
    correction_keys = {
        "empty_cell_subtraction": ("empty_cell_subtraction", "empty_cell_subtracted", "capillary_subtraction"),
        "solvent_background_subtraction": ("solvent_background_subtraction", "solvent_subtracted", "background_subtracted"),
        "absolute_calibration": ("absolute_calibration", "absolute_calibrated", "absolute_scale_calibration"),
    }
    for target_key, source_keys in correction_keys.items():
        value = _meta_text(metadata, *source_keys)
        if value is not None:
            acquisition_metadata[target_key] = value
    for source_key, target_key in (
        ("beamline", "beamline"),
        ("instrument", "instrument"),
        ("source", "source"),
        ("reduction_provenance", "reduction_provenance"),
        ("calibration_provenance", "calibration_provenance"),
    ):
        if metadata.get(source_key):
            acquisition_metadata[target_key] = metadata[source_key]

    return SASProfile(
        name=file_path.stem,
        q=q,
        intensity=intensity,
        d_intensity=d_intensity,
        d_q=d_q,
        source_path=file_path,
        technique=probe,
        intensity_scale=scale,
        sample_metadata=sample_metadata,
        acquisition_metadata=acquisition_metadata,
        wavelength_a=wavelength_a,
        xray_energy_kev=xray_energy_kev,
        source_provenance=source_provenance,
        reduction_state=metadata.get("reduction_state", "reduced_1d"),
    )


def read_profile_file(path: str | Path) -> SANSProfile:
    # Backward-compatible SANS reader. Existing MATSAS workflows historically
    # treated imported reduced SANS demo/profile files as absolute scale. New
    # probe-aware imports should use read_sas_profile_file and specify scale.
    return read_sas_profile_file(
        path,
        technique=ScatteringTechnique.SANS,
        intensity_scale=IntensityScale.ABSOLUTE,
        source_provenance="legacy SANS import",
    )


def sas_profile_from_pasted_text(
    text: str,
    name: str,
    *,
    technique: ScatteringTechnique | str,
    intensity_scale: IntensityScale | str = IntensityScale.UNKNOWN,
    wavelength_a: float | None = None,
    xray_energy_kev: float | None = None,
) -> SASProfile:
    q, intensity, d_intensity, d_q = parse_numeric_text(text)
    return SASProfile(
        name=name.strip() or "pasted_profile",
        q=q, intensity=intensity, d_intensity=d_intensity, d_q=d_q,
        technique=technique, intensity_scale=intensity_scale,
        wavelength_a=wavelength_a, xray_energy_kev=xray_energy_kev,
        source_provenance="pasted reduced 1-D SAS", reduction_state="reduced_1d",
    )


def profile_from_pasted_text(text: str, name: str) -> SANSProfile:
    q, intensity, d_intensity, d_q = parse_numeric_text(text)
    return SANSProfile(
        name=name.strip() or "pasted_profile",
        q=q,
        intensity=intensity,
        d_intensity=d_intensity,
        d_q=d_q,
    )

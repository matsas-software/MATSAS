from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Sequence

import numpy as np

from .sas import ScatteringTechnique
from .xray_sld import parse_formula

if TYPE_CHECKING:
    from .models import SASProfile


_K_EDGE_KEV = {
    "C": 0.284,
    "O": 0.532,
    "Al": 1.559,
    "Si": 1.839,
    "P": 2.145,
    "S": 2.472,
    "Ca": 4.038,
    "Ti": 4.966,
    "Cr": 5.989,
    "Mn": 6.539,
    "Fe": 7.112,
    "Co": 7.709,
    "Ni": 8.333,
    "Cu": 8.979,
    "Zn": 9.659,
    "Se": 12.658,
    "Br": 13.474,
    "Mo": 20.000,
}


@dataclass(frozen=True)
class ContrastSeriesValidation:
    technique: ScatteringTechnique
    dataset_count: int
    varying_quantity: str
    values: tuple[float | str | None, ...]
    warnings: tuple[str, ...] = ()

    def as_record(self) -> dict[str, Any]:
        return {
            "technique": self.technique.value,
            "dataset_count": self.dataset_count,
            "varying_quantity": self.varying_quantity,
            "values": list(self.values),
            "warnings": list(self.warnings),
            "conventional_saxs_only": self.technique is ScatteringTechnique.SAXS,
        }


def _metadata_value(profile: "SASProfile", key: str) -> Any:
    for source in (profile.contrast_metadata, profile.sample_metadata, profile.acquisition_metadata):
        if isinstance(source, dict) and key in source:
            return source[key]
    return None


def _series_axis(profiles: Sequence["SASProfile"]) -> tuple[str, tuple[float | str | None, ...]]:
    pressure = tuple(p.pressure_mpa for p in profiles)
    if all(x is not None for x in pressure) and len({float(x) for x in pressure if x is not None}) > 1:
        return "pressure_mpa", pressure
    temperature = tuple(p.temperature_c for p in profiles)
    if all(x is not None for x in temperature) and len({float(x) for x in temperature if x is not None}) > 1:
        return "temperature_c", temperature
    named = tuple(_metadata_value(p, "contrast_series_value") for p in profiles)
    labels = tuple(_metadata_value(p, "contrast_series_parameter") for p in profiles)
    if all(v is not None for v in named) and len({str(v) for v in named}) > 1:
        label_set = {str(x).strip() for x in labels if x is not None and str(x).strip()}
        return (next(iter(label_set)) if len(label_set) == 1 else "contrast_state"), named
    return "contrast_state", tuple(range(len(profiles)))


def _elements(profile: "SASProfile") -> set[str]:
    raw = _metadata_value(profile, "formula")
    if raw:
        try:
            return set(parse_formula(str(raw)))
        except ValueError:
            return set()
    raw_elements = _metadata_value(profile, "elements")
    if isinstance(raw_elements, str):
        return {x.strip() for x in raw_elements.replace(";", ",").split(",") if x.strip()}
    if isinstance(raw_elements, (list, tuple, set)):
        return {str(x).strip() for x in raw_elements if str(x).strip()}
    return set()


def _edge_risk(profile: "SASProfile") -> str | None:
    flag = _metadata_value(profile, "near_absorption_edge")
    if str(flag).strip().lower() in {"1", "true", "yes", "y"}:
        return "metadata flags the measurement as near an absorption edge"
    energy = profile.xray_energy_kev
    if energy is None or not np.isfinite(float(energy)):
        return None
    explicit = _metadata_value(profile, "absorption_edge_kev")
    edges: list[tuple[str, float]] = []
    if explicit is not None:
        try:
            edges.append(("declared", float(explicit)))
        except (TypeError, ValueError):
            pass
    for symbol in _elements(profile):
        if symbol in _K_EDGE_KEV:
            edges.append((symbol, _K_EDGE_KEV[symbol]))
    for symbol, edge in edges:
        tolerance = max(0.05, 0.01 * edge)
        if abs(float(energy) - edge) <= tolerance:
            return f"{energy:g} keV lies close to the {symbol} absorption edge ({edge:g} keV)"
    return None


def validate_contrast_series(
    profiles: Sequence["SASProfile"],
    sld_rows: Sequence[Sequence[float]] | None = None,
) -> ContrastSeriesValidation:
    if not profiles:
        raise ValueError("Contrast analysis requires at least one dataset.")
    technique = profiles[0].technique
    if any(p.technique is not technique for p in profiles):
        raise ValueError("A contrast series cannot mix SANS and SAXS datasets.")
    if sld_rows is not None:
        if len(sld_rows) != len(profiles):
            raise ValueError("The contrast series requires one SLD state per dataset.")
        for row in sld_rows:
            values = tuple(float(x) for x in row)
            if len(values) != 3 or not all(np.isfinite(values)):
                raise ValueError("Each contrast-series SLD state must contain three finite values.")
    warnings: list[str] = []
    if len(profiles) == 1:
        warnings.append("A single contrast state is being analysed; joint contrast-series identifiability is not claimed.")
        return ContrastSeriesValidation(technique, 1, "single_contrast_state", (0,), tuple(warnings))
    if technique is ScatteringTechnique.SAXS:
        energies = [float(p.xray_energy_kev) for p in profiles if p.xray_energy_kev is not None]
        if len(energies) >= 2 and np.ptp(energies) > 1.0e-6:
            risks = [risk for p in profiles if (risk := _edge_risk(p))]
            if risks:
                raise ValueError(
                    "Energy-varying SAXS data require anomalous-scattering treatment: "
                    + "; ".join(risks)
                    + ". Conventional scalar X-ray SLD analysis is blocked."
                )
            warnings.append(
                "X-ray energy varies across the series; conventional SAXS treatment assumes all energies are verified away from relevant absorption edges."
            )
    axis, values = _series_axis(profiles)
    return ContrastSeriesValidation(technique, len(profiles), axis, values, tuple(warnings))

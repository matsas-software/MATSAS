from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np

from .sas import ScatteringTechnique

SLD_UNIT = "1e-6 A^-2"


@dataclass(frozen=True)
class ScatteringLengthDensity:
    value_1e6_a2: float
    technique: ScatteringTechnique | str
    source: str = "user supplied"
    component: str = "component"

    def __post_init__(self) -> None:
        object.__setattr__(self, "technique", ScatteringTechnique.parse(self.technique))
        value = float(self.value_1e6_a2)
        if not np.isfinite(value):
            raise ValueError("SLD must be finite.")
        object.__setattr__(self, "value_1e6_a2", value)
        if not str(self.source).strip():
            raise ValueError("SLD source provenance must not be empty.")

    @property
    def value_a2(self) -> float:
        return self.value_1e6_a2 * 1.0e-6

    def as_record(self) -> dict[str, object]:
        return {
            "value_1e6_a2": self.value_1e6_a2,
            "unit": SLD_UNIT,
            "technique": self.technique.value,
            "source": self.source,
            "component": self.component,
        }


@dataclass(frozen=True)
class ContrastResult:
    first: ScatteringLengthDensity
    second: ScatteringLengthDensity

    def __post_init__(self) -> None:
        if self.first.technique is not self.second.technique:
            raise ValueError("Contrast endpoints must use the same scattering technique.")

    @property
    def signed_1e6_a2(self) -> float:
        return self.first.value_1e6_a2 - self.second.value_1e6_a2

    @property
    def signed_a2(self) -> float:
        return self.first.value_a2 - self.second.value_a2

    @property
    def squared_a4(self) -> float:
        return self.signed_a2**2

    def as_record(self) -> dict[str, object]:
        return {
            "technique": self.first.technique.value,
            "signed_1e6_a2": self.signed_1e6_a2,
            "squared_A-4": self.squared_a4,
            "first": self.first.as_record(),
            "second": self.second.as_record(),
        }


class ContrastProvider:
    def __init__(self, technique: ScatteringTechnique | str) -> None:
        self.technique = ScatteringTechnique.parse(technique)

    def sld(
        self,
        value_1e6_a2: float,
        *,
        source: str = "user supplied",
        component: str = "component",
    ) -> ScatteringLengthDensity:
        return ScatteringLengthDensity(value_1e6_a2, self.technique, source, component)

    def contrast(
        self,
        first_1e6_a2: float,
        second_1e6_a2: float,
        *,
        source: str = "user supplied",
        first_component: str = "component 1",
        second_component: str = "component 2",
    ) -> ContrastResult:
        return ContrastResult(
            self.sld(first_1e6_a2, source=source, component=first_component),
            self.sld(second_1e6_a2, source=source, component=second_component),
        )

    def squared_matrix_a4(self, values_1e6_a2: Iterable[float]) -> np.ndarray:
        rho = np.asarray(tuple(float(v) for v in values_1e6_a2), dtype=float) * 1.0e-6
        if rho.ndim != 1 or rho.size < 2 or np.any(~np.isfinite(rho)):
            raise ValueError("At least two finite SLD values are required.")
        return (rho[:, None] - rho[None, :]) ** 2


def signed_contrast_1e6_a2(first: float, second: float) -> float:
    """Return the signed SLD difference in the common SAS SLD unit."""
    return float(first) - float(second)


def squared_contrast_a4(first: float, second: float) -> float:
    """Return the squared SLD difference in A^-4."""
    return (signed_contrast_1e6_a2(first, second) * 1.0e-6) ** 2


def squared_contrast_matrix_a4(values_1e6_a2: Iterable[float]) -> np.ndarray:
    values = np.asarray(tuple(float(v) for v in values_1e6_a2), dtype=float)
    if values.ndim != 1 or values.size < 2 or np.any(~np.isfinite(values)):
        raise ValueError("At least two finite SLD values are required.")
    rho = values * 1.0e-6
    return (rho[:, None] - rho[None, :]) ** 2


PROPERTIES_SLD_SOURCE = "Properties tab (SLD1 = matrix/phase 1, SLD2 = pore/phase 2)"
PANEL_SLD_SOURCE = "Analysis panel SLD fields (Properties SLD1/SLD2 not supplied)"


def properties_sld_pair(profile: object) -> tuple[float, float] | None:
    """Return the sample's Properties-tab (SLD1, SLD2) in 1e-6 A^-2 when both are finite."""

    sld1 = getattr(profile, "sld1_1e6_a2", None)
    sld2 = getattr(profile, "sld2_1e6_a2", None)
    if sld1 is None or sld2 is None:
        return None
    try:
        pair = (float(sld1), float(sld2))
    except (TypeError, ValueError):
        return None
    if not all(np.isfinite(value) for value in pair):
        return None
    return pair


def apply_properties_slds(
    values: dict[str, float],
    profile: object,
    phase1_key: str,
    phase2_key: str,
) -> str:
    """Overwrite two SLD entries with the sample's Properties values when available.

    Phase 1 is the matrix/solid and phase 2 the pore or second phase, matching the
    two-phase convention used by the invariant and Pores-and-Particles workflows. The
    Analysis-panel values remain the fallback for samples without Properties SLDs.
    """

    pair = properties_sld_pair(profile)
    if pair is None:
        return PANEL_SLD_SOURCE
    values[phase1_key], values[phase2_key] = pair
    return PROPERTIES_SLD_SOURCE

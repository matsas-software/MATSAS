from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import TYPE_CHECKING, Any

from .sas import IntensityScale, ScatteringTechnique

if TYPE_CHECKING:
    from .models import SASProfile


class CorrectionState(str, Enum):
    APPLIED_UPSTREAM = "applied_upstream"
    NOT_APPLIED = "not_applied"
    NOT_APPLICABLE = "not_applicable"
    UNKNOWN = "unknown"

    @classmethod
    def parse(cls, value: object | None) -> "CorrectionState":
        if isinstance(value, cls):
            return value
        if value is None:
            return cls.UNKNOWN
        text = str(value).strip().lower().replace("-", "_").replace(" ", "_")
        aliases = {
            "applied": cls.APPLIED_UPSTREAM,
            "applied_upstream": cls.APPLIED_UPSTREAM,
            "yes": cls.APPLIED_UPSTREAM,
            "true": cls.APPLIED_UPSTREAM,
            "1": cls.APPLIED_UPSTREAM,
            "not_applied": cls.NOT_APPLIED,
            "no": cls.NOT_APPLIED,
            "false": cls.NOT_APPLIED,
            "0": cls.NOT_APPLIED,
            "not_applicable": cls.NOT_APPLICABLE,
            "n_a": cls.NOT_APPLICABLE,
            "na": cls.NOT_APPLICABLE,
            "unknown": cls.UNKNOWN,
            "unverified": cls.UNKNOWN,
            "": cls.UNKNOWN,
        }
        try:
            return aliases[text]
        except KeyError as exc:
            raise ValueError(f"Unsupported correction state {value!r}.") from exc


@dataclass(frozen=True)
class ReducedDataValidation:
    valid: bool
    errors: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)

    def require_valid(self) -> None:
        if self.errors:
            raise ValueError(" ".join(self.errors))


def _state(metadata: dict[str, Any], key: str) -> CorrectionState:
    return CorrectionState.parse(metadata.get(key))


def validate_reduced_profile(profile: "SASProfile") -> ReducedDataValidation:
    """Validate reduced 1-D provenance without redoing upstream beamline reduction."""
    errors: list[str] = []
    warnings: list[str] = []
    sample = profile.sample_metadata if isinstance(profile.sample_metadata, dict) else {}
    acquisition = profile.acquisition_metadata if isinstance(profile.acquisition_metadata, dict) else {}

    reduction_state = str(profile.reduction_state or "").strip().lower()
    if reduction_state not in {"reduced_1d", "reduced-1d", "1d_reduced"}:
        errors.append(
            "MATSAS analysis requires reduced one-dimensional SAS data; raw detector reduction is outside this workflow."
        )

    thickness = sample.get("thickness_mm")
    if thickness is not None:
        try:
            thickness_value = float(thickness)
        except (TypeError, ValueError):
            errors.append("Sample thickness must be numeric when supplied.")
        else:
            if not (thickness_value > 0.0):
                errors.append("Sample thickness must be positive when supplied.")

    transmission = acquisition.get("transmission")
    if transmission is not None:
        try:
            transmission_value = float(transmission)
        except (TypeError, ValueError):
            errors.append("Transmission must be numeric when supplied.")
        else:
            if not (0.0 < transmission_value <= 1.0):
                errors.append("Transmission must lie in the interval (0, 1].")

    cell = _state(acquisition, "empty_cell_subtraction")
    solvent = _state(acquisition, "solvent_background_subtraction")
    calibration = _state(acquisition, "absolute_calibration")

    if profile.technique is ScatteringTechnique.SAXS:
        if thickness is None:
            warnings.append("SAXS sample thickness is not recorded in the reduced-data metadata.")
        if transmission is None:
            warnings.append("SAXS transmission is not recorded in the reduced-data metadata.")
        if cell is CorrectionState.UNKNOWN:
            warnings.append("SAXS empty-cell/capillary subtraction status is unverified.")
        if solvent is CorrectionState.UNKNOWN:
            warnings.append("SAXS solvent/background subtraction status is unverified.")

    if profile.intensity_scale is IntensityScale.ABSOLUTE:
        if calibration is CorrectionState.NOT_APPLIED:
            errors.append(
                "The profile is marked Absolute but its absolute-calibration metadata says not applied."
            )
        elif calibration is CorrectionState.UNKNOWN:
            warnings.append(
                "Absolute intensity is declared, but the upstream absolute-calibration status is unverified."
            )
    elif calibration is CorrectionState.APPLIED_UPSTREAM:
        warnings.append(
            "Upstream absolute calibration is recorded, but the profile intensity scale is not marked Absolute."
        )

    provenance = acquisition.get("reduction_provenance")
    if profile.technique is ScatteringTechnique.SAXS and not provenance:
        warnings.append("SAXS reduction provenance is not recorded.")

    normalized = {
        "reduction_state": "reduced_1d" if not errors or reduction_state in {"reduced_1d", "reduced-1d", "1d_reduced"} else reduction_state,
        "empty_cell_subtraction": cell.value,
        "solvent_background_subtraction": solvent.value,
        "absolute_calibration": calibration.value,
        "reduction_provenance": provenance or "unverified",
        "processing_scope": "upstream reduction metadata + MATSAS 1-D analysis preprocessing",
    }
    return ReducedDataValidation(not errors, tuple(errors), tuple(warnings), normalized)

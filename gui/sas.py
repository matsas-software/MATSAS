from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any


class ScatteringTechnique(str, Enum):
    SANS = "SANS"
    SAXS = "SAXS"

    @classmethod
    def parse(cls, value: object) -> "ScatteringTechnique":
        if isinstance(value, cls):
            return value
        text = str(value).strip().upper()
        try:
            return cls(text)
        except ValueError as exc:
            raise ValueError(
                f"Unsupported scattering technique {value!r}; expected SANS or SAXS."
            ) from exc


class IntensityScale(str, Enum):
    ABSOLUTE = "Absolute"
    RELATIVE = "Relative"
    UNKNOWN = "Unknown/unverified"

    @classmethod
    def parse(cls, value: object) -> "IntensityScale":
        if isinstance(value, cls):
            return value
        text = str(value).strip().lower()
        aliases = {
            "absolute": cls.ABSOLUTE,
            "abs": cls.ABSOLUTE,
            "relative": cls.RELATIVE,
            "rel": cls.RELATIVE,
            "unknown": cls.UNKNOWN,
            "unknown/unverified": cls.UNKNOWN,
            "unverified": cls.UNKNOWN,
        }
        if text in aliases:
            return aliases[text]
        raise ValueError(
            f"Unsupported intensity scale {value!r}; expected Absolute, Relative, or Unknown/unverified."
        )


@dataclass(frozen=True)
class IntensityOperationPolicy:
    operation: str
    absolute_required: bool
    description: str


_INTENSITY_POLICIES: dict[str, IntensityOperationPolicy] = {
    "guinier": IntensityOperationPolicy("guinier", False, "Guinier size analysis"),
    "porod_exponent": IntensityOperationPolicy("porod_exponent", False, "Porod exponent analysis"),
    "fractal_exponent": IntensityOperationPolicy("fractal_exponent", False, "Fractal exponent analysis"),
    "shape_fit": IntensityOperationPolicy("shape_fit", False, "Shape/model fitting with a free scale"),
    "relative_invariant": IntensityOperationPolicy("relative_invariant", False, "Relative invariant integral"),
    "invariant_volume_fraction": IntensityOperationPolicy("invariant_volume_fraction", True, "Invariant-derived absolute volume fraction"),
    "absolute_number_density": IntensityOperationPolicy("absolute_number_density", True, "Absolute number density"),
    "absolute_surface_area": IntensityOperationPolicy("absolute_surface_area", True, "Absolute surface area"),
    "absolute_model_volume_fraction": IntensityOperationPolicy("absolute_model_volume_fraction", True, "Absolute model-derived volume fraction"),
}


def intensity_operation_policy(operation: str) -> IntensityOperationPolicy:
    key = str(operation).strip().lower()
    try:
        return _INTENSITY_POLICIES[key]
    except KeyError as exc:
        raise ValueError(f"Unknown SAS intensity-scale operation {operation!r}.") from exc


def operation_allowed(scale: IntensityScale | str, operation: str) -> bool:
    parsed = IntensityScale.parse(scale)
    policy = intensity_operation_policy(operation)
    return not policy.absolute_required or parsed is IntensityScale.ABSOLUTE


def intensity_scale_warning(scale: IntensityScale | str, operation: str) -> str | None:
    parsed = IntensityScale.parse(scale)
    policy = intensity_operation_policy(operation)
    if not policy.absolute_required or parsed is IntensityScale.ABSOLUTE:
        return None
    return (
        f"{policy.description} requires verified absolute intensity; the profile is "
        f"{parsed.value}. The absolute physical quantity is not reported."
    )


def require_absolute_intensity(scale: IntensityScale | str, operation: str) -> None:
    warning = intensity_scale_warning(scale, operation)
    if warning is not None:
        raise ValueError(warning)


@dataclass(frozen=True)
class SASContext:
    technique: ScatteringTechnique = ScatteringTechnique.SANS
    wavelength_a: float | None = None
    xray_energy_kev: float | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        object.__setattr__(self, "technique", ScatteringTechnique.parse(self.technique))
        if self.wavelength_a is not None and self.wavelength_a <= 0:
            raise ValueError("Wavelength must be positive when supplied.")
        if self.xray_energy_kev is not None and self.xray_energy_kev <= 0:
            raise ValueError("X-ray energy must be positive when supplied.")
        if self.technique is ScatteringTechnique.SANS and self.xray_energy_kev is not None:
            raise ValueError("X-ray energy is only valid for SAXS data.")

    @property
    def radiation_label(self) -> str:
        return "neutron" if self.technique is ScatteringTechnique.SANS else "X-ray"

    @property
    def sld_label(self) -> str:
        return (
            "neutron coherent scattering-length density"
            if self.technique is ScatteringTechnique.SANS
            else "X-ray scattering-length density"
        )

    def as_record(self) -> dict[str, Any]:
        return {
            "technique": self.technique.value,
            "wavelength_a": self.wavelength_a,
            "xray_energy_kev": self.xray_energy_kev,
            "metadata": dict(self.metadata),
        }

    @classmethod
    def from_record(cls, record: object) -> "SASContext":
        if not isinstance(record, dict):
            return cls()
        return cls(
            technique=ScatteringTechnique.parse(record.get("technique", "SANS")),
            wavelength_a=_optional_positive(record.get("wavelength_a"), "Wavelength"),
            xray_energy_kev=_optional_positive(record.get("xray_energy_kev"), "X-ray energy"),
            metadata=dict(record.get("metadata", {}))
            if isinstance(record.get("metadata", {}), dict)
            else {},
        )


def _optional_positive(value: object, label: str) -> float | None:
    if value is None or value == "":
        return None
    parsed = float(value)
    if parsed <= 0:
        raise ValueError(f"{label} must be positive when supplied.")
    return parsed


def technique_name(value: object) -> str:
    return ScatteringTechnique.parse(value).value

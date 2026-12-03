from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np

from .material_library import resolve_material_or_formula
from .neutron_sld import calculate_neutron_sld
from .sas import ScatteringTechnique
from .xray_sld import calculate_xray_sld


VOLUME_FRACTION = "Volume fraction"
VOLUME_PERCENT = "Volume %"
MASS_FRACTION = "Mass fraction"
MASS_PERCENT = "Mass %"
MIXTURE_BASIS_OPTIONS = (
    VOLUME_FRACTION,
    VOLUME_PERCENT,
    MASS_FRACTION,
    MASS_PERCENT,
)


@dataclass(frozen=True)
class MixtureComponent:
    material: str
    formula: str
    density_g_cm3: float
    input_fraction: float
    volume_fraction: float
    sld_1e6_a2: float
    electron_density_e_a3: float | None = None


@dataclass(frozen=True)
class MixtureSLDResult:
    technique: ScatteringTechnique
    basis: str
    components: tuple[MixtureComponent, ...]
    sld_1e6_a2: float
    electron_density_e_a3: float | None = None

    @property
    def total_input_fraction(self) -> float:
        return float(sum(component.input_fraction for component in self.components))


def _validated_input_fractions(values: Sequence[float], basis: str) -> np.ndarray:
    fractions = np.asarray(tuple(float(value) for value in values), dtype=float)
    if fractions.ndim != 1 or fractions.size < 2:
        raise ValueError("A mixture requires at least two components.")
    if np.any(~np.isfinite(fractions)) or np.any(fractions < 0):
        raise ValueError("Mixture fractions must be finite and nonnegative.")
    if not np.any(fractions > 0):
        raise ValueError("At least one mixture fraction must be positive.")
    expected = 100.0 if basis in {VOLUME_PERCENT, MASS_PERCENT} else 1.0
    tolerance = 1.0e-6 * max(1.0, expected)
    if not np.isclose(float(np.sum(fractions)), expected, rtol=0.0, atol=tolerance):
        suffix = "%" if expected == 100.0 else ""
        raise ValueError(f"Mixture fractions must sum to {expected:g}{suffix} for {basis} input.")
    return fractions / expected


def _volume_fractions(
    fractions: np.ndarray,
    densities: np.ndarray,
    basis: str,
) -> np.ndarray:
    if basis in {VOLUME_FRACTION, VOLUME_PERCENT}:
        return fractions
    if np.any(densities <= 0) or np.any(~np.isfinite(densities)):
        raise ValueError("Positive finite component densities are required for mass-based mixtures.")
    volume_amounts = fractions / densities
    total = float(np.sum(volume_amounts))
    if total <= 0:
        raise ValueError("Mass fractions and densities do not define a physical mixture volume.")
    return volume_amounts / total


def calculate_mixture_sld(
    entries: Iterable[tuple[str, float, float]],
    *,
    basis: str,
    technique: ScatteringTechnique | str,
) -> MixtureSLDResult:
    """Calculate effective homogeneous-mixture SLD from volume or mass composition.

    ``entries`` contains ``(material name or formula, density_g_cm3, fraction)``.
    Library names are resolved through the shared material library; arbitrary
    supported formulae remain valid inputs. Mass fractions are converted to
    volume fractions before SLD averaging.
    """

    if basis not in MIXTURE_BASIS_OPTIONS:
        raise ValueError(f"Unsupported mixture basis {basis!r}.")
    probe = ScatteringTechnique.parse(technique)
    raw = list(entries)
    if len(raw) < 2:
        raise ValueError("A mixture requires at least two components.")

    materials: list[str] = []
    formulas: list[str] = []
    densities: list[float] = []
    input_fractions: list[float] = []
    for material, density, fraction in raw:
        label = str(material).strip()
        formula, record = resolve_material_or_formula(label)
        density_value = float(density)
        fraction_value = float(fraction)
        if not np.isfinite(density_value) or density_value <= 0:
            raise ValueError(f"Density for {label or formula} must be positive and finite.")
        materials.append(record.name if record is not None else label)
        formulas.append(formula)
        densities.append(density_value)
        input_fractions.append(fraction_value)

    fraction_array = _validated_input_fractions(input_fractions, basis)
    density_array = np.asarray(densities, dtype=float)
    volume_fractions = _volume_fractions(fraction_array, density_array, basis)

    components: list[MixtureComponent] = []
    effective_sld = 0.0
    effective_electron_density = 0.0 if probe is ScatteringTechnique.SAXS else None
    for material, formula, density, input_fraction, volume_fraction in zip(
        materials,
        formulas,
        densities,
        input_fractions,
        volume_fractions,
        strict=True,
    ):
        if probe is ScatteringTechnique.SAXS:
            result = calculate_xray_sld(formula, density)
            electron_density = float(result.electron_density_e_a3)
            sld = float(result.sld_1e6_a2)
            assert effective_electron_density is not None
            effective_electron_density += float(volume_fraction) * electron_density
        else:
            result = calculate_neutron_sld(formula, density)
            electron_density = None
            sld = float(result.sld_1e6_a2)
        effective_sld += float(volume_fraction) * sld
        components.append(
            MixtureComponent(
                material=material,
                formula=formula,
                density_g_cm3=float(density),
                input_fraction=float(input_fraction),
                volume_fraction=float(volume_fraction),
                sld_1e6_a2=sld,
                electron_density_e_a3=electron_density,
            )
        )

    return MixtureSLDResult(
        technique=probe,
        basis=basis,
        components=tuple(components),
        sld_1e6_a2=float(effective_sld),
        electron_density_e_a3=(
            None if effective_electron_density is None else float(effective_electron_density)
        ),
    )

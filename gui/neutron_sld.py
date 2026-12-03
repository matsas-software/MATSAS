from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import N_A

from .contrast import ScatteringLengthDensity
from .sas import ScatteringTechnique
from .xray_sld import formula_properties, parse_formula

# Bound coherent scattering lengths for natural elemental composition, in fm.
# Values follow the NIST Center for Neutron Research reference table based on
# Neutron News 3(3), 1992. D is the 2H isotope and is provided explicitly for
# contrast-variation work. The real coherent component is used for SLD.
_NEUTRON_COHERENT_B_FM: dict[str, float] = {
    "H": -3.7390, "D": 6.671, "He": 3.26, "Li": -1.90, "Be": 7.79,
    "B": 5.30, "C": 6.6460, "N": 9.36, "O": 5.803, "F": 5.654,
    "Ne": 4.566, "Na": 3.63, "Mg": 5.375, "Al": 3.449, "Si": 4.1491,
    "P": 5.13, "S": 2.847, "Cl": 9.5770, "Ar": 1.909, "K": 3.67,
    "Ca": 4.70, "Sc": 12.29, "Ti": -3.438, "V": -0.3824, "Cr": 3.635,
    "Mn": -3.73, "Fe": 9.45, "Co": 2.49, "Ni": 10.3, "Cu": 7.718,
    "Zn": 5.680, "Ga": 7.288, "Ge": 8.185, "As": 6.58, "Se": 7.970,
    "Br": 6.795, "Kr": 7.81, "Rb": 7.09, "Sr": 7.02, "Y": 7.75,
    "Zr": 7.16, "Nb": 7.054, "Mo": 6.715, "Ru": 7.03, "Rh": 5.88,
    "Pd": 5.91, "Ag": 5.922, "Cd": 4.87, "In": 4.065, "Sn": 6.225,
    "Sb": 5.57, "Te": 5.80, "I": 5.28, "Xe": 4.92, "Cs": 5.42, "Ba": 5.07,
    "La": 8.24, "Ce": 4.84, "Pr": 4.58, "Nd": 7.69, "Sm": 0.80,
    "Eu": 7.22, "Gd": 6.5, "Tb": 7.38, "Dy": 16.9, "Ho": 8.01,
    "Er": 7.79, "Tm": 7.07, "Yb": 12.43, "Lu": 7.21, "Hf": 7.7,
    "Ta": 6.91, "W": 4.86, "Re": 9.2, "Os": 10.7, "Ir": 10.6,
    "Pt": 9.60, "Au": 7.63, "Hg": 12.692, "Tl": 8.776, "Pb": 9.405,
    "Bi": 8.532, "Th": 10.31, "U": 8.417,
}


@dataclass(frozen=True)
class NeutronSLDResult:
    formula: str
    density_g_cm3: float
    molar_mass_g_mol: float
    coherent_b_fm_per_formula: float
    formula_number_density_a3: float
    sld_1e6_a2: float
    source: str = "formula+density+NIST coherent neutron scattering lengths"

    def as_record(self) -> dict[str, float | str]:
        return {
            "formula": self.formula,
            "density_g_cm3": self.density_g_cm3,
            "molar_mass_g_mol": self.molar_mass_g_mol,
            "coherent_b_fm_per_formula": self.coherent_b_fm_per_formula,
            "formula_number_density_A-3": self.formula_number_density_a3,
            "neutron_sld_1e6_A-2": self.sld_1e6_a2,
            "source": self.source,
        }


def coherent_scattering_length_fm(formula: str) -> float:
    composition = parse_formula(formula)
    missing = sorted(symbol for symbol in composition if symbol not in _NEUTRON_COHERENT_B_FM)
    if missing:
        raise ValueError(
            "No neutron coherent scattering length is available in the MATSAS calculator for: "
            + ", ".join(missing)
            + ". Enter the neutron SLD directly in Properties for isotope-specific or unsupported compositions."
        )
    return float(sum(_NEUTRON_COHERENT_B_FM[symbol] * count for symbol, count in composition.items()))


def calculate_neutron_sld(formula: str, density_g_cm3: float) -> NeutronSLDResult:
    density = float(density_g_cm3)
    if not np.isfinite(density) or density < 0:
        raise ValueError("Material density must be finite and nonnegative.")
    molar_mass, _electrons = formula_properties(formula)
    total_b_fm = coherent_scattering_length_fm(formula)
    number_density = density * N_A / molar_mass / 1.0e24
    # 1 fm = 1e-5 Å. Convert Å^-2 to the conventional 1e-6 Å^-2 unit.
    sld_1e6_a2 = number_density * total_b_fm * 10.0
    return NeutronSLDResult(
        formula=str(formula).strip(),
        density_g_cm3=density,
        molar_mass_g_mol=float(molar_mass),
        coherent_b_fm_per_formula=float(total_b_fm),
        formula_number_density_a3=float(number_density),
        sld_1e6_a2=float(sld_1e6_a2),
    )


def neutron_sld_record(
    formula: str,
    density_g_cm3: float,
    *,
    component: str = "component",
) -> ScatteringLengthDensity:
    result = calculate_neutron_sld(formula, density_g_cm3)
    return ScatteringLengthDensity(
        result.sld_1e6_a2,
        ScatteringTechnique.SANS,
        source=f"Neutron coherent SLD from {result.formula} at {result.density_g_cm3:g} g cm^-3",
        component=component,
    )

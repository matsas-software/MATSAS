from __future__ import annotations

from dataclasses import dataclass
import re
from typing import Iterable, Mapping

import numpy as np
from scipy.constants import N_A, physical_constants

from .contrast import ScatteringLengthDensity
from .sas import ScatteringTechnique

CLASSICAL_ELECTRON_RADIUS_A = physical_constants["classical electron radius"][0] * 1.0e10

_ELEMENT_DATA: dict[str, tuple[int, float]] = {
    "H": (1, 1.008), "D": (1, 2.01410177812), "He": (2, 4.002602), "Li": (3, 6.94), "Be": (4, 9.0121831),
    "B": (5, 10.81), "C": (6, 12.011), "N": (7, 14.007), "O": (8, 15.999),
    "F": (9, 18.998403163), "Ne": (10, 20.1797), "Na": (11, 22.98976928), "Mg": (12, 24.305),
    "Al": (13, 26.9815385), "Si": (14, 28.085), "P": (15, 30.973761998), "S": (16, 32.06),
    "Cl": (17, 35.45), "Ar": (18, 39.948), "K": (19, 39.0983), "Ca": (20, 40.078),
    "Sc": (21, 44.955908), "Ti": (22, 47.867), "V": (23, 50.9415), "Cr": (24, 51.9961),
    "Mn": (25, 54.938044), "Fe": (26, 55.845), "Co": (27, 58.933194), "Ni": (28, 58.6934),
    "Cu": (29, 63.546), "Zn": (30, 65.38), "Ga": (31, 69.723), "Ge": (32, 72.630),
    "As": (33, 74.921595), "Se": (34, 78.971), "Br": (35, 79.904), "Kr": (36, 83.798),
    "Rb": (37, 85.4678), "Sr": (38, 87.62), "Y": (39, 88.90584), "Zr": (40, 91.224),
    "Nb": (41, 92.90637), "Mo": (42, 95.95), "Tc": (43, 98.0), "Ru": (44, 101.07),
    "Rh": (45, 102.90550), "Pd": (46, 106.42), "Ag": (47, 107.8682), "Cd": (48, 112.414),
    "In": (49, 114.818), "Sn": (50, 118.710), "Sb": (51, 121.760), "Te": (52, 127.60),
    "I": (53, 126.90447), "Xe": (54, 131.293), "Cs": (55, 132.90545196), "Ba": (56, 137.327),
    "La": (57, 138.90547), "Ce": (58, 140.116), "Pr": (59, 140.90766), "Nd": (60, 144.242),
    "Pm": (61, 145.0), "Sm": (62, 150.36), "Eu": (63, 151.964), "Gd": (64, 157.25),
    "Tb": (65, 158.92535), "Dy": (66, 162.500), "Ho": (67, 164.93033), "Er": (68, 167.259),
    "Tm": (69, 168.93422), "Yb": (70, 173.045), "Lu": (71, 174.9668), "Hf": (72, 178.49),
    "Ta": (73, 180.94788), "W": (74, 183.84), "Re": (75, 186.207), "Os": (76, 190.23),
    "Ir": (77, 192.217), "Pt": (78, 195.084), "Au": (79, 196.966569), "Hg": (80, 200.592),
    "Tl": (81, 204.38), "Pb": (82, 207.2), "Bi": (83, 208.98040), "Po": (84, 209.0),
    "At": (85, 210.0), "Rn": (86, 222.0), "Fr": (87, 223.0), "Ra": (88, 226.0),
    "Ac": (89, 227.0), "Th": (90, 232.0377), "Pa": (91, 231.03588), "U": (92, 238.02891),
    "Np": (93, 237.0), "Pu": (94, 244.0), "Am": (95, 243.0), "Cm": (96, 247.0),
    "Bk": (97, 247.0), "Cf": (98, 251.0), "Es": (99, 252.0), "Fm": (100, 257.0),
    "Md": (101, 258.0), "No": (102, 259.0), "Lr": (103, 266.0), "Rf": (104, 267.0),
    "Db": (105, 268.0), "Sg": (106, 269.0), "Bh": (107, 270.0), "Hs": (108, 269.0),
    "Mt": (109, 278.0), "Ds": (110, 281.0), "Rg": (111, 282.0), "Cn": (112, 285.0),
    "Nh": (113, 286.0), "Fl": (114, 289.0), "Mc": (115, 290.0), "Lv": (116, 293.0),
    "Ts": (117, 294.0), "Og": (118, 294.0),
}

_TOKEN_RE = re.compile(r"([A-Z][a-z]?|\(|\)|\d+(?:\.\d+)?)")


@dataclass(frozen=True)
class XraySLDResult:
    formula: str
    density_g_cm3: float
    molar_mass_g_mol: float
    electrons_per_formula: float
    electron_density_e_a3: float
    sld_1e6_a2: float
    source: str = "formula+density"

    def as_record(self) -> dict[str, float | str]:
        return {
            "formula": self.formula,
            "density_g_cm3": self.density_g_cm3,
            "molar_mass_g_mol": self.molar_mass_g_mol,
            "electrons_per_formula": self.electrons_per_formula,
            "electron_density_e_A-3": self.electron_density_e_a3,
            "xray_sld_1e6_A-2": self.sld_1e6_a2,
            "source": self.source,
        }


def _merge(target: dict[str, float], source: Mapping[str, float], factor: float = 1.0) -> None:
    for symbol, count in source.items():
        target[symbol] = target.get(symbol, 0.0) + float(count) * factor


def _parse_group(text: str) -> dict[str, float]:
    tokens = _TOKEN_RE.findall(text)
    if "".join(tokens) != text:
        raise ValueError(f"Unsupported chemical-formula syntax: {text!r}.")
    stack: list[dict[str, float]] = [{}]
    i = 0
    while i < len(tokens):
        token = tokens[i]
        if token == "(":
            stack.append({})
            i += 1
            continue
        if token == ")":
            if len(stack) == 1:
                raise ValueError("Unmatched closing parenthesis in chemical formula.")
            group = stack.pop()
            factor = 1.0
            if i + 1 < len(tokens) and re.fullmatch(r"\d+(?:\.\d+)?", tokens[i + 1]):
                factor = float(tokens[i + 1])
                i += 1
            _merge(stack[-1], group, factor)
            i += 1
            continue
        if re.fullmatch(r"\d+(?:\.\d+)?", token):
            raise ValueError("A stoichiometric coefficient must follow an element or group.")
        if token not in _ELEMENT_DATA:
            raise ValueError(f"Unknown element symbol {token!r}.")
        count = 1.0
        if i + 1 < len(tokens) and re.fullmatch(r"\d+(?:\.\d+)?", tokens[i + 1]):
            count = float(tokens[i + 1])
            i += 1
        stack[-1][token] = stack[-1].get(token, 0.0) + count
        i += 1
    if len(stack) != 1:
        raise ValueError("Unmatched opening parenthesis in chemical formula.")
    return stack[0]


def parse_formula(formula: str) -> dict[str, float]:
    text = str(formula).strip().replace(" ", "")
    if not text:
        raise ValueError("Chemical formula must not be empty.")
    total: dict[str, float] = {}
    for segment in text.split("·"):
        if not segment:
            raise ValueError("Chemical formula contains an empty segment.")
        match = re.match(r"^(\d+(?:\.\d+)?)([A-Z(].*)$", segment)
        factor = 1.0
        body = segment
        if match:
            factor = float(match.group(1))
            body = match.group(2)
        _merge(total, _parse_group(body), factor)
    return total


def formula_properties(formula: str) -> tuple[float, float]:
    composition = parse_formula(formula)
    molar_mass = sum(_ELEMENT_DATA[s][1] * n for s, n in composition.items())
    electrons = sum(_ELEMENT_DATA[s][0] * n for s, n in composition.items())
    if molar_mass <= 0 or electrons < 0:
        raise ValueError("Chemical formula does not define a physical composition.")
    return float(molar_mass), float(electrons)


def calculate_xray_sld(formula: str, density_g_cm3: float) -> XraySLDResult:
    density = float(density_g_cm3)
    if not np.isfinite(density) or density < 0:
        raise ValueError("Material density must be finite and nonnegative.")
    molar_mass, electrons = formula_properties(formula)
    electron_density = density * N_A / molar_mass * electrons / 1.0e24
    sld = CLASSICAL_ELECTRON_RADIUS_A * electron_density / 1.0e-6
    return XraySLDResult(
        formula=str(formula).strip(),
        density_g_cm3=density,
        molar_mass_g_mol=molar_mass,
        electrons_per_formula=electrons,
        electron_density_e_a3=float(electron_density),
        sld_1e6_a2=float(sld),
    )


def xray_sld_record(
    formula: str,
    density_g_cm3: float,
    *,
    component: str = "component",
) -> ScatteringLengthDensity:
    result = calculate_xray_sld(formula, density_g_cm3)
    return ScatteringLengthDensity(
        result.sld_1e6_a2,
        ScatteringTechnique.SAXS,
        source=f"X-ray electron density from {result.formula} at {result.density_g_cm3:g} g cm^-3",
        component=component,
    )


def direct_xray_sld_record(
    value_1e6_a2: float,
    *,
    source: str = "user supplied X-ray SLD",
    component: str = "component",
) -> ScatteringLengthDensity:
    return ScatteringLengthDensity(value_1e6_a2, ScatteringTechnique.SAXS, source, component)


def mixture_sld_1e6_a2(
    component_slds_1e6_a2: Iterable[float],
    volume_fractions: Iterable[float],
) -> float:
    sld = np.asarray(tuple(float(v) for v in component_slds_1e6_a2), dtype=float)
    fractions = np.asarray(tuple(float(v) for v in volume_fractions), dtype=float)
    if sld.ndim != 1 or fractions.ndim != 1 or sld.size == 0 or sld.size != fractions.size:
        raise ValueError("Mixture SLD values and volume fractions must have equal nonzero length.")
    if np.any(~np.isfinite(sld)) or np.any(~np.isfinite(fractions)) or np.any(fractions < 0):
        raise ValueError("Mixture values must be finite and volume fractions nonnegative.")
    if not np.isclose(float(np.sum(fractions)), 1.0, rtol=0.0, atol=1e-8):
        raise ValueError("Mixture volume fractions must sum to one.")
    return float(np.dot(sld, fractions))

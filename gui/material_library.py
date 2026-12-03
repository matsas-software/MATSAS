from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class MaterialRecord:
    name: str
    formula: str
    density_g_cm3: float
    category: str
    details: str
    aliases: tuple[str, ...] = ()


# Reference densities are nominal room-condition values for convenient SLD setup.
# They are deliberately editable in the calculators because polymorph, porosity,
# composition, pressure and temperature can change the density of a real sample.
_MATERIALS: tuple[MaterialRecord, ...] = (
    # Silica, feldspars and common framework silicates
    MaterialRecord("Quartz", "SiO2", 2.65, "Mineral", "Crystalline silica (alpha-quartz).", ("alpha quartz",)),
    MaterialRecord("Amorphous silica", "SiO2", 2.20, "Material", "Fused/amorphous silica reference density.", ("fused silica", "silica glass")),
    MaterialRecord("Albite", "NaAlSi3O8", 2.62, "Mineral", "Sodium feldspar end member."),
    MaterialRecord("Orthoclase", "KAlSi3O8", 2.56, "Mineral", "Potassium feldspar end member.", ("K-feldspar", "potassium feldspar")),
    MaterialRecord("Anorthite", "CaAl2Si2O8", 2.76, "Mineral", "Calcium plagioclase end member."),
    MaterialRecord("Muscovite", "KAl2(AlSi3O10)(OH)2", 2.83, "Mineral", "Dioctahedral mica."),
    MaterialRecord("Biotite", "K(Mg3)(AlSi3O10)(OH)2", 3.09, "Mineral", "Mg-rich reference composition for biotite mica."),
    MaterialRecord("Kaolinite", "Al2Si2O5(OH)4", 2.60, "Mineral", "1:1 dioctahedral clay mineral."),
    MaterialRecord("Illite", "K0.65Al2(Al0.65Si3.35)O10(OH)2", 2.75, "Mineral", "Representative illite composition; natural illite is compositionally variable."),
    MaterialRecord("Montmorillonite", "Na0.33(Al1.67Mg0.33)Si4O10(OH)2", 2.35, "Mineral", "Representative Na-montmorillonite layer composition; interlayer water is not included."),
    MaterialRecord("Chlorite", "Mg5Al(AlSi3)O10(OH)8", 2.75, "Mineral", "Mg-rich chlorite reference composition."),
    MaterialRecord("Forsterite", "Mg2SiO4", 3.27, "Mineral", "Magnesium olivine end member."),
    MaterialRecord("Fayalite", "Fe2SiO4", 4.39, "Mineral", "Iron olivine end member."),
    MaterialRecord("Enstatite", "Mg2Si2O6", 3.20, "Mineral", "Mg orthopyroxene end member."),
    MaterialRecord("Diopside", "CaMgSi2O6", 3.28, "Mineral", "Ca-Mg clinopyroxene."),
    MaterialRecord("Wollastonite", "CaSiO3", 2.86, "Mineral", "Calcium silicate."),
    MaterialRecord("Zircon", "ZrSiO4", 4.65, "Mineral", "Zirconium silicate."),
    # Carbonates
    MaterialRecord("Calcite", "CaCO3", 2.71, "Mineral", "Trigonal calcium carbonate."),
    MaterialRecord("Aragonite", "CaCO3", 2.93, "Mineral", "Orthorhombic calcium carbonate polymorph."),
    MaterialRecord("Dolomite", "CaMg(CO3)2", 2.85, "Mineral", "Calcium-magnesium carbonate."),
    MaterialRecord("Magnesite", "MgCO3", 3.00, "Mineral", "Magnesium carbonate."),
    MaterialRecord("Siderite", "FeCO3", 3.96, "Mineral", "Iron carbonate."),
    MaterialRecord("Rhodochrosite", "MnCO3", 3.69, "Mineral", "Manganese carbonate."),
    MaterialRecord("Ankerite", "CaFe0.5Mg0.5(CO3)2", 3.05, "Mineral", "Representative Fe-Mg ankerite composition; natural compositions vary."),
    # Sulfates, halides and phosphates
    MaterialRecord("Gypsum", "CaSO4(H2O)2", 2.32, "Mineral", "Hydrated calcium sulfate (CaSO4·2H2O)."),
    MaterialRecord("Anhydrite", "CaSO4", 2.98, "Mineral", "Anhydrous calcium sulfate."),
    MaterialRecord("Barite", "BaSO4", 4.48, "Mineral", "Barium sulfate."),
    MaterialRecord("Celestite", "SrSO4", 3.96, "Mineral", "Strontium sulfate."),
    MaterialRecord("Halite", "NaCl", 2.17, "Mineral", "Sodium chloride.", ("rock salt", "sodium chloride")),
    MaterialRecord("Sylvite", "KCl", 1.99, "Mineral", "Potassium chloride."),
    MaterialRecord("Fluorite", "CaF2", 3.18, "Mineral", "Calcium fluoride."),
    MaterialRecord("Hydroxyapatite", "Ca5(PO4)3(OH)", 3.16, "Mineral", "Hydroxyl apatite end member.", ("apatite",)),
    # Oxides and hydroxides
    MaterialRecord("Hematite", "Fe2O3", 5.26, "Mineral", "Iron(III) oxide."),
    MaterialRecord("Magnetite", "Fe3O4", 5.18, "Mineral", "Mixed-valence iron oxide."),
    MaterialRecord("Goethite", "FeO(OH)", 4.28, "Mineral", "Iron oxyhydroxide."),
    MaterialRecord("Rutile", "TiO2", 4.25, "Mineral", "Rutile polymorph of titanium dioxide."),
    MaterialRecord("Anatase", "TiO2", 3.89, "Mineral", "Anatase polymorph of titanium dioxide."),
    MaterialRecord("Corundum", "Al2O3", 3.99, "Mineral", "Crystalline aluminum oxide.", ("alumina",)),
    MaterialRecord("Periclase", "MgO", 3.58, "Mineral", "Magnesium oxide."),
    MaterialRecord("Brucite", "Mg(OH)2", 2.39, "Mineral", "Magnesium hydroxide."),
    MaterialRecord("Gibbsite", "Al(OH)3", 2.42, "Mineral", "Aluminum hydroxide polymorph."),
    MaterialRecord("Boehmite", "AlO(OH)", 3.01, "Mineral", "Aluminum oxyhydroxide."),
    # Sulfides
    MaterialRecord("Pyrite", "FeS2", 5.01, "Mineral", "Cubic iron disulfide."),
    MaterialRecord("Marcasite", "FeS2", 4.89, "Mineral", "Orthorhombic iron disulfide."),
    MaterialRecord("Chalcopyrite", "CuFeS2", 4.19, "Mineral", "Copper iron sulfide."),
    MaterialRecord("Sphalerite", "ZnS", 4.09, "Mineral", "Zinc sulfide."),
    # Fluids and common solvents (nominal room-condition reference densities)
    MaterialRecord("Water", "H2O", 0.997, "Fluid", "Liquid H2O reference near room temperature.", ("H2O", "light water")),
    MaterialRecord("Heavy water", "D2O", 1.106, "Fluid", "Liquid D2O reference near room temperature; D denotes deuterium.", ("D2O", "deuterium oxide")),
    MaterialRecord("Glycerol", "C3H8O3", 1.261, "Fluid", "Liquid glycerol reference near room temperature."),
    MaterialRecord("Propylene glycol", "C3H8O2", 1.036, "Fluid", "Liquid propylene glycol reference near room temperature."),
    # Common gases. Reference densities are ideal-gas values at 25 °C and 1 atm.
    # They are starting values only and must be replaced by the experiment-specific
    # density for pressurised, cryogenic or otherwise non-reference conditions.
    MaterialRecord("Carbon dioxide", "CO2", 0.00179885, "Gas", "CO2 gas; editable ideal-gas reference density at 25 °C and 1 atm. Use the pressure-temperature property workflow when experimental P-T conditions are available.", ("CO2", "carbon dioxide gas")),
    MaterialRecord("Methane", "CH4", 0.00065572, "Gas", "CH4 gas; editable ideal-gas reference density at 25 °C and 1 atm.", ("CH4", "methane gas")),
    MaterialRecord("Hydrogen", "H2", 0.0000823972, "Gas", "H2 gas; editable ideal-gas reference density at 25 °C and 1 atm. H denotes protium/natural hydrogen in the calculator.", ("H2", "hydrogen gas")),
    MaterialRecord("Deuterium", "D2", 0.000164649, "Gas", "D2 gas; editable ideal-gas reference density at 25 °C and 1 atm. D is explicit deuterium (²H) for neutron contrast calculations.", ("D2", "deuterium gas", "heavy hydrogen")),
    MaterialRecord("Nitrogen", "N2", 0.00114502, "Gas", "N2 gas; editable ideal-gas reference density at 25 °C and 1 atm.", ("N2", "nitrogen gas")),
    MaterialRecord("Oxygen", "O2", 0.00130792, "Gas", "O2 gas; editable ideal-gas reference density at 25 °C and 1 atm.", ("O2", "oxygen gas")),
    MaterialRecord("Helium", "He", 0.000163603, "Gas", "He gas; editable ideal-gas reference density at 25 °C and 1 atm; natural-isotopic-composition neutron scattering length is used.", ("He gas", "helium gas")),
    MaterialRecord("Argon", "Ar", 0.00163284, "Gas", "Ar gas; editable ideal-gas reference density at 25 °C and 1 atm.", ("Ar gas", "argon gas")),
    # Additional common salts and hydrated mineral references
    MaterialRecord("Nahcolite", "NaHCO3", 2.21, "Mineral", "Sodium bicarbonate mineral."),
    MaterialRecord("Natron", "Na2CO3(H2O)10", 1.46, "Mineral", "Hydrated sodium carbonate mineral."),
    MaterialRecord("Trona", "Na3H(CO3)2(H2O)2", 2.14, "Mineral", "Hydrated sodium bicarbonate-carbonate mineral."),
    MaterialRecord("Thenardite", "Na2SO4", 2.66, "Mineral", "Anhydrous sodium sulfate."),
    MaterialRecord("Mirabilite", "Na2SO4(H2O)10", 1.46, "Mineral", "Hydrated sodium sulfate."),
    MaterialRecord("Epsomite", "MgSO4(H2O)7", 1.68, "Mineral", "Hydrated magnesium sulfate."),
    MaterialRecord("Kieserite", "MgSO4(H2O)", 2.57, "Mineral", "Monohydrated magnesium sulfate."),
    MaterialRecord("Carnallite", "KMgCl3(H2O)6", 1.60, "Mineral", "Hydrated potassium-magnesium chloride."),
    MaterialRecord("Portlandite", "Ca(OH)2", 2.24, "Mineral", "Crystalline calcium hydroxide."),
    MaterialRecord("Lime", "CaO", 3.34, "Material", "Calcium oxide reference."),
    MaterialRecord("Ice Ih", "H2O", 0.917, "Material", "Hexagonal ice reference density near 0 °C."),
    # Engineering/common solid materials
    MaterialRecord("Graphite", "C", 2.26, "Material", "Crystalline graphite reference density."),
    MaterialRecord("Diamond", "C", 3.51, "Material", "Crystalline diamond reference density."),
    MaterialRecord("Silicon", "Si", 2.33, "Material", "Elemental crystalline silicon."),
    MaterialRecord("Silicon carbide", "SiC", 3.21, "Material", "Representative dense SiC."),
    MaterialRecord("Aluminum", "Al", 2.70, "Material", "Elemental aluminum."),
    MaterialRecord("Iron", "Fe", 7.87, "Material", "Elemental iron reference."),
    MaterialRecord("Nickel", "Ni", 8.90, "Material", "Elemental nickel."),
    MaterialRecord("Copper", "Cu", 8.96, "Material", "Elemental copper."),
    MaterialRecord("Zinc", "Zn", 7.14, "Material", "Elemental zinc."),
    MaterialRecord("Polyethylene", "C2H4", 0.94, "Material", "Representative polyethylene repeat-unit composition.", ("PE",)),
    MaterialRecord("Polystyrene", "C8H8", 1.05, "Material", "Representative polystyrene repeat-unit composition.", ("PS",)),
    MaterialRecord("PMMA", "C5H8O2", 1.18, "Material", "Poly(methyl methacrylate) repeat-unit composition.", ("polymethyl methacrylate",)),
    MaterialRecord("PTFE", "C2F4", 2.20, "Material", "Polytetrafluoroethylene repeat-unit composition.", ("Teflon", "polytetrafluoroethylene")),
    MaterialRecord("PVC", "C2H3Cl", 1.38, "Material", "Poly(vinyl chloride) repeat-unit composition.", ("polyvinyl chloride",)),
)

MATERIAL_LIBRARY: tuple[MaterialRecord, ...] = _MATERIALS


def material_names() -> tuple[str, ...]:
    return tuple(record.name for record in MATERIAL_LIBRARY)


def _normalise(text: str) -> str:
    return " ".join(str(text).strip().lower().replace("_", " ").split())


_LOOKUP: dict[str, MaterialRecord] = {}
for _record in MATERIAL_LIBRARY:
    for _key in (_record.name, *_record.aliases):
        _LOOKUP[_normalise(_key)] = _record


def find_material(name: str) -> MaterialRecord | None:
    return _LOOKUP.get(_normalise(name))


def resolve_material_or_formula(text: str) -> tuple[str, MaterialRecord | None]:
    raw = str(text).strip()
    if not raw:
        raise ValueError("Enter a material/mineral/fluid name or a chemical formula.")
    record = find_material(raw)
    return (record.formula, record) if record is not None else (raw, None)


def library_markdown_table() -> str:
    lines = [
        "| Name | Category | Formula | Reference density (g/cm³) | Chemical / material details |",
        "|---|---|---|---:|---|",
    ]
    for record in MATERIAL_LIBRARY:
        formula = record.formula.replace("|", "\\|")
        details = record.details.replace("|", "\\|")
        lines.append(
            f"| {record.name} | {record.category} | `{formula}` | {record.density_g_cm3:g} | {details} |"
        )
    return "\n".join(lines)

from __future__ import annotations

from gui.material_library import MATERIAL_LIBRARY, find_material, material_names, resolve_material_or_formula
from gui.neutron_sld import calculate_neutron_sld
from gui.xray_sld import calculate_xray_sld, parse_formula


def test_shared_material_library_is_broad_and_unique() -> None:
    assert len(MATERIAL_LIBRARY) >= 83
    names = material_names()
    assert len(names) == len(set(names))
    categories = {record.category for record in MATERIAL_LIBRARY}
    assert {"Mineral", "Fluid", "Gas", "Material"}.issubset(categories)


def test_library_alias_and_formula_resolution() -> None:
    orthoclase = find_material("K-feldspar")
    assert orthoclase is not None
    assert orthoclase.formula == "KAlSi3O8"
    formula, record = resolve_material_or_formula("Calcite")
    assert formula == "CaCO3"
    assert record is not None and record.density_g_cm3 == 2.71
    formula, record = resolve_material_or_formula("CaMg(CO3)2")
    assert formula == "CaMg(CO3)2"
    assert record is None


def test_every_library_record_is_usable_by_both_sld_calculators() -> None:
    for record in MATERIAL_LIBRARY:
        parse_formula(record.formula)
        xray = calculate_xray_sld(record.formula, record.density_g_cm3)
        neutron = calculate_neutron_sld(record.formula, record.density_g_cm3)
        assert xray.density_g_cm3 == record.density_g_cm3
        assert neutron.density_g_cm3 == record.density_g_cm3


def test_deuterium_is_supported_by_shared_formula_parser() -> None:
    assert parse_formula("D2O") == {"D": 2.0, "O": 1.0}
    h = calculate_xray_sld("H2O", 1.0)
    d = calculate_xray_sld("D2O", 1.0)
    assert d.electrons_per_formula == h.electrons_per_formula
    assert d.molar_mass_g_mol > h.molar_mass_g_mol


def test_common_gases_are_in_shared_library_and_work_for_both_probes() -> None:
    expected = {
        "Carbon dioxide": "CO2",
        "Methane": "CH4",
        "Hydrogen": "H2",
        "Deuterium": "D2",
        "Nitrogen": "N2",
        "Oxygen": "O2",
        "Helium": "He",
        "Argon": "Ar",
    }
    names = set(material_names())
    assert set(expected).issubset(names)
    for name, formula in expected.items():
        record = find_material(name)
        assert record is not None
        assert record.category == "Gas"
        assert record.formula == formula
        assert record.density_g_cm3 > 0
        calculate_xray_sld(record.formula, record.density_g_cm3)
        calculate_neutron_sld(record.formula, record.density_g_cm3)
    assert find_material("CO2") is not None
    assert find_material("D2") is not None
    assert find_material("D2").formula == "D2"

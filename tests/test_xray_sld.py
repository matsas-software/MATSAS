from __future__ import annotations

import math

import pytest
from scipy.constants import N_A, physical_constants

from gui.sas import ScatteringTechnique
from gui.xray_sld import (
    CLASSICAL_ELECTRON_RADIUS_A,
    calculate_xray_sld,
    direct_xray_sld_record,
    formula_properties,
    mixture_sld_1e6_a2,
    parse_formula,
    xray_sld_record,
)


def test_formula_parser_supports_groups_and_hydrates() -> None:
    assert parse_formula("SiO2") == {"Si": 1.0, "O": 2.0}
    assert parse_formula("Ca(OH)2") == {"Ca": 1.0, "O": 2.0, "H": 2.0}
    assert parse_formula("CuSO4·5H2O") == {"Cu": 1.0, "S": 1.0, "O": 9.0, "H": 10.0}


def test_water_reference_matches_independent_expression() -> None:
    result = calculate_xray_sld("H2O", 0.997)
    molar_mass = 2 * 1.008 + 15.999
    electrons = 10.0
    electron_density = 0.997 * N_A / molar_mass * electrons / 1e24
    re_a = physical_constants["classical electron radius"][0] * 1e10
    expected = re_a * electron_density / 1e-6
    assert result.electron_density_e_a3 == pytest.approx(electron_density, rel=1e-12)
    assert result.sld_1e6_a2 == pytest.approx(expected, rel=1e-12)
    assert 9.3 < result.sld_1e6_a2 < 9.5


def test_silica_and_hydrocarbon_reference_ranges() -> None:
    silica = calculate_xray_sld("SiO2", 2.20)
    methane = calculate_xray_sld("CH4", 0.422)
    assert 18.6 < silica.sld_1e6_a2 < 19.1
    assert 4.3 < methane.sld_1e6_a2 < 4.6


def test_co2_and_vacuum_reference_behavior() -> None:
    co2 = calculate_xray_sld("CO2", 0.20)
    vacuum = calculate_xray_sld("CO2", 0.0)
    assert co2.electrons_per_formula == pytest.approx(22.0)
    assert co2.sld_1e6_a2 > 0
    assert vacuum.electron_density_e_a3 == 0.0
    assert vacuum.sld_1e6_a2 == 0.0


def test_formula_properties_and_constant_are_physical() -> None:
    molar_mass, electrons = formula_properties("C6H12O6")
    assert molar_mass == pytest.approx(180.156, rel=2e-4)
    assert electrons == 96.0
    assert CLASSICAL_ELECTRON_RADIUS_A == pytest.approx(2.8179403205e-5, rel=1e-12)


def test_saxs_record_and_direct_override_have_provenance() -> None:
    calculated = xray_sld_record("SiO2", 2.2, component="matrix")
    direct = direct_xray_sld_record(18.8, component="matrix")
    assert calculated.technique is ScatteringTechnique.SAXS
    assert direct.technique is ScatteringTechnique.SAXS
    assert "SiO2" in calculated.source
    assert direct.value_1e6_a2 == 18.8


def test_volume_mixture_uses_linear_electron_density_weighting() -> None:
    assert mixture_sld_1e6_a2([10.0, 20.0], [0.25, 0.75]) == pytest.approx(17.5)
    with pytest.raises(ValueError):
        mixture_sld_1e6_a2([10.0, 20.0], [0.2, 0.7])


def test_invalid_formula_and_density_are_rejected() -> None:
    with pytest.raises(ValueError):
        calculate_xray_sld("Xx2", 1.0)
    with pytest.raises(ValueError):
        calculate_xray_sld("H2O", -1.0)
    with pytest.raises(ValueError):
        parse_formula("Ca(OH2")

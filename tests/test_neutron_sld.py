from __future__ import annotations

import pytest

from gui.neutron_sld import (
    calculate_neutron_sld,
    coherent_scattering_length_fm,
    neutron_sld_record,
)
from gui.sas import ScatteringTechnique


def test_light_and_heavy_water_reference_slds() -> None:
    light = calculate_neutron_sld("H2O", 0.997)
    heavy = calculate_neutron_sld("D2O", 1.106)
    assert light.sld_1e6_a2 == pytest.approx(-0.55825, abs=5e-4)
    assert heavy.sld_1e6_a2 == pytest.approx(6.3671, abs=8e-4)
    assert heavy.sld_1e6_a2 > light.sld_1e6_a2


def test_quartz_neutron_sld_and_record_provenance() -> None:
    result = calculate_neutron_sld("SiO2", 2.65)
    assert result.sld_1e6_a2 == pytest.approx(4.1847, abs=8e-4)
    record = neutron_sld_record("SiO2", 2.65, component="quartz")
    assert record.technique is ScatteringTechnique.SANS
    assert record.component == "quartz"
    assert "Neutron coherent SLD" in record.source


def test_neutron_formula_scattering_length_supports_groups_and_fractional_counts() -> None:
    assert coherent_scattering_length_fm("CaCO3") == pytest.approx(4.70 + 6.646 + 3 * 5.803)
    value = calculate_neutron_sld("K0.65Al2(Al0.65Si3.35)O10(OH)2", 2.75)
    assert value.sld_1e6_a2 > 0


def test_neutron_sld_rejects_invalid_density_and_unsupported_element() -> None:
    with pytest.raises(ValueError, match="density"):
        calculate_neutron_sld("H2O", -1.0)
    with pytest.raises(ValueError, match="No neutron coherent scattering length"):
        calculate_neutron_sld("Og", 7.0)

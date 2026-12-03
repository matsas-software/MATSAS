from __future__ import annotations

import pytest

from gui.neutron_sld import calculate_neutron_sld
from gui.sld_mixture import (
    MASS_FRACTION,
    VOLUME_FRACTION,
    VOLUME_PERCENT,
    calculate_mixture_sld,
)
from gui.xray_sld import calculate_xray_sld


def test_volume_fraction_mixture_is_volume_weighted_for_both_probes() -> None:
    entries = [("Quartz", 2.65, 0.25), ("Calcite", 2.71, 0.75)]
    sax = calculate_mixture_sld(entries, basis=VOLUME_FRACTION, technique="SAXS")
    sans = calculate_mixture_sld(entries, basis=VOLUME_FRACTION, technique="SANS")
    x1 = calculate_xray_sld("SiO2", 2.65).sld_1e6_a2
    x2 = calculate_xray_sld("CaCO3", 2.71).sld_1e6_a2
    n1 = calculate_neutron_sld("SiO2", 2.65).sld_1e6_a2
    n2 = calculate_neutron_sld("CaCO3", 2.71).sld_1e6_a2
    assert sax.sld_1e6_a2 == pytest.approx(0.25 * x1 + 0.75 * x2)
    assert sans.sld_1e6_a2 == pytest.approx(0.25 * n1 + 0.75 * n2)
    assert sax.electron_density_e_a3 is not None


def test_mass_fraction_is_converted_to_volume_fraction_using_density() -> None:
    result = calculate_mixture_sld(
        [("Water", 0.997, 0.5), ("Heavy water", 1.106, 0.5)],
        basis=MASS_FRACTION,
        technique="SANS",
    )
    expected_water_phi = (0.5 / 0.997) / ((0.5 / 0.997) + (0.5 / 1.106))
    assert result.components[0].volume_fraction == pytest.approx(expected_water_phi)
    assert sum(item.volume_fraction for item in result.components) == pytest.approx(1.0)


def test_percentage_basis_and_validation() -> None:
    result = calculate_mixture_sld(
        [("Quartz", 2.65, 40.0), ("Calcite", 2.71, 60.0)],
        basis=VOLUME_PERCENT,
        technique="SAXS",
    )
    assert result.components[0].volume_fraction == pytest.approx(0.4)
    with pytest.raises(ValueError, match="sum"):
        calculate_mixture_sld(
            [("Quartz", 2.65, 40.0), ("Calcite", 2.71, 50.0)],
            basis=VOLUME_PERCENT,
            technique="SAXS",
        )
    with pytest.raises(ValueError, match="at least two"):
        calculate_mixture_sld(
            [("Quartz", 2.65, 1.0)], basis=VOLUME_FRACTION, technique="SAXS"
        )


def test_mixture_accepts_library_names_and_direct_formulae() -> None:
    result = calculate_mixture_sld(
        [("Quartz", 2.65, 0.5), ("CaMg(CO3)2", 2.85, 0.5)],
        basis=VOLUME_FRACTION,
        technique="SAXS",
    )
    assert result.components[0].material == "Quartz"
    assert result.components[1].formula == "CaMg(CO3)2"

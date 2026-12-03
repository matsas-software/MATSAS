from __future__ import annotations

import numpy as np
import pytest

from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.pt_fit import fit_pt_profiles, write_pt_reports
from gui.pt_media import (
    CUSTOM_GAS,
    FREE_GAS_ID,
    GAS_LAYER_ID,
    GASES,
    PROPERTY_SOURCE,
    PTParameters,
    co2_density_pr_g_cm3,
    co2_sld_1e6_a2,
    evaluate_properties,
    gas_density_pr_g_cm3,
    gas_sld_1e6_a2,
    pt_intensity,
    series_diagnostics,
    sorbed_thickness_nm,
    state_values,
)


def test_property_layer_low_pressure_limit_for_every_builtin_gas():
    t = 323.15
    p = 0.05
    for name, record in GASES.items():
        rho = gas_density_pr_g_cm3(name, p, t)
        ideal = p * 1e6 * record.molar_mass_g_mol * 1e-3 / (8.314462618 * t) / 1000
        assert rho == pytest.approx(ideal, rel=0.01), name
    assert co2_sld_1e6_a2(co2_density_pr_g_cm3(p, t)) > 0
    props = evaluate_properties(10, t, 0.03)
    assert props["source"] == PROPERTY_SOURCE and props[
        "density_sigma_g_cm3"
    ] == pytest.approx(props["gas_density_g_cm3"] * 0.03)
    with pytest.raises(ValueError):
        gas_density_pr_g_cm3("CO2", 150, t)
    with pytest.raises(ValueError):
        gas_density_pr_g_cm3(CUSTOM_GAS, 1, t)


def test_property_values_are_continuous_and_physically_ordered():
    pressures = np.array([0.1, 0.5, 1, 2, 5, 10, 15])
    for gas in ("CO2", "CH4", "N2"):
        rho = np.array([gas_density_pr_g_cm3(gas, float(p), 323.15) for p in pressures])
        assert np.all(np.diff(rho) > 0)
        assert np.all(np.isfinite(rho))
        assert rho[-1] > 10 * rho[0]


def test_subcritical_root_is_the_stable_phase():
    # CO2 at 280 K: saturation pressure is about 4.16 MPa, so 3 MPa is vapour and 5 MPa liquid.
    vapour = co2_density_pr_g_cm3(3.0, 280.0)
    liquid = co2_density_pr_g_cm3(5.0, 280.0)
    assert vapour < 0.12 < 0.7 < liquid


def test_sld_follows_gas_chemistry_and_probe():
    rho = 0.1
    assert gas_sld_1e6_a2("CH4", rho) < 0 < gas_sld_1e6_a2("CD4", rho)
    assert gas_sld_1e6_a2("CO2", rho, "SAXS") > gas_sld_1e6_a2("CO2", rho, "SANS")


def test_properties_table_values_take_precedence_over_the_equation_of_state():
    eos = evaluate_properties(5.0, 323.15, gas="CH4")
    by_density = evaluate_properties(5.0, 323.15, gas="CH4", density_override_g_cm3=0.05)
    by_sld = evaluate_properties(5.0, 323.15, gas=CUSTOM_GAS, sld_override_1e6_a2=1.23)
    assert eos["source"].startswith("CH4 Peng-Robinson")
    assert by_density["gas_density_g_cm3"] == 0.05
    assert by_density["gas_sld_1e6_a2"] == pytest.approx(gas_sld_1e6_a2("CH4", 0.05))
    assert by_sld["gas_sld_1e6_a2"] == 1.23 and by_sld["gas"] == CUSTOM_GAS
    with pytest.raises(ValueError):
        evaluate_properties(5.0, 323.15, gas=CUSTOM_GAS)


def test_sorption_layer_grows_with_pressure_and_reverses_on_desorption():
    p = PTParameters(gas="CH4", layer_capacity_nm=1.0, langmuir_pressure_mpa=2.0)
    pressures = [0.5, 1, 2, 4, 8, 4, 2, 0.5]
    t = [sorbed_thickness_nm(x, p) for x in pressures]
    assert t[:5] == sorted(t[:5]) and t[2] == pytest.approx(0.5)
    assert t[-1] == pytest.approx(t[0])  # reversible: desorption retraces adsorption
    q = np.geomspace(0.002, 0.3, 80)
    _y_lo, lo = pt_intensity(q, 0.5, 313.15, GAS_LAYER_ID, p)
    _y_hi, hi = pt_intensity(q, 8.0, 313.15, GAS_LAYER_ID, p)
    assert hi["sorbed_volume_fraction"] > lo["sorbed_volume_fraction"] > 0
    assert hi["sorbed_volume_fraction"] + hi["free_gas_fraction"] == pytest.approx(p.pore_fraction)
    assert hi["excess_sorbed_mass_g_cm3"] > 0
    assert "liquid_sld_1e6_a2" not in hi
    diag = series_diagnostics(pressures[:5], [0.1, 0.2, 0.3, 0.4, 0.5], increasing=True)
    assert diag["monotonic_with_pressure"]


def test_sorption_reductions():
    q = np.geomspace(0.002, 0.3, 80)
    base = PTParameters(gas="CO2", layer_capacity_nm=0.0, matrix_scale_cm1=0.0)
    y, d = pt_intensity(q, 3.0, 323.15, GAS_LAYER_ID, base)
    # No adsorbed layer: plain gas-filled pores, contrast (gas - matrix).
    from gui.pt_media import sphere_population

    gas = float(d["property_state"]["gas_sld_1e6_a2"])
    expected, _r, _w = sphere_population(
        q, base.pore_radius_nm, base.pore_cv, base.pore_fraction, gas - base.matrix_sld_1e6_a2
    )
    np.testing.assert_allclose(y - base.background_cm1, expected, rtol=1e-12)
    empty = PTParameters(**{**base.__dict__, "pore_fraction": 0.0})
    y0, d0 = pt_intensity(q, 3.0, 323.15, GAS_LAYER_ID, empty)
    np.testing.assert_allclose(y0, d0["matrix_intensity_cm1"] + empty.background_cm1)


def test_exsolution_disappearance_and_dissolution():
    q = np.geomspace(0.001, 0.4, 150)
    base = PTParameters(gas="CO2", onset_mpa=2.4, gas_fraction_slope=0.04, matrix_scale_cm1=0.03)
    yhi, dhi = pt_intensity(q, 3.0, 323.15, FREE_GAS_ID, base)
    assert dhi["free_gas_fraction"] == 0 and not dhi["exsolution_active"]
    np.testing.assert_allclose(yhi, dhi["matrix_intensity_cm1"] + base.background_cm1)
    _ylo, dlo = pt_intensity(q, 1.5, 323.15, FREE_GAS_ID, base)
    assert dlo["free_gas_fraction"] > 0 and dlo["exsolution_active"]


def test_pressure_series_state_trends_and_hysteresis_diagnostic():
    p = PTParameters(onset_mpa=2.4, gas_fraction_slope=0.03, radius_onset_nm=8, radius_slope_nm_mpa=5)
    press = [4, 3, 2.4, 2, 1.5, 0.8]
    vals = [state_values(x, p) for x in press]
    fr = [x["gas_fraction"] for x in vals]
    assert fr[0] == 0 and fr[-1] > fr[-2] > fr[-3]
    assert vals[-1]["bubble_median_nm"] > vals[-2]["bubble_median_nm"]
    diag = series_diagnostics(press, fr)
    assert diag["monotonic_with_pressure"]
    hd = series_diagnostics([3, 2, 1, 2, 3], [0, 0.02, 0.06, 0.04, 0.01])
    assert hd["path_reversals"] == 1


def _series(model_id, truth, pressures, temperature_c=40, seed=101):
    rng = np.random.default_rng(seed)
    q = np.geomspace(0.0015, 0.35, 160)
    profiles = []
    for j, pres in enumerate(pressures):
        y, _ = pt_intensity(q, pres, temperature_c + 273.15, model_id, truth)
        di = np.maximum(0.008 * y, 2e-4)
        profiles.append(
            SANSProfile(
                f"p{j}", q, y + rng.normal(0, di), di, q * 0.002,
                pressure_mpa=pres, temperature_c=temperature_c,
            )
        )
    return profiles


def test_synthetic_exsolution_recovery_with_di_dq(tmp_path):
    truth = PTParameters(
        gas="CO2", onset_mpa=2.5, gas_fraction_slope=0.028, radius_onset_nm=7.5,
        radius_slope_nm_mpa=3.2, radius_cv=0.16, liquid_sld_1e6_a2=6,
        matrix_sld_1e6_a2=4.17, matrix_scale_cm1=0.015, matrix_corr_nm=22,
        background_cm1=0.001, density_relative_uncertainty=0.015,
    )
    profiles = _series(FREE_GAS_ID, truth, (3.2, 2.6, 2.2, 1.7, 1.1, 0.6), temperature_c=50)
    initial = {**truth.__dict__, "onset_mpa": 2.35, "gas_fraction_slope": 0.024,
               "radius_onset_nm": 7.0, "radius_slope_nm_mpa": 2.8}
    out = fit_pt_profiles(
        profiles, PDSPPreprocessingSettings(background_enabled=False), FREE_GAS_ID,
        "Exsolution", initial,
        PDSPFitSettings(max_iterations=1800, use_d_q=True, robust_loss="linear"),
    )
    fit = out[0].results["fitted_series_parameters"]
    assert fit["onset_mpa"] == pytest.approx(truth.onset_mpa, abs=0.18)
    assert fit["radius_onset_nm"] == pytest.approx(truth.radius_onset_nm, rel=0.12)
    assert all(a.settings["evaluated_property_state"]["source"] == PROPERTY_SOURCE for a in out)
    files = write_pt_reports(profiles[-1], tmp_path)
    assert len(files) == 4 and "Property source" in files[0].read_text()


def test_synthetic_sorption_recovery_for_methane(tmp_path):
    truth = PTParameters(
        gas="CH4", pore_radius_nm=6.0, pore_cv=0.25, pore_fraction=0.06,
        layer_capacity_nm=0.9, langmuir_pressure_mpa=2.5, matrix_sld_1e6_a2=3.5,
        matrix_scale_cm1=0.01, background_cm1=0.002,
    )
    profiles = _series(GAS_LAYER_ID, truth, (0.5, 1.5, 3.0, 6.0, 10.0, 15.0))
    initial = {**truth.__dict__, "layer_capacity_nm": 0.6, "langmuir_pressure_mpa": 4.0,
               "pore_radius_nm": 5.0, "pore_fraction": 0.05}
    out = fit_pt_profiles(
        profiles, PDSPPreprocessingSettings(background_enabled=False), GAS_LAYER_ID,
        "Sorption", initial,
        PDSPFitSettings(max_iterations=1800, use_d_q=True, robust_loss="linear"),
    )
    fit = out[0].results["fitted_series_parameters"]
    assert fit["gas"] == "CH4"
    assert fit["pore_radius_nm"] == pytest.approx(truth.pore_radius_nm, rel=0.1)
    assert fit["layer_capacity_nm"] == pytest.approx(truth.layer_capacity_nm, rel=0.3)
    assert out[-1].results["sorbed_layer_thickness_nm"] > out[0].results["sorbed_layer_thickness_nm"]
    assert out[0].results["series_diagnostics"]["monotonic_with_pressure"]
    assert "liquid_sld_1e6_a2" not in out[0].results
    text = write_pt_reports(profiles[-1], tmp_path)[0].read_text()
    assert "Gas: CH4" in text and "Sorbed-layer thickness" in text and "CO2" not in text


def test_properties_table_supplies_per_state_gas_values():
    truth = PTParameters(gas="CH4", layer_capacity_nm=0.8, langmuir_pressure_mpa=3.0)
    profiles = _series(GAS_LAYER_ID, truth, (1.0, 4.0))
    profiles[0].density2_g_cm3 = 0.0065  # free-gas density from the Properties table
    profiles[1].sld3_1e6_a2 = -1.2  # sorbed-phase SLD from the Properties table
    out = fit_pt_profiles(
        profiles, PDSPPreprocessingSettings(background_enabled=False), GAS_LAYER_ID,
        "Sorption", {**truth.__dict__},
        PDSPFitSettings(max_iterations=50, use_d_q=False, robust_loss="linear"),
    )
    assert out[0].results["gas_density_g_cm3"] == 0.0065
    assert out[0].results["gas_property_source"] == "Properties-table gas density"
    assert out[1].results["sorbed_sld_1e6_a2"] == -1.2


def test_property_arrays_are_stored_not_late_bound():
    q = np.geomspace(0.002, 0.2, 50)
    _y, d = pt_intensity(q, 1.2, 323.15, FREE_GAS_ID, PTParameters())
    saved = dict(d["property_state"])
    assert saved["gas_density_g_cm3"] > 0 and saved["temperature_k"] == 323.15


def test_property_grid_matches_independent_molar_volume_inversion():
    from scipy.optimize import brentq

    r = 8.314462618
    tc = 304.1282
    pc = 7.3773e6
    omega = 0.22394
    mw = 0.0440095
    kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
    b = 0.07780 * r * tc / pc

    def reference_density(pressure_mpa: float, temperature_k: float) -> float:
        pressure_pa = pressure_mpa * 1e6
        alpha = (1 + kappa * (1 - np.sqrt(temperature_k / tc))) ** 2
        a = 0.45724 * r**2 * tc**2 / pc * alpha

        def pressure_residual(volume_m3_mol: float) -> float:
            denominator = volume_m3_mol * (volume_m3_mol + b) + b * (volume_m3_mol - b)
            calculated = r * temperature_k / (volume_m3_mol - b) - a / denominator
            return calculated - pressure_pa

        lower = b * (1 + 1e-10)
        upper = max(200 * r * temperature_k / pressure_pa, b * 1e6)
        volume = brentq(pressure_residual, lower, upper, xtol=1e-14, rtol=1e-13, maxiter=500)
        return mw / volume / 1000.0

    # Supercritical temperatures have a single root, so the inversion is unambiguous.
    for temperature_k in (305.0, 323.15, 350.0, 373.15):
        for pressure_mpa in (0.05, 0.2, 1.0, 5.0, 10.0, 20.0):
            expected = reference_density(pressure_mpa, temperature_k)
            actual = co2_density_pr_g_cm3(pressure_mpa, temperature_k)
            assert actual == pytest.approx(expected, rel=2e-9, abs=1e-12)


def test_pt_intensity_accepts_saxs_probe_without_changing_geometry_state():
    q = np.geomspace(0.002, 0.2, 80)
    params = PTParameters()
    y_sans, d_sans = pt_intensity(q, 1.2, 323.15, FREE_GAS_ID, params, "SANS")
    y_saxs, d_saxs = pt_intensity(q, 1.2, 323.15, FREE_GAS_ID, params, "SAXS")
    assert d_sans["bubble_median_nm"] == d_saxs["bubble_median_nm"]
    assert d_sans["free_gas_fraction"] == d_saxs["free_gas_fraction"]
    assert d_sans["property_state"]["scattering_technique"] == "SANS"
    assert d_saxs["property_state"]["scattering_technique"] == "SAXS"
    assert np.max(np.abs(y_sans - y_saxs)) > 0

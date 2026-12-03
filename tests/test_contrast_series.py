from __future__ import annotations

import numpy as np
import pytest

from gui.contrast_series import validate_contrast_series
from gui.models import SASProfile
from gui.multicomponent_fit import fit_contrast_profiles
from gui.multicomponent_media import ComponentState, JOINT_CONTRAST_ID, dab_component_intensity
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings


def _profile(name: str, technique: str, *, pressure: float | None = None, energy: float | None = None, formula: str | None = None) -> SASProfile:
    q = np.geomspace(0.002, 0.35, 80)
    return SASProfile(
        name=name,
        q=q,
        intensity=np.ones_like(q),
        d_intensity=np.full_like(q, 0.01),
        d_q=np.full_like(q, 0.0001),
        technique=technique,
        intensity_scale="Relative",
        pressure_mpa=pressure,
        xray_energy_kev=energy,
        contrast_metadata=({"formula": formula} if formula else {}),
    )


def test_sans_and_saxs_series_are_validated_without_mixing() -> None:
    sans = [_profile("n1", "SANS", pressure=1), _profile("n2", "SANS", pressure=2)]
    out = validate_contrast_series(sans, [(4, 6, 0), (4, 5, -0.4)])
    assert out.technique.value == "SANS"
    assert out.varying_quantity == "pressure_mpa"
    mixed = [sans[0], _profile("x", "SAXS", pressure=2, energy=12)]
    with pytest.raises(ValueError, match="cannot mix"):
        validate_contrast_series(mixed)


def test_conventional_saxs_energy_series_warns_when_energy_varies_away_from_edges() -> None:
    profiles = [
        _profile("x1", "SAXS", energy=10.0, formula="SiO2"),
        _profile("x2", "SAXS", energy=11.0, formula="SiO2"),
    ]
    out = validate_contrast_series(profiles, [(9, 7, 0), (9.1, 7, 0)])
    assert out.technique.value == "SAXS"
    assert any("energy varies" in item for item in out.warnings)


def test_energy_near_absorption_edge_is_blocked_from_scalar_saxs() -> None:
    profiles = [
        _profile("fe1", "SAXS", energy=7.10, formula="Fe2O3"),
        _profile("fe2", "SAXS", energy=7.20, formula="Fe2O3"),
    ]
    with pytest.raises(ValueError, match="anomalous-scattering"):
        validate_contrast_series(profiles, [(20, 8, 0), (21, 8, 0)])


def test_pressure_dependent_saxs_series_records_probe_and_axis() -> None:
    profiles = [_profile("p1", "SAXS", pressure=5, energy=12), _profile("p2", "SAXS", pressure=10, energy=12)]
    out = validate_contrast_series(profiles, [(10, 8, 2), (10.5, 8, 2)])
    record = out.as_record()
    assert record["technique"] == "SAXS"
    assert record["varying_quantity"] == "pressure_mpa"
    assert record["values"] == [5, 10]


def test_joint_fit_reproducibility_for_probe_aware_contrast_series() -> None:
    q = np.geomspace(0.002, 0.35, 90)
    slds = [(4.0, 6.0, 0.0), (4.0, 5.2, -0.3)]
    profiles = []
    for i, row in enumerate(slds):
        state = ComponentState(0.7, 0.1, 8.0, 1.0, 0.001 * i, 0.0)
        y, _ = dab_component_intensity(q, state, row)
        profiles.append(SASProfile(
            f"s{i}", q, y, np.maximum(y * 0.01, 1e-4), q * 0.001,
            technique="SAXS", intensity_scale="Relative", pressure_mpa=5.0 + 5.0 * i,
            xray_energy_kev=12.0,
        ))
    initial = {
        "solid_fraction": 0.7, "third_fraction": 0.1, "correlation_length_nm": 7.5,
        "calibration_scale": 1.0, "background_cm1": 0.0,
        "sld_uncertainty_1e6_a2": 0.0, "sld_triplets": [list(x) for x in slds],
    }
    kwargs = dict(
        profiles=profiles,
        preprocessing=PDSPPreprocessingSettings(background_enabled=False),
        model_id=JOINT_CONTRAST_ID,
        model_name="Joint contrast",
        initial=initial,
        fit_settings=PDSPFitSettings(max_iterations=500, use_d_q=False, robust_loss="linear"),
    )
    first = fit_contrast_profiles(**kwargs)
    second = fit_contrast_profiles(**kwargs)
    assert first[0].results["scattering_technique"] == "SAXS"
    assert first[0].results["contrast_series_parameter"] == "pressure_mpa"
    assert first[0].results["shared_correlation_length_nm"] == pytest.approx(second[0].results["shared_correlation_length_nm"], rel=1e-12)


def test_single_dataset_compatibility_is_retained() -> None:
    profile = _profile("one", "SANS")
    out = validate_contrast_series([profile], [(4, 6, 0)])
    assert out.dataset_count == 1
    assert out.varying_quantity == "single_contrast_state"
    assert any("single contrast state" in item.lower() for item in out.warnings)

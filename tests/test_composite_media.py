from __future__ import annotations

import numpy as np
import pytest

from gui.aggregate_fractal import MassFractalParameters, mass_fractal_intensity
from gui.composite_fit import fit_composite_profiles, write_composite_reports
from gui.composite_media import (
    DAB_KIND,
    FREE_GAS_KIND,
    INTERACTION_KIND,
    LAMELLA_KIND,
    MASS_KIND,
    SORBED_LAYER_KIND,
    SPHERE_KIND,
    TEMPLATE_GAS_LAYER_MATRIX,
    TEMPLATE_MATRIX_FRACTURE,
    TEMPLATE_PORE_AGGREGATE,
    TEMPLATE_PORE_BANDS,
    ComponentSpec,
    CompositionGraph,
    ParameterLink,
    composition_intensity,
    composition_warnings,
    graph_from_kinds,
    graph_with_scales,
    resolve_links,
    template_graph,
)
from gui.interaction_media import (
    HARD_SPHERE_ID,
    InteractionParameters,
    coupled_intensity,
)
from gui.layered_media import LAMELLA_ID, LayeredParameters, layered_intensity
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.pt_media import shell_population, sphere_population
from gui.random_media import (
    DAB_MODEL_ID,
    RELATIVE_MODE,
    RandomMediumParameters,
    random_medium_intensity,
)
from gui.shape_models import sphere_form_factor


def test_required_templates_are_bounded_and_deterministically_ordered():
    for name in (
        TEMPLATE_MATRIX_FRACTURE,
        TEMPLATE_PORE_BANDS,
        TEMPLATE_PORE_AGGREGATE,
        TEMPLATE_GAS_LAYER_MATRIX,
    ):
        graph = template_graph(name)
        assert 1 <= len(graph.components) <= 5
        assert [item.component_id for item in graph.components] == [
            f"c{i:02d}" for i in range(1, len(graph.components) + 1)
        ]
        q = np.geomspace(0.002, 0.25, 80)
        total, details = composition_intensity(q, graph)
        assert np.all(np.isfinite(total))
        assert details["component_order"] == [
            item.component_id for item in graph.components
        ]


def test_single_component_reductions_match_sealed_kernels():
    q = np.geomspace(0.003, 0.25, 100)

    graph = graph_from_kinds((SPHERE_KIND,))
    y = composition_intensity(q, graph)[0]
    expected = sphere_form_factor(q, np.array([20.0]))[:, 0]
    np.testing.assert_allclose(y, expected, rtol=2e-14, atol=1e-14)

    graph = graph_from_kinds((DAB_KIND,))
    y = composition_intensity(q, graph)[0]
    expected = random_medium_intensity(
        DAB_MODEL_ID, q, RandomMediumParameters(45.0, 1.0, 0.0), RELATIVE_MODE
    )
    np.testing.assert_allclose(y, expected, rtol=2e-14, atol=1e-14)

    graph = graph_from_kinds((MASS_KIND,))
    y = composition_intensity(q, graph)[0]
    expected = mass_fractal_intensity(
        q, MassFractalParameters(2.2, 2.0, 55.0, 1.0, 0.0)
    )
    np.testing.assert_allclose(y, expected, rtol=2e-14, atol=1e-14)

    graph = graph_from_kinds((LAMELLA_KIND,))
    y = composition_intensity(q, graph)[0]
    expected = layered_intensity(
        q,
        LAMELLA_ID,
        LayeredParameters(3.0, 12.0, 1, 0.0, 0.05, 2.0, 0.0, 1.0, 0.0, 0.0),
    )[0]
    np.testing.assert_allclose(y, expected, rtol=2e-14, atol=1e-14)

    graph = graph_from_kinds((INTERACTION_KIND,))
    y = composition_intensity(q, graph)[0]
    expected = coupled_intensity(
        q,
        HARD_SPHERE_ID,
        InteractionParameters(
            radius_nm=10.0, volume_fraction=0.12, scale_cm1=1.0, background_cm1=0.0
        ),
    )[0]
    np.testing.assert_allclose(y, expected, rtol=2e-14, atol=1e-14)

    graph = graph_from_kinds((FREE_GAS_KIND,))
    item = graph.components[0]
    y = composition_intensity(q, graph)[0]
    expected = sphere_population(
        q,
        item.parameters["radius_nm"],
        item.parameters["radius_cv"],
        item.parameters["free_gas_fraction"],
        item.parameters["contrast_1e6_a2"],
    )[0]
    np.testing.assert_allclose(y, expected, rtol=2e-14, atol=1e-14)

    graph = graph_from_kinds((SORBED_LAYER_KIND,))
    item = graph.components[0]
    y = composition_intensity(q, graph)[0]
    expected = shell_population(
        q,
        item.parameters["wall_radius_nm"],
        item.parameters["layer_thickness_nm"],
        item.parameters["layer_cv"],
        item.parameters["sorbed_fraction"],
        item.parameters["shell_sld_1e6_a2"],
        item.parameters["matrix_sld_1e6_a2"],
    )[0]
    np.testing.assert_allclose(y, expected, rtol=2e-14, atol=1e-14)


def test_named_links_require_unit_compatibility_and_fraction_closure():
    graph = graph_from_kinds((SPHERE_KIND, MASS_KIND))
    graph = CompositionGraph(
        graph.components,
        (ParameterLink("c01", "radius_nm", "c02", "primary_unit_nm", 0.5, 0.0),),
        0.0,
        "linked",
    )
    linked = resolve_links(graph)
    assert linked.components[1].parameters["primary_unit_nm"] == pytest.approx(
        linked.components[0].parameters["radius_nm"] * 0.5
    )
    composition_intensity(np.geomspace(0.003, 0.2, 40), linked)
    bad = CompositionGraph(
        graph.components,
        (ParameterLink("c01", "radius_nm", "c02", "mass_dimension"),),
        0.0,
        "bad",
    )
    with pytest.raises(ValueError):
        resolve_links(bad)
    gas = template_graph(TEMPLATE_GAS_LAYER_MATRIX)
    items = list(gas.components)
    items[0] = ComponentSpec(
        "c01", FREE_GAS_KIND, 1.0, {**items[0].parameters, "free_gas_fraction": 0.8}
    )
    items[1] = ComponentSpec(
        "c02", SORBED_LAYER_KIND, 1.0, {**items[1].parameters, "sorbed_fraction": 0.4}
    )
    with pytest.raises(ValueError):
        composition_intensity(
            np.geomspace(0.003, 0.2, 40),
            CompositionGraph(tuple(items), (), 0.0, gas.template_name),
        )


def test_redundancy_and_label_switching_are_reported():
    graph = graph_from_kinds((SPHERE_KIND, SPHERE_KIND))
    first = graph.components[0]
    second = ComponentSpec("c02", SPHERE_KIND, 1.0, dict(first.parameters))
    warnings = composition_warnings(CompositionGraph((first, second)))
    assert any("duplicate" in item.lower() for item in warnings)
    assert any("label switching" in item.lower() for item in warnings)


def test_synthetic_multiband_scale_recovery_with_dq_and_diagnostics(tmp_path):
    rng = np.random.default_rng(412)
    q = np.geomspace(0.002, 0.32, 220)
    base = template_graph(TEMPLATE_PORE_BANDS, 0.004)
    truth = graph_with_scales(base, np.array([1.2, 0.55, 0.25]), 0.004)
    y, _ = composition_intensity(q, truth)
    di = np.maximum(0.006 * y, 3e-4)
    profile = SANSProfile("composite", q, y + rng.normal(0.0, di), di, q * 0.0015)
    out = fit_composite_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        "Bounded Composite Builder",
        (SPHERE_KIND, SPHERE_KIND, SPHERE_KIND),
        TEMPLATE_PORE_BANDS,
        0.0,
        PDSPFitSettings(use_d_q=True),
    )[0]
    recovered = out.results["fitted_component_scales"]
    assert recovered["c01"] == pytest.approx(1.2, rel=0.08)
    assert recovered["c02"] == pytest.approx(0.55, rel=0.12)
    assert recovered["c03"] == pytest.approx(0.25, rel=0.18)
    assert out.background_cm1 == pytest.approx(0.004, abs=0.002)
    assert out.statistics["aicc"] < np.inf and out.statistics["bic"] < np.inf
    assert set(out.statistics["component_removal_delta_chi_square"]) == {
        "c01",
        "c02",
        "c03",
    }
    assert len(out.statistics["simple_to_complex_progression"]) == 3
    assert len(out.statistics["profile_scale_scores"]["c01"]) == 9
    assert out.statistics["d_q_used"]
    files = write_composite_reports(profile, tmp_path)
    assert len(files) == 3 and "Component-removal" in files[0].read_text()

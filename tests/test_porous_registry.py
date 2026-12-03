from gui.porous_registry import (
    PORES_AND_PARTICLES,
    RESERVED_FAMILY_IDS,
    family_display_names,
    migrate_family_state,
    model_display_names,
    resolve_model,
)
from gui.shape_models import LEGACY_CLASSIC_SPHERE, MODEL_OPTIONS


def test_registry_preserves_qualified_model_order():
    assert family_display_names() == (PORES_AND_PARTICLES,)
    assert model_display_names(PORES_AND_PARTICLES) == MODEL_OPTIONS


def test_registry_records_are_unique_and_complete():
    records = [resolve_model(PORES_AND_PARTICLES, name) for name in MODEL_OPTIONS]
    assert len({x.model_id for x in records}) == 6
    assert all(
        x.settings_schema
        and x.result_schema
        and x.validity_domain
        and x.provenance
        and x.units
        for x in records
    )
    assert len(set(RESERVED_FAMILY_IDS)) == len(RESERVED_FAMILY_IDS)


def test_legacy_selection_migrates_without_reinterpretation():
    state = migrate_family_state({"model_name": LEGACY_CLASSIC_SPHERE})
    assert state["family_name"] == PORES_AND_PARTICLES
    assert state["model_name"] == MODEL_OPTIONS[1]

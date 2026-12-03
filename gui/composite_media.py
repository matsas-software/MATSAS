from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace

import numpy as np

from .aggregate_fractal import MassFractalParameters, mass_fractal_intensity
from .interaction_media import HARD_SPHERE_ID, InteractionParameters, coupled_intensity
from .layered_media import LAMELLA_ID, LayeredParameters, layered_intensity
from .pt_media import shell_population, sphere_population
from .random_media import (
    DAB_MODEL_ID,
    RELATIVE_MODE,
    RandomMediumParameters,
    random_medium_intensity,
)
from .shape_models import sphere_form_factor

COMPOSITE_ID = "bounded_composition"
COMPOSITE_DISPLAY = "Bounded Composite Builder"

SPHERE_KIND = "sphere_pore"
DAB_KIND = "random_dab"
MASS_KIND = "mass_fractal"
LAMELLA_KIND = "lamellar_fracture"
INTERACTION_KIND = "interaction_sphere"
FREE_GAS_KIND = "free_gas"
SORBED_LAYER_KIND = "sorbed_layer"
ALLOWED_KINDS = (
    SPHERE_KIND,
    DAB_KIND,
    MASS_KIND,
    LAMELLA_KIND,
    INTERACTION_KIND,
    FREE_GAS_KIND,
    SORBED_LAYER_KIND,
)
MAX_COMPONENTS = 5
MAX_FREE_SCALES = 5

TEMPLATE_MATRIX_FRACTURE = "Matrix + fracture"
TEMPLATE_PORE_BANDS = "Micropore + mesopore + macropore"
TEMPLATE_PORE_AGGREGATE = "Pore + mineral aggregate"
TEMPLATE_GAS_LAYER_MATRIX = "Free gas + sorbed layer + matrix"
TEMPLATE_OPTIONS = (
    TEMPLATE_MATRIX_FRACTURE,
    TEMPLATE_PORE_BANDS,
    TEMPLATE_PORE_AGGREGATE,
    TEMPLATE_GAS_LAYER_MATRIX,
)

PARAMETER_UNITS = {
    "radius_nm": "nm",
    "correlation_length_nm": "nm",
    "primary_unit_nm": "nm",
    "thickness_nm": "nm",
    "gap_nm": "nm",
    "wall_radius_nm": "nm",
    "layer_thickness_nm": "nm",
    "volume_fraction": "1",
    "free_gas_fraction": "1",
    "sorbed_fraction": "1",
    "contrast_1e6_a2": "1e-6 A^-2",
    "shell_sld_1e6_a2": "1e-6 A^-2",
    "matrix_sld_1e6_a2": "1e-6 A^-2",
}


@dataclass(frozen=True)
class ComponentSpec:
    component_id: str
    kind: str
    scale: float = 1.0
    parameters: Mapping[str, float] = field(default_factory=dict)


@dataclass(frozen=True)
class ParameterLink:
    source_id: str
    source_name: str
    target_id: str
    target_name: str
    scale: float = 1.0
    offset: float = 0.0


@dataclass(frozen=True)
class CompositionGraph:
    components: tuple[ComponentSpec, ...]
    links: tuple[ParameterLink, ...] = ()
    background_cm1: float = 0.0
    template_name: str = "Custom bounded composition"


def _default_parameters(kind: str, ordinal: int = 0) -> dict[str, float]:
    if kind == SPHERE_KIND:
        return {"radius_nm": (2.0, 15.0, 80.0)[min(ordinal, 2)]}
    if kind == DAB_KIND:
        return {"correlation_length_nm": 45.0}
    if kind == MASS_KIND:
        return {
            "mass_dimension": 2.2,
            "primary_unit_nm": 2.0,
            "correlation_length_nm": 55.0,
        }
    if kind == LAMELLA_KIND:
        return {"thickness_nm": 3.0, "gap_nm": 12.0, "contrast_1e6_a2": 2.0}
    if kind == INTERACTION_KIND:
        return {"radius_nm": 10.0, "volume_fraction": 0.12}
    if kind == FREE_GAS_KIND:
        return {
            "radius_nm": 12.0,
            "radius_cv": 0.18,
            "free_gas_fraction": 0.04,
            "contrast_1e6_a2": -5.0,
        }
    if kind == SORBED_LAYER_KIND:
        return {
            "wall_radius_nm": 30.0,
            "layer_thickness_nm": 1.5,
            "layer_cv": 0.15,
            "sorbed_fraction": 0.02,
            "shell_sld_1e6_a2": 3.0,
            "matrix_sld_1e6_a2": 4.17,
        }
    raise ValueError(f"Unsupported component kind: {kind}")


def graph_from_kinds(
    kinds: tuple[str, ...],
    background_cm1: float = 0.0,
    template_name: str = "Custom bounded composition",
) -> CompositionGraph:
    if not kinds or len(kinds) > MAX_COMPONENTS:
        raise ValueError(f"A composition requires 1-{MAX_COMPONENTS} components.")
    counts: dict[str, int] = {}
    items = []
    for index, kind in enumerate(kinds, start=1):
        if kind not in ALLOWED_KINDS:
            raise ValueError(f"Unsupported component kind: {kind}")
        ordinal = counts.get(kind, 0)
        counts[kind] = ordinal + 1
        items.append(
            ComponentSpec(
                f"c{index:02d}", kind, 1.0, _default_parameters(kind, ordinal)
            )
        )
    return CompositionGraph(tuple(items), (), float(background_cm1), template_name)


def template_graph(name: str, background_cm1: float = 0.0) -> CompositionGraph:
    if name == TEMPLATE_MATRIX_FRACTURE:
        return graph_from_kinds((DAB_KIND, LAMELLA_KIND), background_cm1, name)
    if name == TEMPLATE_PORE_BANDS:
        return graph_from_kinds(
            (SPHERE_KIND, SPHERE_KIND, SPHERE_KIND), background_cm1, name
        )
    if name == TEMPLATE_PORE_AGGREGATE:
        return graph_from_kinds((SPHERE_KIND, MASS_KIND), background_cm1, name)
    if name == TEMPLATE_GAS_LAYER_MATRIX:
        return graph_from_kinds(
            (FREE_GAS_KIND, SORBED_LAYER_KIND, DAB_KIND), background_cm1, name
        )
    raise ValueError(f"Unknown composition template: {name}")


def _component_map(graph: CompositionGraph) -> dict[str, ComponentSpec]:
    ids = [item.component_id for item in graph.components]
    expected = [f"c{i:02d}" for i in range(1, len(ids) + 1)]
    if ids != expected or len(set(ids)) != len(ids):
        raise ValueError(
            "Component IDs must be unique, deterministic, and consecutively ordered."
        )
    if len(ids) > MAX_COMPONENTS:
        raise ValueError("Composition exceeds the qualified component limit.")
    if not np.isfinite(graph.background_cm1):
        raise ValueError("Global background must be finite.")
    return {item.component_id: item for item in graph.components}


def resolve_links(graph: CompositionGraph) -> CompositionGraph:
    mapping = _component_map(graph)
    parameters = {key: dict(value.parameters) for key, value in mapping.items()}
    for link in graph.links:
        if link.source_id not in mapping or link.target_id not in mapping:
            raise ValueError("A parameter link references an unknown component.")
        if (
            link.source_name not in parameters[link.source_id]
            or link.target_name not in parameters[link.target_id]
        ):
            raise ValueError("A parameter link references an unknown parameter.")
        source_unit = PARAMETER_UNITS.get(link.source_name)
        target_unit = PARAMETER_UNITS.get(link.target_name)
        if source_unit is None or target_unit is None or source_unit != target_unit:
            raise ValueError("Linked parameters must have explicitly compatible units.")
        parameters[link.target_id][link.target_name] = float(link.scale) * float(
            parameters[link.source_id][link.source_name]
        ) + float(link.offset)
    components = tuple(
        replace(item, parameters=parameters[item.component_id])
        for item in graph.components
    )
    return replace(graph, components=components)


def _component_curve(q: np.ndarray, item: ComponentSpec) -> np.ndarray:
    p = item.parameters
    if item.kind == SPHERE_KIND:
        radius = float(p["radius_nm"])
        if radius <= 0:
            raise ValueError("Sphere radius must be positive.")
        base = sphere_form_factor(q, np.array([radius * 10.0]))[:, 0]
    elif item.kind == DAB_KIND:
        pars = RandomMediumParameters(float(p["correlation_length_nm"]), 1.0, 0.0)
        base = random_medium_intensity(DAB_MODEL_ID, q, pars, RELATIVE_MODE)
    elif item.kind == MASS_KIND:
        pars = MassFractalParameters(
            float(p["mass_dimension"]),
            float(p["primary_unit_nm"]),
            float(p["correlation_length_nm"]),
            1.0,
            0.0,
        )
        base = mass_fractal_intensity(q, pars)
    elif item.kind == LAMELLA_KIND:
        pars = LayeredParameters(
            float(p["thickness_nm"]),
            float(p.get("gap_nm", 0.0)),
            1,
            0.0,
            0.05,
            float(p.get("contrast_1e6_a2", 2.0)),
            0.0,
            1.0,
            0.0,
            0.0,
        )
        base = layered_intensity(q, LAMELLA_ID, pars)[0]
    elif item.kind == INTERACTION_KIND:
        pars = InteractionParameters(
            radius_nm=float(p["radius_nm"]),
            volume_fraction=float(p["volume_fraction"]),
            scale_cm1=1.0,
            background_cm1=0.0,
        )
        base = coupled_intensity(q, HARD_SPHERE_ID, pars)[0]
    elif item.kind == FREE_GAS_KIND:
        base = sphere_population(
            q,
            float(p["radius_nm"]),
            float(p.get("radius_cv", 0.0)),
            float(p["free_gas_fraction"]),
            float(p["contrast_1e6_a2"]),
        )[0]
    elif item.kind == SORBED_LAYER_KIND:
        base = shell_population(
            q,
            float(p["wall_radius_nm"]),
            float(p["layer_thickness_nm"]),
            float(p.get("layer_cv", 0.0)),
            float(p["sorbed_fraction"]),
            float(p["shell_sld_1e6_a2"]),
            float(p["matrix_sld_1e6_a2"]),
        )[0]
    else:
        raise ValueError(f"Unsupported component kind: {item.kind}")
    return float(item.scale) * np.asarray(base, dtype=float)


def composition_intensity(
    q_a_inv: np.ndarray, graph: CompositionGraph
) -> tuple[np.ndarray, dict[str, object]]:
    q = np.asarray(q_a_inv, dtype=float)
    if q.ndim != 1 or np.any(~np.isfinite(q)) or np.any(q <= 0):
        raise ValueError("Composite evaluation requires finite, one-dimensional Q > 0.")
    graph = resolve_links(graph)
    if len(graph.components) > MAX_FREE_SCALES:
        raise ValueError("Composition exceeds the qualified free-scale limit.")
    contributions: dict[str, np.ndarray] = {}
    total = np.full_like(q, graph.background_cm1, dtype=float)
    fraction_sum = 0.0
    for item in graph.components:
        if (
            item.kind not in ALLOWED_KINDS
            or item.scale < 0
            or not np.isfinite(item.scale)
        ):
            raise ValueError("Component kind or scale is outside the qualified domain.")
        curve = _component_curve(q, item)
        if np.any(~np.isfinite(curve)):
            raise ValueError("A component produced non-finite intensity.")
        contributions[item.component_id] = curve
        total += curve
        for key in ("volume_fraction", "free_gas_fraction", "sorbed_fraction"):
            if key in item.parameters:
                fraction_sum += float(item.parameters[key])
    if fraction_sum > 1.0 + 1e-12:
        raise ValueError("Declared component fractions exceed unity.")
    warnings = composition_warnings(graph)
    return total, {
        "component_intensity": contributions,
        "component_order": [item.component_id for item in graph.components],
        "component_kinds": [item.kind for item in graph.components],
        "fraction_sum": fraction_sum,
        "fraction_closure_ok": fraction_sum <= 1.0 + 1e-12,
        "links": [link.__dict__ for link in graph.links],
        "template_name": graph.template_name,
        "warnings": warnings,
    }


def characteristic_scale_nm(item: ComponentSpec) -> float | None:
    for key in (
        "radius_nm",
        "correlation_length_nm",
        "primary_unit_nm",
        "thickness_nm",
        "wall_radius_nm",
    ):
        if key in item.parameters:
            return float(item.parameters[key])
    return None


def composition_warnings(graph: CompositionGraph) -> list[str]:
    resolved = resolve_links(graph)
    warnings: list[str] = []
    for i, left in enumerate(resolved.components):
        for right in resolved.components[i + 1 :]:
            if left.kind != right.kind:
                continue
            ls = characteristic_scale_nm(left)
            rs = characteristic_scale_nm(right)
            if (
                ls is not None
                and rs is not None
                and abs(ls - rs) / max(ls, rs, 1e-12) < 0.08
            ):
                warnings.append(
                    f"{left.component_id} and {right.component_id} have nearly aliased structural scales; label switching or redundant components are plausible."
                )
            if left.parameters == right.parameters:
                warnings.append(
                    f"{left.component_id} and {right.component_id} are duplicate component definitions and are not separately identifiable."
                )
    if len(resolved.components) >= 4:
        warnings.append(
            "High component count requires component-removal and information-criterion support before physical interpretation."
        )
    return warnings


def graph_with_scales(
    graph: CompositionGraph, scales: np.ndarray, background_cm1: float
) -> CompositionGraph:
    values = np.asarray(scales, dtype=float)
    if (
        values.shape != (len(graph.components),)
        or np.any(values < 0)
        or np.any(~np.isfinite(values))
    ):
        raise ValueError("Component scales are invalid.")
    components = tuple(
        replace(item, scale=float(values[i])) for i, item in enumerate(graph.components)
    )
    return replace(graph, components=components, background_cm1=float(background_cm1))

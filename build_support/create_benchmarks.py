from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from gui.aggregate_fractal import MassFractalParameters, mass_fractal_intensity
from gui.composite_media import (
    TEMPLATE_PORE_BANDS,
    composition_intensity,
    graph_with_scales,
    template_graph,
)
from gui.core_shell_media import (
    CORE_SHELL_SPHERE_ID,
    TOTAL_SIZE_MODE,
    CoreShellParameters,
    core_shell_intensity,
)
from gui.hierarchical_media import TeubnerStreyParameters, teubner_strey_intensity
from gui.interaction_media import (
    HARD_SPHERE_ID,
    InteractionParameters,
    coupled_intensity,
)
from gui.layered_media import FINITE_STACK_ID, LayeredParameters, layered_intensity
from gui.multicomponent_media import ComponentState, dab_component_intensity
from gui.pt_media import FREE_GAS_ID, GAS_LAYER_ID, PTParameters, pt_intensity
from gui.random_media import (
    DAB_MODEL_ID,
    RELATIVE_MODE,
    RandomMediumParameters,
    random_medium_intensity,
)
from gui.realspace_media import forward_pr, sphere_pair_distribution
from gui.shape_models import sphere_form_factor

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "benchmarks"


def profiles():
    return [
        (
            "Pores and Particles",
            "PDSP sphere representative",
            lambda q: sphere_form_factor(q, np.array([100.0]))[:, 0],
        ),
        (
            "Random Two-Phase Media",
            "DAB representative",
            lambda q: random_medium_intensity(
                DAB_MODEL_ID, q, RandomMediumParameters(18.0, 1.0, 0.002), RELATIVE_MODE
            ),
        ),
        (
            "Fractal Interfaces and Aggregates",
            "Mass-fractal representative",
            lambda q: mass_fractal_intensity(
                q, MassFractalParameters(2.25, 2.0, 70.0, 1.0, 0.002)
            ),
        ),
        (
            "Hierarchical and Bicontinuous Media",
            "Teubner-Strey representative",
            lambda q: teubner_strey_intensity(
                q, TeubnerStreyParameters(32.0, 9.0, 1.0, 0.002)
            ),
        ),
        (
            "Core-Shell, Coatings, and Adsorbed Layers",
            "Core-shell sphere representative",
            lambda q: core_shell_intensity(
                q,
                CORE_SHELL_SPHERE_ID,
                CoreShellParameters(12.0, 2.0, 4.0, 2.0, 6.0, 0.08, 0.002, 0.06),
                TOTAL_SIZE_MODE,
            )[0],
        ),
        (
            "Layered, Slit-Pore, and Clay Structures",
            "Finite stack representative",
            lambda q: layered_intensity(
                q,
                FINITE_STACK_ID,
                LayeredParameters(
                    3.0, 6.0, 9, 0.025, 0.05, 4.0, 6.0, 0.08, 0.002, 0.03
                ),
            )[0],
        ),
        (
            "Pore Spatial Correlations and Interactions",
            "Hard-sphere interaction representative",
            lambda q: coupled_intensity(
                q,
                HARD_SPHERE_ID,
                InteractionParameters(
                    radius_nm=9.0,
                    volume_fraction=0.16,
                    scale_cm1=1.0,
                    background_cm1=0.002,
                ),
            )[0],
        ),
        (
            "Multiphase and Contrast-Variation Media",
            "Reference-assisted correlation representative",
            lambda q: dab_component_intensity(
                q, ComponentState(0.68, 0.12, 14.0, 1.0, 0.002, 0.0), (4.17, 6.0, 0.4)
            )[0],
        ),
        (
            "P-T Exsolution/Dissolution Systems",
            "Free-gas exsolution/dissolution representative",
            lambda q: pt_intensity(
                q,
                1.2,
                323.15,
                FREE_GAS_ID,
                PTParameters(
                    onset_mpa=2.4,
                    gas_fraction_slope=0.03,
                    radius_onset_nm=8.0,
                    radius_slope_nm_mpa=4.0,
                    matrix_scale_cm1=0.015,
                    background_cm1=0.002,
                ),
            )[0],
        ),
        (
            "Composite and Multicontinuum Media",
            "Three pore-band representative",
            lambda q: composition_intensity(
                q,
                graph_with_scales(
                    template_graph(TEMPLATE_PORE_BANDS),
                    np.array([1.0, 0.45, 0.2]),
                    0.002,
                ),
            )[0],
        ),
        (
            "Real-Space Porous-Media Analysis",
            "Finite-object transform representative",
            lambda q: forward_pr(
                q,
                np.linspace(0.0, 20.0, 1600),
                sphere_pair_distribution(10.0, np.linspace(0.0, 20.0, 1600)),
            ),
        ),
        # Appended last so the earlier cases keep their noise realisations.
        (
            "P-T Sorption Systems",
            "Free-gas plus sorbed-layer representative",
            lambda q: pt_intensity(
                q,
                6.0,
                323.15,
                GAS_LAYER_ID,
                PTParameters(
                    gas="CO2",
                    pore_radius_nm=10.0,
                    pore_cv=0.3,
                    pore_fraction=0.05,
                    layer_capacity_nm=0.8,
                    langmuir_pressure_mpa=3.0,
                    matrix_scale_cm1=0.015,
                    background_cm1=0.002,
                ),
            )[0],
        ),
    ]


def main() -> None:
    rng = np.random.default_rng(20260815)
    arrays = {}
    inventory = []
    for index, (family, model, function) in enumerate(profiles(), start=1):
        for suffix, q, relative_noise, note in (
            (
                "r",
                np.geomspace(0.0012, 0.38, 180),
                0.012,
                "recoverable broad-Q synthetic benchmark",
            ),
            (
                "u",
                np.geomspace(0.035, 0.12, 52),
                0.12,
                "intentionally underidentified restricted-Q benchmark",
            ),
        ):
            prefix = f"b{index:03d}{suffix}"
            truth = np.asarray(function(q), dtype=float)
            floor = max(float(np.nanmax(np.abs(truth))) * 2e-4, 1e-8)
            di = np.maximum(relative_noise * np.abs(truth), floor)
            measured = truth + rng.normal(0.0, di)
            dq = q * (0.0015 if suffix == "r" else 0.004)
            arrays[f"{prefix}_q"] = q
            arrays[f"{prefix}_i"] = measured
            arrays[f"{prefix}_di"] = di
            arrays[f"{prefix}_dq"] = dq
            arrays[f"{prefix}_truth"] = truth
            inventory.append(
                {
                    "id": prefix,
                    "family": family,
                    "model": model,
                    "disposition": (
                        "recoverable" if suffix == "r" else "underidentified"
                    ),
                    "note": note,
                    "array_prefix": prefix,
                }
            )
    np.savez_compressed(OUT / "porous_media_benchmarks.npz", **arrays)
    (OUT / "benchmark_inventory.json").write_text(
        json.dumps({"version": "R2026.3.16", "cases": inventory}, indent=2) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()

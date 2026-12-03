from __future__ import annotations

from collections.abc import Mapping

from .sas import ScatteringTechnique
from dataclasses import dataclass

from .aggregate_fractal import (
    COMBINED_FRACTAL_DISPLAY,
    COMBINED_FRACTAL_ID,
    MASS_FRACTAL_DISPLAY,
    MASS_FRACTAL_ID,
)
from .composite_media import COMPOSITE_DISPLAY, COMPOSITE_ID
from .core_shell_media import (
    CORE_SHELL_CYLINDER_DISPLAY,
    CORE_SHELL_CYLINDER_ID,
    CORE_SHELL_SPHERE_DISPLAY,
    CORE_SHELL_SPHERE_ID,
    CORE_SHELL_SPHEROID_DISPLAY,
    CORE_SHELL_SPHEROID_ID,
)
from .fractal_media import (
    DIFFUSE_INTERFACE_DISPLAY,
    DIFFUSE_INTERFACE_ID,
    SURFACE_FRACTAL_DISPLAY,
    SURFACE_FRACTAL_ID,
)
from .hierarchical_media import (
    BROAD_PEAK_DISPLAY,
    BROAD_PEAK_ID,
    TEUBNER_STREY_DISPLAY,
    TEUBNER_STREY_ID,
    UNIFIED_DISPLAY,
    UNIFIED_ID,
)
from .interaction_media import (
    HARD_SPHERE_DISPLAY,
    HARD_SPHERE_ID,
    SCREENED_CHARGE_DISPLAY,
    SCREENED_CHARGE_ID,
    SQUARE_WELL_DISPLAY,
    SQUARE_WELL_ID,
    STICKY_SPHERE_DISPLAY,
    STICKY_SPHERE_ID,
)
from .layered_media import (
    CAILLE_DISPLAY,
    CAILLE_ID,
    FINITE_STACK_DISPLAY,
    FINITE_STACK_ID,
    LAMELLA_DISPLAY,
    LAMELLA_ID,
    PARACRYSTAL_DISPLAY,
    PARACRYSTAL_ID,
)
from .multicomponent_media import (
    JOINT_CONTRAST_DISPLAY,
    JOINT_CONTRAST_ID,
    REFERENCE_COMPONENT_DISPLAY,
    REFERENCE_COMPONENT_ID,
)
from .pt_media import (
    FREE_GAS_DISPLAY,
    FREE_GAS_ID,
    GAS_LAYER_DISPLAY,
    GAS_LAYER_ID,
)
from .random_media import (
    DAB_DISPLAY,
    DAB_MODEL_ID,
    GAUSSIAN_DISPLAY,
    GAUSSIAN_MODEL_ID,
)
from .realspace_media import (
    CORRELATION_DISPLAY,
    CORRELATION_ID,
    FINITE_IFT_DISPLAY,
    FINITE_IFT_ID,
)
from .shape_models import (
    ANALYTICAL_SPHERE,
    CLASSIC_SPHERE,
    CYLINDER,
    SHALE_PORE,
    SPHEROID,
    TRIAXIAL,
)

REGISTRY_VERSION = 12
PORES_AND_PARTICLES_ID = "pores_and_particles"
PORES_AND_PARTICLES = "Pores and Particles"
RANDOM_MEDIA_ID = "random_correlation_media"
RANDOM_MEDIA = "Random Two-Phase Media"
FRACTAL_INTERFACES_ID = "fractal_interfaces_and_aggregates"
FRACTAL_INTERFACES = "Fractal Interfaces and Aggregates"
HIERARCHICAL_BICONTINUOUS_ID = "hierarchical_and_bicontinuous_media"
HIERARCHICAL_BICONTINUOUS = "Hierarchical and Bicontinuous Media"
CORE_SHELL_LAYERS_ID = "core_shell_coatings_adsorbed_layers"
CORE_SHELL_LAYERS = "Core-Shell, Coatings, and Adsorbed Layers"
LAYERED_CLAY_ID = "layered_slit_pore_clay_structures"
LAYERED_CLAY = "Layered, Slit-Pore, and Clay Structures"
INTERACTIONS_ID = "pore_spatial_correlations_interactions"
INTERACTIONS = "Pore Spatial Correlations and Interactions"
CONTRAST_MEDIA_ID = "multicomponent_contrast_variation_media"
CONTRAST_MEDIA = "Multiphase and Contrast-Variation Media"
PT_SORPTION_ID = "pt_sorption_systems"
PT_SORPTION = "P-T Sorption Systems"
PT_EXSOLUTION_ID = "pt_exsolution_dissolution_systems"
PT_EXSOLUTION = "P-T Exsolution/Dissolution Systems"
PT_FAMILIES = (PT_SORPTION, PT_EXSOLUTION)
# R2026.1 and earlier combined both systems in one family; kept for project migration only.
LEGACY_PT_SYSTEMS_ID = "pt_sorption_exsolution_systems"
LEGACY_PT_SYSTEMS = "P-T Sorption and Exsolution Systems"
COMPOSITE_MEDIA_ID = "composite_multicontinuum_media"
COMPOSITE_MEDIA = "Composite and Multicontinuum Media"
REALSPACE_MEDIA_ID = "real_space_porous_media_analysis"
REALSPACE_MEDIA = "Real-Space Porous-Media Analysis"

RESERVED_FAMILY_IDS = (
    RANDOM_MEDIA_ID,
    "fractal_interfaces_and_aggregates",
    "hierarchical_and_bicontinuous_media",
    "core_shell_coatings_adsorbed_layers",
    "layered_slit_pore_clay_structures",
    "pore_spatial_correlations_interactions",
    "multicomponent_contrast_variation_media",
    "pt_sorption_systems",
    "pt_exsolution_dissolution_systems",
    "composite_multicontinuum_media",
    "real_space_porous_media_analysis",
)


@dataclass(frozen=True)
class FamilyRecord:
    family_id: str
    display_name: str
    order: int
    provenance: str


@dataclass(frozen=True)
class ModelRecord:
    family_id: str
    model_id: str
    display_name: str
    order: int
    settings_schema: tuple[str, ...]
    result_schema: tuple[str, ...]
    validity_domain: str
    provenance: str
    migration_aliases: tuple[str, ...]
    compatibility_flags: tuple[str, ...]
    units: Mapping[str, str]
    engine: str
    supported_techniques: tuple[str, ...] = ("SANS", "SAXS")


_FAMILIES = (
    FamilyRecord(
        PORES_AND_PARTICLES_ID,
        PORES_AND_PARTICLES,
        10,
        "Qualified finite homogeneous pore and inclusion population models.",
    ),
    FamilyRecord(
        RANDOM_MEDIA_ID,
        RANDOM_MEDIA,
        20,
        "Statistically homogeneous porous media described by two-point correlation functions.",
    ),
    FamilyRecord(
        FRACTAL_INTERFACES_ID,
        FRACTAL_INTERFACES,
        30,
        "Finite-domain rough and diffuse pore-solid interface models.",
    ),
    FamilyRecord(
        HIERARCHICAL_BICONTINUOUS_ID,
        HIERARCHICAL_BICONTINUOUS,
        40,
        "Ordered multilevel and bicontinuous correlation-peak descriptions.",
    ),
    FamilyRecord(
        CORE_SHELL_LAYERS_ID,
        CORE_SHELL_LAYERS,
        50,
        "Core-shell pores/inclusions, coatings, alteration rims, and adsorbed layers.",
    ),
    FamilyRecord(
        LAYERED_CLAY_ID,
        LAYERED_CLAY,
        60,
        "Finite sheets, slit-pore stacks, paracrystalline disorder, and validity-restricted Caille fluctuations.",
    ),
    FamilyRecord(
        INTERACTIONS_ID,
        INTERACTIONS,
        70,
        "Explicit form-factor times structure-factor coupling for spatially correlated pores, inclusions, droplets, bubbles, and particles.",
    ),
    FamilyRecord(
        CONTRAST_MEDIA_ID,
        CONTRAST_MEDIA,
        80,
        "Reference-assisted three-component invariants and globally linked contrast-series correlation analysis.",
    ),
    FamilyRecord(
        PT_SORPTION_ID,
        PT_SORPTION,
        90,
        "Pressure-temperature dependent sorbed layers on pore walls together with free gas and matrix scattering.",
    ),
    FamilyRecord(
        PT_EXSOLUTION_ID,
        PT_EXSOLUTION,
        95,
        "Pressure-temperature dependent exsolution/dissolution of a gas phase from or into a pore liquid (free-gas populations).",
    ),
    FamilyRecord(
        COMPOSITE_MEDIA_ID,
        COMPOSITE_MEDIA,
        100,
        "Bounded typed combinations of qualified porous-media components with explicit links and identifiability safeguards.",
    ),
    FamilyRecord(
        REALSPACE_MEDIA_ID,
        REALSPACE_MEDIA,
        110,
        "Assumption-aware finite-object indirect transforms and statistically isotropic correlation analysis.",
    ),
)

_MODEL_DISPLAY_ORDER = (
    ANALYTICAL_SPHERE,
    CLASSIC_SPHERE,
    SPHEROID,
    CYLINDER,
    TRIAXIAL,
    SHALE_PORE,
)
_MODEL_IDS = {
    ANALYTICAL_SPHERE: "ra_pdsp",
    CLASSIC_SPHERE: "pdsp",
    SPHEROID: "polydisperse_spheroid",
    CYLINDER: "polydisperse_cylinder",
    TRIAXIAL: "polydisperse_triaxial_ellipsoid",
    SHALE_PORE: "finite_shale_pore",
}
_MODEL_PROVENANCE = {
    ANALYTICAL_SPHERE: "Qualified analytical polydisperse spherical population kernel.",
    CLASSIC_SPHERE: "Qualified bin-centre polydisperse spherical population kernel.",
    SPHEROID: "Qualified randomly oriented polydisperse spheroid form factor.",
    CYLINDER: "Qualified randomly oriented polydisperse cylinder form factor.",
    TRIAXIAL: "Qualified randomly oriented polydisperse triaxial ellipsoid form factor.",
    SHALE_PORE: "Qualified finite rectangular-prism porous-media form factor.",
}
_MODEL_ALIASES = {
    ANALYTICAL_SPHERE: ("Rezaeyan Analytical PDSP — Sphere",),
    CLASSIC_SPHERE: ("Classic PDSP — Sphere",),
    SPHEROID: (),
    CYLINDER: (),
    TRIAXIAL: (),
    SHALE_PORE: (),
}
_COMMON_SETTINGS = (
    "size_min_nm",
    "size_max_nm",
    "distribution_bins",
    "basis_functions",
    "smoothness",
    "initial_distribution_exponent",
    "resolution_iterations",
    "porosity_warning",
    "distribution_basis",
)
_COMMON_RESULTS = (
    "fitted_intensity",
    "weighted_residuals",
    "number_distribution",
    "area_distribution",
    "volume_distribution",
    "cumulative_distribution",
    "fit_statistics",
    "uncertainty",
)
_MODELS = tuple(
    ModelRecord(
        PORES_AND_PARTICLES_ID,
        _MODEL_IDS[name],
        name,
        (i + 1) * 10,
        _COMMON_SETTINGS,
        _COMMON_RESULTS,
        "Positive finite Q and size; geometry-specific bounds are enforced by the sealed kernel.",
        _MODEL_PROVENANCE[name],
        _MODEL_ALIASES[name],
        ("finite_geometry", "dual_size_basis", "interaction_ready"),
        {"q": "A^-1", "size": "nm", "intensity": "cm^-1"},
        "pdsp",
    )
    for i, name in enumerate(_MODEL_DISPLAY_ORDER)
) + (
    ModelRecord(
        RANDOM_MEDIA_ID,
        DAB_MODEL_ID,
        DAB_DISPLAY,
        10,
        (
            "normalization_mode",
            "correlation_length_nm",
            "amplitude_cm1",
            "background_cm1",
            "volume_fraction",
            "contrast_1e6_a2",
        ),
        (
            "fitted_intensity",
            "weighted_residuals",
            "correlation_function",
            "fit_statistics",
            "uncertainty",
        ),
        "Positive finite correlation length; 0 <= volume fraction <= 1 in absolute mode.",
        "Debye-Anderson-Brumberger exponential correlation transform in three dimensions.",
        (),
        ("random_medium", "correlation_function"),
        {"q": "A^-1", "correlation_length": "nm", "intensity": "cm^-1"},
        "random_correlation",
    ),
    ModelRecord(
        RANDOM_MEDIA_ID,
        GAUSSIAN_MODEL_ID,
        GAUSSIAN_DISPLAY,
        20,
        (
            "normalization_mode",
            "correlation_length_nm",
            "amplitude_cm1",
            "background_cm1",
            "volume_fraction",
            "contrast_1e6_a2",
        ),
        (
            "fitted_intensity",
            "weighted_residuals",
            "correlation_function",
            "fit_statistics",
            "uncertainty",
        ),
        "Positive finite correlation length; 0 <= volume fraction <= 1 in absolute mode.",
        "Gaussian two-point correlation with analytical three-dimensional Fourier transform.",
        (),
        ("random_medium", "correlation_function"),
        {"q": "A^-1", "correlation_length": "nm", "intensity": "cm^-1"},
        "random_correlation",
    ),
    ModelRecord(
        FRACTAL_INTERFACES_ID,
        SURFACE_FRACTAL_ID,
        SURFACE_FRACTAL_DISPLAY,
        10,
        (
            "surface_dimension",
            "lower_cutoff_nm",
            "upper_cutoff_nm",
            "amplitude_cm1",
            "background_cm1",
        ),
        ("fitted_intensity", "local_log_slope", "fit_statistics", "uncertainty"),
        "2 <= surface dimension <= 3 and 0 < lower cutoff < upper cutoff.",
        "Finite correlation-length surface-fractal form with explicit lower roughness cutoff.",
        (),
        ("fractal_interface", "finite_domain"),
        {"q": "A^-1", "length": "nm", "intensity": "cm^-1"},
        "interface_model",
    ),
    ModelRecord(
        FRACTAL_INTERFACES_ID,
        DIFFUSE_INTERFACE_ID,
        DIFFUSE_INTERFACE_DISPLAY,
        20,
        ("domain_scale_nm", "interface_width_nm", "amplitude_cm1", "background_cm1"),
        ("fitted_intensity", "local_log_slope", "fit_statistics", "uncertainty"),
        "Positive finite domain scale and non-negative interface width.",
        "Finite-domain Porod form with Gaussian diffuse-interface damping.",
        (),
        ("diffuse_interface", "finite_domain"),
        {"q": "A^-1", "length": "nm", "intensity": "cm^-1"},
        "interface_model",
    ),
    ModelRecord(
        FRACTAL_INTERFACES_ID,
        MASS_FRACTAL_ID,
        MASS_FRACTAL_DISPLAY,
        30,
        (
            "mass_dimension",
            "primary_unit_nm",
            "correlation_length_nm",
            "amplitude_cm1",
            "background_cm1",
        ),
        ("fitted_intensity", "local_log_slope", "fit_statistics", "uncertainty"),
        "1 < mass dimension < 3 and 0 < primary unit < correlation length.",
        "Mildner finite-correlation mass-fractal formulation with spherical primary unit.",
        (),
        ("mass_fractal", "finite_correlation"),
        {"q": "A^-1", "length": "nm", "intensity": "cm^-1"},
        "aggregate_fractal",
    ),
    ModelRecord(
        FRACTAL_INTERFACES_ID,
        COMBINED_FRACTAL_ID,
        COMBINED_FRACTAL_DISPLAY,
        40,
        (
            "mass_dimension",
            "surface_dimension",
            "primary_unit_rg_nm",
            "aggregate_rg_nm",
            "amplitude_cm1",
            "background_cm1",
        ),
        (
            "fitted_intensity",
            "component_intensity",
            "local_log_slope",
            "fit_statistics",
            "uncertainty",
        ),
        "1 < Dm < 3, 2 <= Ds < 3, Dm + Ds < 6, and ordered structural scales.",
        "Modified Ornstein-Zernike combined mass-surface fractal formulation.",
        (),
        ("mass_fractal", "surface_fractal", "finite_correlation"),
        {"q": "A^-1", "length": "nm", "intensity": "cm^-1"},
        "aggregate_fractal",
    ),
    ModelRecord(
        HIERARCHICAL_BICONTINUOUS_ID,
        UNIFIED_ID,
        UNIFIED_DISPLAY,
        10,
        ("level_count", "ordered_levels", "background_cm1"),
        (
            "fitted_intensity",
            "component_intensity",
            "crossovers",
            "fit_statistics",
            "uncertainty",
        ),
        "One to three strictly ordered levels with 1 <= power <= 4 and non-negative level scales.",
        "Beaucage multilevel unified exponential/power-law expression with deterministic level indexing.",
        (),
        ("hierarchical", "multilevel"),
        {"q": "A^-1", "rg": "nm", "intensity": "cm^-1"},
        "hierarchical",
    ),
    ModelRecord(
        HIERARCHICAL_BICONTINUOUS_ID,
        TEUBNER_STREY_ID,
        TEUBNER_STREY_DISPLAY,
        20,
        ("periodicity_nm", "correlation_length_nm", "amplitude_cm1", "background_cm1"),
        ("fitted_intensity", "peak_metrics", "fit_statistics", "uncertainty"),
        "Positive periodicity/correlation length in the c1 < 0 peak domain.",
        "Teubner-Strey bicontinuous model parameterized by periodicity and correlation length.",
        (),
        ("bicontinuous", "correlation_peak"),
        {"q": "A^-1", "length": "nm", "intensity": "cm^-1"},
        "hierarchical",
    ),
    ModelRecord(
        HIERARCHICAL_BICONTINUOUS_ID,
        BROAD_PEAK_ID,
        BROAD_PEAK_DISPLAY,
        30,
        (
            "peak_q_a_inv",
            "correlation_length_nm",
            "peak_scale_cm1",
            "porod_scale",
            "background_cm1",
        ),
        ("fitted_intensity", "peak_metrics", "fit_statistics", "uncertainty"),
        "Positive peak position and correlation length; non-negative peak and Porod scales.",
        "Validity-restricted SasView broad-peak correlation model with Lorentzian peak and fixed Q^-4 tail.",
        (),
        ("correlation_peak", "empirical"),
        {"q": "A^-1", "length": "nm", "intensity": "cm^-1"},
        "hierarchical",
    ),
    ModelRecord(
        CORE_SHELL_LAYERS_ID,
        CORE_SHELL_SPHERE_ID,
        CORE_SHELL_SPHERE_DISPLAY,
        10,
        (
            "distribution_mode",
            "core_radius_nm",
            "shell_thickness_nm",
            "core_sld_1e6_a2",
            "shell_sld_1e6_a2",
            "matrix_sld_1e6_a2",
            "distribution_width",
            "scale",
            "background_cm1",
        ),
        (
            "fitted_intensity",
            "size_or_thickness_distribution",
            "core_shell_dimensions",
            "contrast_diagnostics",
            "fit_statistics",
            "uncertainty",
        ),
        "Positive core radius, non-negative shell thickness, 0 <= width <= 0.5 and non-negative outer-particle volume fraction.",
        "Guinier-Fournet core-shell sphere amplitude as implemented and independently validated by SasView/NIST.",
        (),
        ("core_shell", "finite_geometry", "interaction_ready"),
        {"q": "A^-1", "length": "nm", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "core_shell",
    ),
    ModelRecord(
        CORE_SHELL_LAYERS_ID,
        CORE_SHELL_SPHEROID_ID,
        CORE_SHELL_SPHEROID_DISPLAY,
        20,
        (
            "distribution_mode",
            "core_radius_nm",
            "shell_thickness_nm",
            "aspect_ratio",
            "shell_polar_ratio",
            "core_sld_1e6_a2",
            "shell_sld_1e6_a2",
            "matrix_sld_1e6_a2",
            "distribution_width",
            "scale",
            "background_cm1",
        ),
        (
            "fitted_intensity",
            "size_or_thickness_distribution",
            "core_shell_dimensions",
            "contrast_diagnostics",
            "fit_statistics",
            "uncertainty",
        ),
        "Positive equatorial core radius, shell thickness and ratios with deterministic random-orientation averaging.",
        "Kotlarchyk-Chen style core-shell spheroid/ellipsoid amplitude with deterministic orientation quadrature.",
        (),
        ("core_shell", "finite_geometry", "orientation_average", "interaction_ready"),
        {"q": "A^-1", "length": "nm", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "core_shell",
    ),
    ModelRecord(
        CORE_SHELL_LAYERS_ID,
        CORE_SHELL_CYLINDER_ID,
        CORE_SHELL_CYLINDER_DISPLAY,
        30,
        (
            "distribution_mode",
            "core_radius_nm",
            "shell_thickness_nm",
            "cylinder_length_ratio",
            "core_sld_1e6_a2",
            "shell_sld_1e6_a2",
            "matrix_sld_1e6_a2",
            "distribution_width",
            "scale",
            "background_cm1",
        ),
        (
            "fitted_intensity",
            "size_or_thickness_distribution",
            "core_shell_dimensions",
            "contrast_diagnostics",
            "fit_statistics",
            "uncertainty",
        ),
        "Positive core radius, length ratio and shell thickness with shell end caps and deterministic random-orientation averaging.",
        "Published core-shell cylinder amplitude with sleeve plus end-cap shell and deterministic orientation quadrature.",
        (),
        ("core_shell", "finite_geometry", "orientation_average", "interaction_ready"),
        {"q": "A^-1", "length": "nm", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "core_shell",
    ),
    ModelRecord(
        LAYERED_CLAY_ID,
        LAMELLA_ID,
        LAMELLA_DISPLAY,
        10,
        (
            "thickness_nm",
            "thickness_width",
            "layer_sld_1e6_a2",
            "gap_sld_1e6_a2",
            "scale",
            "background_cm1",
        ),
        ("fitted_intensity", "thickness_distribution", "fit_statistics", "uncertainty"),
        "Strictly positive Q and layer thickness; infinite in-plane random-sheet normalization.",
        "Nallet/Laversanne/Roux lamellar sheet form used by SasView, with deterministic thickness polydispersity.",
        (),
        ("layered", "infinite_sheet"),
        {"q": "A^-1", "length": "nm", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "layered",
    ),
    ModelRecord(
        LAYERED_CLAY_ID,
        FINITE_STACK_ID,
        FINITE_STACK_DISPLAY,
        20,
        (
            "thickness_nm",
            "gap_nm",
            "n_layers",
            "disorder",
            "layer_sld_1e6_a2",
            "gap_sld_1e6_a2",
            "scale",
            "background_cm1",
        ),
        (
            "fitted_intensity",
            "structure_factor",
            "peak_metrics",
            "fit_statistics",
            "uncertainty",
        ),
        "Positive wall thickness, non-negative gap, 1-500 layers and bounded Gaussian stack disorder.",
        "Finite lamellar/slit-pore stack using the exact finite pair-correlation sum.",
        (),
        ("layered", "finite_stack", "series_link"),
        {"q": "A^-1", "length": "nm", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "layered",
    ),
    ModelRecord(
        LAYERED_CLAY_ID,
        PARACRYSTAL_ID,
        PARACRYSTAL_DISPLAY,
        30,
        (
            "thickness_nm",
            "gap_nm",
            "n_layers",
            "disorder",
            "layer_sld_1e6_a2",
            "gap_sld_1e6_a2",
            "scale",
            "background_cm1",
        ),
        (
            "fitted_intensity",
            "structure_factor",
            "peak_metrics",
            "fit_statistics",
            "uncertainty",
        ),
        "Finite stack with relative spacing disorder in [0,0.5].",
        "Finite Gaussian-spacing paracrystal pair-correlation expression equivalent to the Bergstrom finite-stack construction.",
        (),
        ("layered", "paracrystal", "series_link"),
        {"q": "A^-1", "length": "nm", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "layered",
    ),
    ModelRecord(
        LAYERED_CLAY_ID,
        CAILLE_ID,
        CAILLE_DISPLAY,
        40,
        (
            "thickness_nm",
            "gap_nm",
            "n_layers",
            "caille_parameter",
            "layer_sld_1e6_a2",
            "gap_sld_1e6_a2",
            "scale",
            "background_cm1",
        ),
        (
            "fitted_intensity",
            "structure_factor",
            "peak_metrics",
            "fit_statistics",
            "uncertainty",
        ),
        "Finite stack with 0 <= Caille parameter <= 0.8.",
        "Nallet/Berghausen Caille structure factor with explicit finite layer count and validity restriction.",
        (),
        ("layered", "caille", "series_link"),
        {"q": "A^-1", "length": "nm", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "layered",
    ),
    ModelRecord(
        INTERACTIONS_ID,
        HARD_SPHERE_ID,
        HARD_SPHERE_DISPLAY,
        10,
        ("effective_radius_nm", "volume_fraction", "scale_cm1", "background_cm1"),
        (
            "form_factor",
            "structure_factor",
            "total_intensity",
            "interaction_statistics",
            "uncertainty",
        ),
        "0 <= volume fraction < 0.60 and positive effective radius.",
        "Percus-Yevick hard-sphere structure factor using the independently published SasView/sasmodels implementation.",
        (),
        ("structure_factor", "interaction", "sealed_form_factor"),
        {"q": "A^-1", "radius": "nm", "intensity": "cm^-1"},
        "interaction",
    ),
    ModelRecord(
        INTERACTIONS_ID,
        STICKY_SPHERE_ID,
        STICKY_SPHERE_DISPLAY,
        20,
        (
            "effective_radius_nm",
            "volume_fraction",
            "stickiness",
            "perturbation",
            "scale_cm1",
            "background_cm1",
        ),
        (
            "form_factor",
            "structure_factor",
            "total_intensity",
            "interaction_statistics",
            "uncertainty",
        ),
        "Positive stickiness, 0.01 <= perturbation <= 0.10, and physical Baxter branch.",
        "Sticky-hard-sphere structure factor using the published Menon/SasView quadratic branch implementation.",
        (),
        ("structure_factor", "interaction", "sealed_form_factor"),
        {"q": "A^-1", "radius": "nm", "intensity": "cm^-1"},
        "interaction",
    ),
    ModelRecord(
        INTERACTIONS_ID,
        SQUARE_WELL_ID,
        SQUARE_WELL_DISPLAY,
        30,
        (
            "effective_radius_nm",
            "volume_fraction",
            "well_depth_kbt",
            "well_width_ratio",
            "scale_cm1",
            "background_cm1",
        ),
        (
            "form_factor",
            "structure_factor",
            "total_intensity",
            "interaction_statistics",
            "uncertainty",
        ),
        "0 < volume fraction < 0.08, 0 <= well depth < 1.5 kBT, and 1 < width ratio <= 1.5.",
        "Low-density square-well structure factor using the published SasView/sasmodels expression.",
        (),
        ("structure_factor", "interaction", "sealed_form_factor"),
        {"q": "A^-1", "radius": "nm", "intensity": "cm^-1"},
        "interaction",
    ),
    ModelRecord(
        INTERACTIONS_ID,
        SCREENED_CHARGE_ID,
        SCREENED_CHARGE_DISPLAY,
        40,
        (
            "effective_radius_nm",
            "volume_fraction",
            "charge_e",
            "screening_length_nm",
            "temperature_k",
            "dielectric_relative",
            "scale_cm1",
            "background_cm1",
        ),
        (
            "form_factor",
            "structure_factor",
            "total_intensity",
            "interaction_statistics",
            "uncertainty",
        ),
        "Positive screening length and dielectric constant; bounded dimensionless screening ratio.",
        "Hard-sphere reference plus analytical Yukawa screened-charge random-phase correction; explicitly distinct from Hayter-MSA.",
        (),
        ("structure_factor", "interaction", "sealed_form_factor"),
        {"q": "A^-1", "radius": "nm", "temperature": "K", "intensity": "cm^-1"},
        "interaction",
    ),
    ModelRecord(
        CONTRAST_MEDIA_ID,
        REFERENCE_COMPONENT_ID,
        REFERENCE_COMPONENT_DISPLAY,
        10,
        (
            "solid_fraction",
            "third_fraction",
            "properties_sld_triplets",
            "correlation_length_nm",
            "calibration_scale",
            "background_cm1",
        ),
        (
            "component_fractions",
            "contrast_matrix",
            "invariant_terms",
            "fitted_intensity",
            "uncertainty",
        ),
        "Non-negative fractions summing to one; distinct component SLDs where separation is claimed.",
        "Reference-assisted three-component contrast variance and DAB correlation transform with complete root disposition.",
        (),
        ("multicomponent", "contrast_variation", "reference_assisted"),
        {"q": "A^-1", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "multicomponent",
    ),
    ModelRecord(
        CONTRAST_MEDIA_ID,
        JOINT_CONTRAST_ID,
        JOINT_CONTRAST_DISPLAY,
        20,
        (
            "solid_fraction",
            "third_fraction",
            "properties_sld_triplets",
            "shared_correlation_length_nm",
            "calibration_scale",
            "dataset_backgrounds",
        ),
        (
            "component_fractions",
            "contrast_matrix",
            "shared_parameters",
            "fitted_intensity",
            "uncertainty",
        ),
        "At least two contrast states with explicit three-component SLD triplets and shared structural parameters.",
        "Globally linked DAB correlation analysis across contrast states with dataset-specific contrast and background.",
        (),
        ("multicomponent", "contrast_variation", "global_link"),
        {"q": "A^-1", "sld": "10^-6 A^-2", "intensity": "cm^-1"},
        "multicomponent",
    ),
    ModelRecord(
        PT_SORPTION_ID,
        GAS_LAYER_ID,
        GAS_LAYER_DISPLAY,
        10,
        (
            "pressure_temperature_series",
            "gas",
            "property_source",
            "pore_distribution",
            "pore_volume_fraction",
            "sorbed_layer_capacity_nm",
            "langmuir_pressure_mpa",
            "sorbed_phase_density",
            "matrix_sld",
        ),
        (
            "evaluated_properties",
            "pore_distribution",
            "sorbed_layer_thickness",
            "sorbed_volume_fraction",
            "excess_sorbed_mass",
            "component_intensity",
            "uncertainty",
        ),
        "Peng-Robinson free-gas density for the built-in gases within 1e-4-100 MPa, or per-state Properties SLDs/densities for any gas; reversible Langmuir layer capped at 0.95 of each pore radius; no liquid phase.",
        "Gas-filled spherical pores with a free-gas core and an adsorbed wall layer whose thickness follows a reversible Langmuir isotherm (adsorption on pressurisation, desorption on depressurisation), plus matrix scattering.",
        (),
        ("pressure_temperature", "sorption", "sorbed_layer", "multicomponent"),
        {
            "q": "A^-1",
            "pressure": "MPa",
            "temperature": "K",
            "size": "nm",
            "intensity": "cm^-1",
        },
        "pt_system",
    ),
    ModelRecord(
        PT_EXSOLUTION_ID,
        FREE_GAS_ID,
        FREE_GAS_DISPLAY,
        10,
        (
            "pressure_temperature_series",
            "gas",
            "property_source",
            "onset_mpa",
            "gas_fraction_slope",
            "bubble_distribution",
            "matrix_sld",
            "liquid_sld",
        ),
        (
            "evaluated_properties",
            "free_gas_distribution",
            "gas_fraction",
            "fitted_intensity",
            "uncertainty",
        ),
        "Peng-Robinson gas density for the built-in gases within 1e-4-100 MPa, or per-state Properties SLDs/densities for any gas; non-negative gas population that grows below the onset pressure (exsolution) and vanishes above it (dissolution).",
        "Descriptive porous-media exsolution/dissolution population of free-gas bubbles in a pore liquid, using a gas-generic Peng-Robinson property layer and the sealed sphere amplitude.",
        ("Free-Gas Exsolution Population",),
        ("pressure_temperature", "exsolution", "finite_geometry"),
        {
            "q": "A^-1",
            "pressure": "MPa",
            "temperature": "K",
            "size": "nm",
            "intensity": "cm^-1",
        },
        "pt_system",
    ),
    ModelRecord(
        COMPOSITE_MEDIA_ID,
        COMPOSITE_ID,
        COMPOSITE_DISPLAY,
        10,
        ("bounded_components", "typed_links", "template", "global_background"),
        (
            "component_intensity",
            "total_intensity",
            "covariance",
            "profile_scores",
            "component_removal",
            "information_criteria",
        ),
        "One to five typed components; non-negative component scales; one global background; unit-compatible named links; declared fractions must not exceed unity.",
        "Bounded additive porous-media composition framework reusing sealed standalone kernels and qualified P(q)S(q) coupling nodes.",
        (),
        ("composite", "multicontinuum", "bounded_builder"),
        {"q": "A^-1", "intensity": "cm^-1"},
        "composite",
    ),
    ModelRecord(
        REALSPACE_MEDIA_ID,
        FINITE_IFT_ID,
        FINITE_IFT_DISPLAY,
        10,
        ("dmax_nm", "r_bins", "regularization", "positivity", "dmax_scan"),
        (
            "p_r",
            "dmax_nm",
            "rg_nm",
            "i0",
            "reconstructed_intensity",
            "covariance",
            "stability",
        ),
        "Finite-object or finite-domain interpretation only; positive Dmax; bounded real-space grid; regularization selected explicitly or by GCV.",
        "Regularized isotropic indirect Fourier transform with zero-endpoint boundary conditions, optional positivity, dQ effective variance, covariance and stability scans.",
        (),
        ("real_space", "finite_object", "inverse_transform"),
        {"q": "A^-1", "r": "nm", "intensity": "cm^-1"},
        "realspace",
    ),
    ModelRecord(
        REALSPACE_MEDIA_ID,
        CORRELATION_ID,
        CORRELATION_DISPLAY,
        20,
        ("r_max_nm", "r_bins", "volume_fraction"),
        ("gamma_r", "characteristic_length", "specific_surface", "uncertainty"),
        "Statistically isotropic correlation interpretation; specific surface requires a supplied physical volume fraction and normalized binary-medium assumptions.",
        "Radial inverse transform for statistically isotropic porous-media correlation functions with finite-Q tapering and uncertainty propagation.",
        (),
        ("real_space", "correlation_function", "isotropic"),
        {"q": "A^-1", "r": "nm", "specific_surface": "nm^-1"},
        "realspace",
    ),
)


def _validate() -> None:
    family_ids = [x.family_id for x in _FAMILIES]
    if len(family_ids) != len(set(family_ids)):
        raise ValueError("Duplicate family IDs are not allowed.")
    model_ids = [x.model_id for x in _MODELS]
    if len(model_ids) != len(set(model_ids)):
        raise ValueError("Duplicate model IDs are not allowed.")
    aliases: dict[str, str] = {}
    for item in _MODELS:
        if item.family_id not in family_ids:
            raise ValueError(f"Unknown family ID for model {item.model_id!r}.")
        for alias in (item.display_name, item.model_id, *item.migration_aliases):
            prior = aliases.setdefault(alias, item.model_id)
            if prior != item.model_id:
                raise ValueError(f"Ambiguous model alias {alias!r}.")
    if tuple(sorted(_FAMILIES, key=lambda x: (x.order, x.family_id))) != _FAMILIES:
        raise ValueError("Family registry ordering must be deterministic.")
    order_map = {item.family_id: item.order for item in _FAMILIES}
    if (
        tuple(
            sorted(_MODELS, key=lambda x: (order_map[x.family_id], x.order, x.model_id))
        )
        != _MODELS
    ):
        raise ValueError("Model registry ordering must be deterministic.")


_validate()


def families() -> tuple[FamilyRecord, ...]:
    return _FAMILIES


def family_display_names() -> tuple[str, ...]:
    return (PORES_AND_PARTICLES,)


def all_family_display_names() -> tuple[str, ...]:
    return tuple(x.display_name for x in _FAMILIES)


def family_by_display_name(display_name: str) -> FamilyRecord:
    for item in _FAMILIES:
        if item.display_name == str(display_name):
            return item
    raise KeyError(display_name)


def models_for_family(display_name: str) -> tuple[ModelRecord, ...]:
    family = family_by_display_name(display_name)
    return tuple(x for x in _MODELS if x.family_id == family.family_id)


def model_display_names(display_name: str) -> tuple[str, ...]:
    return tuple(x.display_name for x in models_for_family(display_name))


def models_for_technique(technique: ScatteringTechnique | str) -> tuple[ModelRecord, ...]:
    probe = ScatteringTechnique.parse(technique).value
    return tuple(x for x in _MODELS if probe in x.supported_techniques)


def model_technique_classification() -> dict[str, tuple[str, ...]]:
    return {x.model_id: x.supported_techniques for x in _MODELS}


def resolve_model(display_name: str, model_name: str) -> ModelRecord:
    text = str(model_name)
    for item in models_for_family(display_name):
        if text in (item.display_name, item.model_id, *item.migration_aliases):
            return item
    raise KeyError(model_name)


def migrate_family_state(state: Mapping[str, object] | None) -> dict[str, object]:
    migrated = dict(state or {})
    family_name = str(migrated.get("family_name") or PORES_AND_PARTICLES)
    if family_name not in all_family_display_names():
        # Families that were split or renamed: follow the saved model to its current family.
        requested = str(migrated.get("model_name") or "")
        target = next(
            (
                item
                for item in _MODELS
                if requested
                and requested in (item.display_name, item.model_id, *item.migration_aliases)
            ),
            None,
        )
        if target is not None:
            family_name = next(f.display_name for f in _FAMILIES if f.family_id == target.family_id)
        elif family_name in (LEGACY_PT_SYSTEMS, LEGACY_PT_SYSTEMS_ID):
            family_name = PT_EXSOLUTION
        else:
            family_name = PORES_AND_PARTICLES
    migrated["family_name"] = family_name
    model_name = str(migrated.get("model_name") or ANALYTICAL_SPHERE)
    try:
        migrated["model_name"] = resolve_model(family_name, model_name).display_name
    except KeyError:
        migrated["model_name"] = model_display_names(family_name)[0]
    migrated["registry_version"] = REGISTRY_VERSION
    return migrated

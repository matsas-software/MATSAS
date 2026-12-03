from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .contrast import signed_contrast_1e6_a2
from ._lazy import lazy_callable

# SciPy/pandas load on first use to keep application start-up fast.
j1 = lazy_callable("scipy.special", "j1")

CORE_SHELL_SPHERE_ID = "polydisperse_core_shell_sphere"
CORE_SHELL_SPHEROID_ID = "polydisperse_core_shell_spheroid"
CORE_SHELL_CYLINDER_ID = "polydisperse_core_shell_cylinder"
CORE_SHELL_SPHERE_DISPLAY = "Polydisperse Core-Shell Sphere"
CORE_SHELL_SPHEROID_DISPLAY = "Polydisperse Core-Shell Spheroid"
CORE_SHELL_CYLINDER_DISPLAY = "Polydisperse Core-Shell Cylinder"

TOTAL_SIZE_MODE = "Total-size distribution, fixed shell thickness"
THICKNESS_MODE = "Shell-thickness distribution, fixed core size"
DISTRIBUTION_MODES = (TOTAL_SIZE_MODE, THICKNESS_MODE)


@dataclass(frozen=True)
class CoreShellParameters:
    core_radius_nm: float
    shell_thickness_nm: float
    core_sld_1e6_a2: float
    shell_sld_1e6_a2: float
    matrix_sld_1e6_a2: float
    scale: float = 0.1
    background_cm1: float = 0.0
    distribution_width: float = 0.08
    aspect_ratio: float = 1.0
    shell_polar_ratio: float = 1.0
    cylinder_length_ratio: float = 5.0
    orientation_order: int = 48


def _sphere_shape(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-4
    xx = x[small]
    out[small] = 1.0 - xx * xx / 10.0 + xx**4 / 280.0
    z = x[~small]
    out[~small] = 3.0 * (np.sin(z) - z * np.cos(z)) / z**3
    return out


def _sinc(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    out = np.ones_like(x)
    mask = np.abs(x) >= 1e-6
    out[mask] = np.sin(x[mask]) / x[mask]
    xx = x[~mask]
    out[~mask] = 1.0 - xx * xx / 6.0 + xx**4 / 120.0
    return out


def _j1_term(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    out = np.ones_like(x)
    mask = np.abs(x) >= 1e-5
    out[mask] = 2.0 * j1(x[mask]) / x[mask]
    xx = x[~mask]
    out[~mask] = 1.0 - xx * xx / 8.0 + xx**4 / 192.0
    return out


def _normal_nodes(
    mean: float, cv: float, order: int = 17
) -> tuple[np.ndarray, np.ndarray]:
    if mean <= 0:
        raise ValueError("Distribution mean must be positive.")
    if not 0.0 <= cv <= 0.50:
        raise ValueError("Distribution width must lie between 0 and 0.50.")
    if cv == 0:
        return np.array([mean]), np.array([1.0])
    nodes, weights = np.polynomial.hermite.hermgauss(order)
    values = mean + math.sqrt(2.0) * mean * cv * nodes
    keep = values > max(mean * 1e-5, 1e-10)
    values = values[keep]
    weights = weights[keep] / math.sqrt(math.pi)
    weights /= weights.sum()
    return values, weights


def _validate(model_id: str, p: CoreShellParameters, mode: str) -> None:
    if model_id not in (
        CORE_SHELL_SPHERE_ID,
        CORE_SHELL_SPHEROID_ID,
        CORE_SHELL_CYLINDER_ID,
    ):
        raise KeyError(model_id)
    if mode not in DISTRIBUTION_MODES:
        raise ValueError("Unknown core-shell distribution mode.")
    if p.core_radius_nm <= 0 or p.shell_thickness_nm < 0:
        raise ValueError(
            "Core radius must be positive and shell thickness non-negative."
        )
    if p.scale < 0 or p.distribution_width < 0 or p.distribution_width > 0.50:
        raise ValueError(
            "Scale and distribution width are outside the qualified domain."
        )
    if p.aspect_ratio <= 0 or p.shell_polar_ratio <= 0 or p.cylinder_length_ratio <= 0:
        raise ValueError("Geometry ratios must be positive.")
    if p.orientation_order < 12 or p.orientation_order > 256:
        raise ValueError("Orientation order must be between 12 and 256.")
    if (
        mode == TOTAL_SIZE_MODE
        and p.shell_thickness_nm > 0
        and truncated_weight(p, mode) > MAX_TRUNCATED_WEIGHT
    ):
        raise ValueError(
            "More than 5% of the total-size distribution would need a non-positive core size; reduce width or shell thickness."
        )


# The total-size distribution is a normal distribution truncated where the derived core
# size would be non-positive (as SasView truncates its Gaussian at zero size). Up to this
# share of the distribution may be cut off before the parameter set is rejected.
MAX_TRUNCATED_WEIGHT = 0.05


def _total_size_nodes(p: CoreShellParameters) -> tuple[np.ndarray, np.ndarray, float]:
    total = p.core_radius_nm + p.shell_thickness_nm
    if p.distribution_width == 0:
        return np.array([total]), np.array([1.0]), 0.0
    if not 0.0 <= p.distribution_width <= 0.50:
        raise ValueError("Distribution width must lie between 0 and 0.50.")
    # 17 nodes as before for narrow distributions; broad ones span more form-factor
    # oscillations and need a denser rule.
    order = 17 if p.distribution_width <= 0.12 else 33
    nodes, weights = np.polynomial.hermite.hermgauss(order)
    values = total + math.sqrt(2.0) * total * p.distribution_width * nodes
    weights = weights / math.sqrt(math.pi)
    floor = p.shell_thickness_nm + max(total * 1e-5, 1e-10)
    keep = values > floor
    cut = float(weights[~keep].sum() / weights.sum())
    values = values[keep]
    weights = weights[keep]
    return values, weights / weights.sum(), cut


def truncated_weight(p: CoreShellParameters, mode: str = TOTAL_SIZE_MODE) -> float:
    """Share of the nominal size distribution removed because its core would be non-positive."""

    if mode != TOTAL_SIZE_MODE:
        return 0.0
    return _total_size_nodes(p)[2]


def _geometry_samples(
    p: CoreShellParameters, mode: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if mode == TOTAL_SIZE_MODE:
        total, weights, _ = _total_size_nodes(p)
        core = total - p.shell_thickness_nm
        thick = np.full_like(core, p.shell_thickness_nm)
    else:
        thick, weights = _normal_nodes(
            max(p.shell_thickness_nm, 1e-8), p.distribution_width
        )
        if p.shell_thickness_nm == 0:
            thick[:] = 0.0
        core = np.full_like(thick, p.core_radius_nm)
    return core, thick, weights


def _sphere_f2(
    q: np.ndarray, core_nm: float, thick_nm: float, p: CoreShellParameters
) -> tuple[np.ndarray, float, float, float]:
    rc = 10.0 * core_nm
    rs = 10.0 * (core_nm + thick_nm)
    vc = 4.0 * math.pi * rc**3 / 3.0
    vs = 4.0 * math.pi * rs**3 / 3.0
    amp = signed_contrast_1e6_a2(p.core_sld_1e6_a2, p.shell_sld_1e6_a2) * vc * _sphere_shape(q * rc)
    amp += signed_contrast_1e6_a2(p.shell_sld_1e6_a2, p.matrix_sld_1e6_a2) * vs * _sphere_shape(q * rs)
    return amp * amp, vc, vs, 4.0 * math.pi * rs**2


def _spheroid_f2(
    q: np.ndarray, core_nm: float, thick_nm: float, p: CoreShellParameters
) -> tuple[np.ndarray, float, float, float]:
    re_c = 10.0 * core_nm
    rp_c = re_c * p.aspect_ratio
    te = 10.0 * thick_nm
    re_s = re_c + te
    rp_s = rp_c + te * p.shell_polar_ratio
    vc = 4.0 * math.pi * re_c**2 * rp_c / 3.0
    vs = 4.0 * math.pi * re_s**2 * rp_s / 3.0
    mu, w = np.polynomial.legendre.leggauss(p.orientation_order)
    mu = 0.5 * (mu + 1.0)
    w = 0.5 * w
    qq = np.asarray(q, dtype=float)[:, None]
    rc = np.sqrt(re_c**2 * (1.0 - mu**2) + rp_c**2 * mu**2)
    rs = np.sqrt(re_s**2 * (1.0 - mu**2) + rp_s**2 * mu**2)
    amp = signed_contrast_1e6_a2(p.core_sld_1e6_a2, p.shell_sld_1e6_a2) * vc * _sphere_shape(qq * rc)
    amp += signed_contrast_1e6_a2(p.shell_sld_1e6_a2, p.matrix_sld_1e6_a2) * vs * _sphere_shape(qq * rs)
    f2 = np.sum(amp * amp * w, axis=1)
    # Knud Thomsen approximation is used only for a reported area diagnostic, not for intensity.
    k = 1.6075
    area = (
        4.0
        * math.pi
        * ((re_s ** (2 * k) + 2.0 * (re_s * rp_s) ** k) / 3.0) ** (1.0 / k)
    )
    return f2, vc, vs, area


def _cylinder_f2(
    q: np.ndarray, core_nm: float, thick_nm: float, p: CoreShellParameters
) -> tuple[np.ndarray, float, float, float]:
    r = 10.0 * core_nm
    length = 2.0 * r * p.cylinder_length_ratio
    t = 10.0 * thick_nm
    rs = r + t
    ls = length + 2.0 * t
    vc = math.pi * r * r * length
    vs = math.pi * rs * rs * ls
    mu, w = np.polynomial.legendre.leggauss(p.orientation_order)
    mu = 0.5 * (mu + 1.0)
    w = 0.5 * w
    sin_a = np.sqrt(np.maximum(1.0 - mu**2, 0.0))
    qq = np.asarray(q, dtype=float)[:, None]
    fc = _sinc(qq * 0.5 * length * mu) * _j1_term(qq * r * sin_a)
    fs = _sinc(qq * 0.5 * ls * mu) * _j1_term(qq * rs * sin_a)
    amp = signed_contrast_1e6_a2(p.core_sld_1e6_a2, p.shell_sld_1e6_a2) * vc * fc
    amp += signed_contrast_1e6_a2(p.shell_sld_1e6_a2, p.matrix_sld_1e6_a2) * vs * fs
    f2 = np.sum(amp * amp * w, axis=1)
    area = 2.0 * math.pi * rs * ls + 2.0 * math.pi * rs**2
    return f2, vc, vs, area


def core_shell_intensity(
    q_a_inv: np.ndarray,
    model_id: str,
    p: CoreShellParameters,
    mode: str = TOTAL_SIZE_MODE,
) -> tuple[np.ndarray, dict[str, object]]:
    q = np.asarray(q_a_inv, dtype=float)
    if q.ndim != 1 or np.any(~np.isfinite(q)) or np.any(q < 0):
        raise ValueError("Q must be a finite non-negative one-dimensional array.")
    _validate(model_id, p, mode)
    cores, thicknesses, weights = _geometry_samples(p, mode)
    f2_mean = np.zeros_like(q)
    vc_mean = vs_mean = area_mean = 0.0
    shell_vol = 0.0
    node_volumes: list[float] = []
    node_areas: list[float] = []
    for core, thick, weight in zip(cores, thicknesses, weights, strict=True):
        if model_id == CORE_SHELL_SPHERE_ID:
            f2, vc, vs, area = _sphere_f2(q, float(core), float(thick), p)
        elif model_id == CORE_SHELL_SPHEROID_ID:
            f2, vc, vs, area = _spheroid_f2(q, float(core), float(thick), p)
        else:
            f2, vc, vs, area = _cylinder_f2(q, float(core), float(thick), p)
        f2_mean += float(weight) * f2
        vc_mean += float(weight) * vc
        vs_mean += float(weight) * vs
        area_mean += float(weight) * area
        shell_vol += float(weight) * (vs - vc)
        node_volumes.append(float(vs))
        node_areas.append(float(area))
    # SasView polydispersity convention: I = scale * <F^2> / <V_outer> * 1e-4, where the
    # number-weighted averages run over the size distribution. This keeps ``scale`` equal to
    # the particle volume fraction for any distribution width (averaging F^2/V per node would
    # not). The 1e-4 converts (1e-6 A^-2)^2 * A^3 to cm^-1.
    intensity = p.scale * 1e-4 * f2_mean / max(vs_mean, 1e-300) + p.background_cm1
    details: dict[str, object] = {
        "core_radius_nm": float(p.core_radius_nm),
        "shell_thickness_nm": float(p.shell_thickness_nm),
        "total_radius_nm": float(p.core_radius_nm + p.shell_thickness_nm),
        "core_volume_a3": vc_mean,
        "total_volume_a3": vs_mean,
        "shell_volume_a3": shell_vol,
        "outer_area_a2": area_mean,
        "interfacial_area_per_particle_a2": area_mean,
        "distribution_coordinate": (
            "outer_radius_nm" if mode == TOTAL_SIZE_MODE else "shell_thickness_nm"
        ),
        "distribution_values_nm": (
            cores + thicknesses if mode == TOTAL_SIZE_MODE else thicknesses
        ).tolist(),
        "distribution_weights": weights.tolist(),
        "distribution_particle_volumes_a3": node_volumes,
        "distribution_particle_areas_a2": node_areas,
        "truncated_distribution_weight": truncated_weight(p, mode),
        "contrast_core_shell_1e6_a2": float(signed_contrast_1e6_a2(p.core_sld_1e6_a2, p.shell_sld_1e6_a2)),
        "contrast_shell_matrix_1e6_a2": float(signed_contrast_1e6_a2(p.shell_sld_1e6_a2, p.matrix_sld_1e6_a2)),
    }
    return intensity, details


def core_shell_warnings(
    q_a_inv: np.ndarray, model_id: str, p: CoreShellParameters, mode: str
) -> list[str]:
    q = np.asarray(q_a_inv, dtype=float)
    warnings: list[str] = []
    outer = p.core_radius_nm + p.shell_thickness_nm
    if q.size and q.min() * 10.0 * outer > 0.5:
        warnings.append(
            "The measured Q range does not clearly include the low-Q size plateau; total size may be weakly constrained."
        )
    if (
        q.size
        and q.max() * 10.0 * max(p.shell_thickness_nm, 1e-8) < 1.0
        and p.shell_thickness_nm > 0
    ):
        warnings.append(
            "The measured Q range may not resolve the shell-thickness oscillation scale."
        )
    dc = abs(signed_contrast_1e6_a2(p.core_sld_1e6_a2, p.shell_sld_1e6_a2))
    ds = abs(signed_contrast_1e6_a2(p.shell_sld_1e6_a2, p.matrix_sld_1e6_a2))
    span = max(abs(p.core_sld_1e6_a2 - p.matrix_sld_1e6_a2), 1e-12)
    if min(dc, ds) < 0.08 * span:
        warnings.append(
            "One core-shell boundary is weakly contrasted; layer dimensions and SLD may be poorly identifiable."
        )
    if max(dc, ds) < 1e-10:
        warnings.append(
            "All declared SLDs are contrast matched; structural dimensions are not identifiable from this model intensity."
        )
    cut = truncated_weight(p, mode)
    if cut > 1e-4:
        warnings.append(
            f"The total-size distribution is truncated where the core would vanish ({cut:.1%} of it removed); the fitted width describes the truncated distribution."
        )
    if p.distribution_width > 0.30:
        warnings.append(
            "Broad size/thickness polydispersity can damp oscillations and confound shell thickness."
        )
    if model_id != CORE_SHELL_SPHERE_ID and p.orientation_order < 32:
        warnings.append(
            "Orientation quadrature is below the recommended production order of 32."
        )
    if mode == THICKNESS_MODE and p.shell_thickness_nm <= 0:
        warnings.append(
            "Zero shell thickness reduces this model to the corresponding homogeneous core geometry."
        )
    return warnings

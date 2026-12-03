from __future__ import annotations

# ruff: noqa: B023  # Loop-local closures are consumed synchronously before loop variables advance.
import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from ._lazy import lazy_callable

# SciPy/pandas load on first use to keep application start-up fast.
quad = lazy_callable("scipy.integrate", "quad")
j1 = lazy_callable("scipy.special", "j1")

ANGSTROM_INV_TO_CM_INV = 1.0e8

ANALYTICAL_SPHERE = "Rezaeyan Analytical Polydisperse Sphere — RA-PDSP"
CLASSIC_SPHERE = "Polydisperse Sphere — PDSP"
LEGACY_CLASSIC_SPHERE = "Classic PDSP — Sphere"
LEGACY_ANALYTICAL_SPHERE = "Rezaeyan Analytical PDSP — Sphere"
SPHEROID = "Polydisperse Spheroid"
CYLINDER = "Polydisperse Cylinder"
TRIAXIAL = "Polydisperse Triaxial Ellipsoid"
SHALE_PORE = "Polydisperse Rectangular Prism — Finite Shale Pore"

MODEL_OPTIONS = (
    ANALYTICAL_SPHERE,
    CLASSIC_SPHERE,
    SPHEROID,
    CYLINDER,
    TRIAXIAL,
    SHALE_PORE,
)


MODEL_ALIASES = {
    LEGACY_CLASSIC_SPHERE: CLASSIC_SPHERE,
    LEGACY_ANALYTICAL_SPHERE: ANALYTICAL_SPHERE,
    CLASSIC_SPHERE: CLASSIC_SPHERE,
    ANALYTICAL_SPHERE: ANALYTICAL_SPHERE,
    SPHEROID: SPHEROID,
    CYLINDER: CYLINDER,
    TRIAXIAL: TRIAXIAL,
    SHALE_PORE: SHALE_PORE,
}


def normalize_model_name(model_name: str) -> str:
    """Return the current canonical selector name, accepting legacy project names."""

    name = str(model_name)
    return MODEL_ALIASES.get(name, name)


MODEL_PROVENANCE = {
    CLASSIC_SPHERE: "Legacy MATSAS bin-centre spherical PDSP implementation.",
    ANALYTICAL_SPHERE: (
        "Analytical radius-bin spherical PDSP implementation based on Rezaeyan et al. "
        "(2021), J. Appl. Cryst. 54, 697–706, DOI 10.1107/S1600576721000674."
    ),
    SPHEROID: "Established randomly oriented ellipsoid/spheroid form factor.",
    CYLINDER: "Established randomly oriented right-circular-cylinder form factor.",
    TRIAXIAL: "Established randomly oriented triaxial-ellipsoid form factor.",
    SHALE_PORE: (
        "Prior-art Path A: established rectangular-prism/parallelepiped form factor, "
        "selected as a finite non-ellipsoidal shale-pore model; no novelty or eponymic claim."
    ),
}


@dataclass(frozen=True)
class GeometryArrays:
    volume_A3: np.ndarray
    surface_A2: np.ndarray
    dimensions_nm: dict[str, np.ndarray]
    geometry_note: str


def _sphere_amplitude(x: np.ndarray) -> np.ndarray:
    values = np.asarray(x, dtype=float)
    result = np.ones_like(values)
    regular = np.abs(values) > 1.0e-4
    xr = values[regular]
    result[regular] = 3.0 * (np.sin(xr) - xr * np.cos(xr)) / xr**3
    if np.any(~regular):
        xs = values[~regular]
        result[~regular] = (
            1.0 - xs**2 / 10.0 + xs**4 / 280.0 - xs**6 / 15120.0 + xs**8 / 1330560.0
        )
    return result


def sphere_form_factor(q_A_inv: np.ndarray, radius_A: np.ndarray) -> np.ndarray:
    q = np.asarray(q_A_inv, dtype=float)[:, None]
    radius = np.asarray(radius_A, dtype=float)[None, :]
    return _sphere_amplitude(q * radius) ** 2


def _primitive_g2(x: np.ndarray) -> np.ndarray:
    return (
        x**3 / 6.0
        + x**2 * np.sin(2.0 * x) / 4.0
        + 3.0 * x * np.cos(2.0 * x) / 4.0
        + x / 2.0
        - 5.0 * np.sin(2.0 * x) / 8.0
    )


# Upper bin argument below which the radius-bin kernel uses its moment series. With terms
# through x^12 the truncation error at x = 1 is below 1e-12 relative.
_SERIES_LIMIT = 1.0


def analytical_sphere_bin_kernel(
    q_A_inv: np.ndarray,
    radius_edges_A: np.ndarray,
    contrast_A2: float,
) -> np.ndarray:
    """Return the exact uniform-number-density radius-bin kernel per volume fraction.

    For each bin, ``phi_j = n_j integral(V dr)`` and the returned matrix satisfies
    ``I(q) = kernel @ phi``. The oscillatory integral of ``V² P(q,r)`` is evaluated
    analytically. A moment series is used only in the small-argument limit to avoid
    cancellation; no numerical quadrature is used by the production kernel.
    """

    q = np.asarray(q_A_inv, dtype=float)
    edges = np.asarray(radius_edges_A, dtype=float)
    lower = edges[:-1]
    upper = edges[1:]
    denominator = math.pi * (upper**4 - lower**4) / 3.0  # integral V dr
    result = np.empty((q.size, lower.size), dtype=float)
    coeffs = (
        (0, 1.0),
        (2, -1.0 / 5.0),
        (4, 3.0 / 175.0),
        (6, -4.0 / 4725.0),
        (8, 2.0 / 72765.0),
        (10, -1.0 / 1576575.0),
        (12, 1.0 / 91216125.0),
    )
    volume_squared_prefactor = (4.0 * math.pi / 3.0) ** 2
    for row, q_value in enumerate(q):
        # Bins whose upper argument q*r stays below SERIES_LIMIT use the moment series;
        # there the closed-form primitive suffers catastrophic cancellation (its terms are
        # O(x^3) while the bin integral is O(x^7)), which matters for very low-Q (USANS)
        # rows where small bins sit next to large ones.
        series = abs(q_value) * upper < _SERIES_LIMIT
        integral = np.zeros_like(lower)
        if np.any(series):
            lo_s = lower[series]
            hi_s = upper[series]
            partial = np.zeros_like(lo_s)
            for power, coefficient in coeffs:
                exponent = 7 + power
                # hi^e - lo^e written as hi^e * (1 - (lo/hi)^e) keeps narrow bins accurate.
                moment = hi_s**exponent * -np.expm1(exponent * np.log(lo_s / hi_s)) / exponent
                partial += coefficient * (q_value**power) * moment
            integral[series] = partial * volume_squared_prefactor
        closed = ~series
        if np.any(closed):
            q_extended = np.longdouble(q_value)
            x0 = q_extended * lower[closed].astype(np.longdouble)
            x1 = q_extended * upper[closed].astype(np.longdouble)
            primitive_difference = _primitive_g2(x1) - _primitive_g2(x0)
            integral[closed] = np.asarray(
                16.0
                * np.longdouble(math.pi) ** 2
                * primitive_difference
                / q_extended**7,
                dtype=float,
            )
        result[row] = contrast_A2**2 * ANGSTROM_INV_TO_CM_INV * integral / denominator
    return result


def analytical_sphere_bin_kernel_reference(
    q_A_inv: np.ndarray,
    radius_edges_A: np.ndarray,
    contrast_A2: float,
) -> np.ndarray:
    q = np.asarray(q_A_inv, dtype=float)
    edges = np.asarray(radius_edges_A, dtype=float)
    output = np.empty((q.size, edges.size - 1), dtype=float)
    for row, q_value in enumerate(q):
        for column, (lower, upper) in enumerate(
            zip(edges[:-1], edges[1:], strict=True)  # noqa: RUF007
        ):
            denominator = quad(
                lambda r: 4.0 * math.pi * r**3 / 3.0, lower, upper, epsabs=1e-12
            )[0]

            def integrand(radius: float) -> float:
                volume = 4.0 * math.pi * radius**3 / 3.0
                x = q_value * radius
                amplitude = (
                    1.0
                    if abs(x) < 1e-12
                    else 3.0 * (math.sin(x) - x * math.cos(x)) / x**3
                )
                return volume**2 * amplitude**2

            with warnings.catch_warnings():
                from scipy.integrate import IntegrationWarning

                warnings.simplefilter("ignore", IntegrationWarning)
                numerator = quad(
                    integrand, lower, upper, epsabs=1e-8, epsrel=1e-9, limit=300
                )[0]
            output[row, column] = (
                contrast_A2**2 * ANGSTROM_INV_TO_CM_INV * numerator / denominator
            )
    return output


@lru_cache(maxsize=32)
def _gauss_legendre(order: int) -> tuple[np.ndarray, np.ndarray]:
    nodes, weights = np.polynomial.legendre.leggauss(int(order))
    return nodes.astype(float), weights.astype(float)


def _orientation_average_axisymmetric(
    q: np.ndarray,
    radius_A: np.ndarray,
    amplitude: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray],
    aspect_ratio: float,
    order: int,
) -> np.ndarray:
    nodes, weights = _gauss_legendre(order)
    mu = 0.5 * (nodes + 1.0)
    normalized_weights = 0.5 * weights
    values = amplitude(q[:, None, None], radius_A[None, :, None], mu[None, None, :])
    return np.sum(values**2 * normalized_weights[None, None, :], axis=2)


def spheroid_form_factor(
    q_A_inv: np.ndarray,
    equivalent_radius_A: np.ndarray,
    aspect_ratio: float,
    order: int = 64,
) -> np.ndarray:
    kappa = float(aspect_ratio)
    if not np.isfinite(kappa) or kappa <= 0:
        raise ValueError("Spheroid aspect ratio c/a must be positive.")

    def amplitude(q: np.ndarray, rv: np.ndarray, mu: np.ndarray) -> np.ndarray:
        a = rv * kappa ** (-1.0 / 3.0)
        c = rv * kappa ** (2.0 / 3.0)
        effective = np.sqrt(a**2 * (1.0 - mu**2) + c**2 * mu**2)
        return _sphere_amplitude(q * effective)

    return _orientation_average_axisymmetric(
        np.asarray(q_A_inv, dtype=float),
        np.asarray(equivalent_radius_A, dtype=float),
        amplitude,
        kappa,
        int(order),
    )


def _jinc(x: np.ndarray) -> np.ndarray:
    values = np.asarray(x, dtype=float)
    output = np.ones_like(values)
    regular = np.abs(values) > 1.0e-5
    output[regular] = 2.0 * j1(values[regular]) / values[regular]
    if np.any(~regular):
        xs = values[~regular]
        output[~regular] = 1.0 - xs**2 / 8.0 + xs**4 / 192.0 - xs**6 / 9216.0
    return output


def _sinc(x: np.ndarray) -> np.ndarray:
    values = np.asarray(x, dtype=float)
    output = np.ones_like(values)
    regular = np.abs(values) > 1.0e-5
    output[regular] = np.sin(values[regular]) / values[regular]
    if np.any(~regular):
        xs = values[~regular]
        output[~regular] = 1.0 - xs**2 / 6.0 + xs**4 / 120.0 - xs**6 / 5040.0
    return output


def cylinder_dimensions(
    equivalent_radius_A: np.ndarray, aspect_ratio: float
) -> tuple[np.ndarray, np.ndarray]:
    lam = float(aspect_ratio)
    if not np.isfinite(lam) or lam <= 0:
        raise ValueError("Cylinder aspect ratio L/(2R) must be positive.")
    rv = np.asarray(equivalent_radius_A, dtype=float)
    radius = (2.0 * rv**3 / (3.0 * lam)) ** (1.0 / 3.0)
    length = 2.0 * lam * radius
    return radius, length


def cylinder_form_factor(
    q_A_inv: np.ndarray,
    equivalent_radius_A: np.ndarray,
    aspect_ratio: float,
    order: int = 64,
) -> np.ndarray:
    radius, length = cylinder_dimensions(equivalent_radius_A, aspect_ratio)
    nodes, weights = _gauss_legendre(int(order))
    mu = 0.5 * (nodes + 1.0)
    w = 0.5 * weights
    q = np.asarray(q_A_inv, dtype=float)[:, None, None]
    radial = q * radius[None, :, None] * np.sqrt(1.0 - mu[None, None, :] ** 2)
    axial = 0.5 * q * length[None, :, None] * mu[None, None, :]
    amplitude = _jinc(radial) * _sinc(axial)
    return np.sum(amplitude**2 * w[None, None, :], axis=2)


def _sphere_quadrature(
    order_mu: int, order_phi: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    nodes, weights = _gauss_legendre(order_mu)
    mu = nodes
    phi = 2.0 * math.pi * (np.arange(order_phi, dtype=float) + 0.5) / order_phi
    nx = np.sqrt(1.0 - mu[:, None] ** 2) * np.cos(phi[None, :])
    ny = np.sqrt(1.0 - mu[:, None] ** 2) * np.sin(phi[None, :])
    nz = np.broadcast_to(mu[:, None], nx.shape)
    orientation_weights = np.broadcast_to(
        weights[:, None] / (2.0 * order_phi), nx.shape
    )
    return nx.ravel(), ny.ravel(), nz.ravel(), orientation_weights.ravel()


_BLOCK_ELEMENTS = 4_000_000


def _radius_blocks(n_q: int, n_radius: int, n_orientation: int):
    """Yield radius index ranges whose q x radius x orientation block stays bounded."""

    per_radius = max(int(n_q) * int(n_orientation), 1)
    step = max(1, _BLOCK_ELEMENTS // per_radius)
    for start in range(0, int(n_radius), step):
        yield start, min(start + step, int(n_radius))


# Default orientation-quadrature orders per model. Flat or elongated prisms have
# face-normal intensity spikes that need a finer polar/azimuth grid than ellipsoids:
# 32 x 48 overestimates prism surface area several-fold, 96 x 144 is converged.
RECOMMENDED_ORIENTATION_ORDERS = {
    SHALE_PORE: (96, 144),
}
DEFAULT_ORIENTATION_ORDERS = (32, 48)


def recommended_orientation_orders(model_name: str) -> tuple[int, int]:
    return RECOMMENDED_ORIENTATION_ORDERS.get(
        normalize_model_name(model_name), DEFAULT_ORIENTATION_ORDERS
    )


def orientation_order_warning(
    model_name: str, orientation_order: int, azimuth_order: int
) -> str | None:
    polar, azimuth = recommended_orientation_orders(model_name)
    if int(orientation_order) < polar or int(azimuth_order) < azimuth:
        return (
            f"Orientation quadrature {int(orientation_order)} x {int(azimuth_order)} is below the "
            f"recommended {polar} x {azimuth} for this geometry; surface area and porosity can be biased."
        )
    return None


def triaxial_axes(
    equivalent_radius_A: np.ndarray, ratio_b_a: float, ratio_c_a: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rb = float(ratio_b_a)
    rc = float(ratio_c_a)
    if not (0 < rc <= rb <= 1.0):
        raise ValueError("Triaxial ratios must satisfy 0 < c/a ≤ b/a ≤ 1.")
    rv = np.asarray(equivalent_radius_A, dtype=float)
    a = rv / (rb * rc) ** (1.0 / 3.0)
    b = rb * a
    c = rc * a
    return a, b, c


def triaxial_form_factor(
    q_A_inv: np.ndarray,
    equivalent_radius_A: np.ndarray,
    ratio_b_a: float,
    ratio_c_a: float,
    order_mu: int = 30,
    order_phi: int = 48,
) -> np.ndarray:
    a, b, c = triaxial_axes(equivalent_radius_A, ratio_b_a, ratio_c_a)
    nx, ny, nz, weights = _sphere_quadrature(int(order_mu), int(order_phi))
    q = np.asarray(q_A_inv, dtype=float)
    output = np.empty((q.size, a.size), dtype=float)
    # Evaluate in radius blocks so high quadrature orders stay within modest memory.
    for start, stop in _radius_blocks(q.size, a.size, nx.size):
        effective = np.sqrt(
            a[start:stop, None] ** 2 * nx[None, :] ** 2
            + b[start:stop, None] ** 2 * ny[None, :] ** 2
            + c[start:stop, None] ** 2 * nz[None, :] ** 2
        )
        x = q[:, None, None] * effective[None, :, :]
        output[:, start:stop] = np.sum(
            _sphere_amplitude(x) ** 2 * weights[None, None, :], axis=2
        )
    return output


def rectangular_prism_dimensions(
    equivalent_radius_A: np.ndarray,
    ratio_b_a: float,
    ratio_c_a: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rb = float(ratio_b_a)
    rc = float(ratio_c_a)
    if not (0 < rc <= rb <= 1.0):
        raise ValueError("Rectangular-prism ratios must satisfy 0 < c/a ≤ b/a ≤ 1.")
    rv = np.asarray(equivalent_radius_A, dtype=float)
    target_volume = 4.0 * math.pi * rv**3 / 3.0
    a = (target_volume / (rb * rc)) ** (1.0 / 3.0)
    b = rb * a
    c = rc * a
    return a, b, c


def rectangular_prism_form_factor(
    q_A_inv: np.ndarray,
    equivalent_radius_A: np.ndarray,
    ratio_b_a: float,
    ratio_c_a: float,
    order_mu: int = 30,
    order_phi: int = 48,
) -> np.ndarray:
    a, b, c = rectangular_prism_dimensions(equivalent_radius_A, ratio_b_a, ratio_c_a)
    nx, ny, nz, weights = _sphere_quadrature(int(order_mu), int(order_phi))
    q_values = np.asarray(q_A_inv, dtype=float)
    q = q_values[:, None, None]
    output = np.empty((q_values.size, a.size), dtype=float)
    # Evaluate in radius blocks so high quadrature orders stay within modest memory.
    for start, stop in _radius_blocks(q_values.size, a.size, nx.size):
        amplitude = (
            _sinc(0.5 * q * a[None, start:stop, None] * nx[None, None, :])
            * _sinc(0.5 * q * b[None, start:stop, None] * ny[None, None, :])
            * _sinc(0.5 * q * c[None, start:stop, None] * nz[None, None, :])
        )
        output[:, start:stop] = np.sum(amplitude**2 * weights[None, None, :], axis=2)
    return output


def spheroid_surface_area(a: np.ndarray, c: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=float)
    c = np.asarray(c, dtype=float)
    output = np.empty_like(a)
    sphere = np.isclose(a, c, rtol=1e-10, atol=0.0)
    output[sphere] = 4.0 * math.pi * a[sphere] ** 2
    prolate = c > a
    if np.any(prolate):
        e = np.sqrt(1.0 - a[prolate] ** 2 / c[prolate] ** 2)
        output[prolate] = (
            2.0
            * math.pi
            * a[prolate] ** 2
            * (1.0 + c[prolate] * np.arcsin(e) / (a[prolate] * e))
        )
    oblate = ~(sphere | prolate)
    if np.any(oblate):
        e = np.sqrt(1.0 - c[oblate] ** 2 / a[oblate] ** 2)
        output[oblate] = (
            2.0 * math.pi * a[oblate] ** 2 * (1.0 + (1.0 - e**2) * np.arctanh(e) / e)
        )
    return output


def geometry_arrays(
    model_name: str,
    equivalent_radius_nm: np.ndarray,
    aspect_ratio: float,
    secondary_aspect_ratio: float,
) -> GeometryArrays:
    model_name = normalize_model_name(model_name)
    rv_nm = np.asarray(equivalent_radius_nm, dtype=float)
    rv_A = rv_nm * 10.0
    sphere_volume = 4.0 * math.pi * rv_A**3 / 3.0
    if model_name in {CLASSIC_SPHERE, ANALYTICAL_SPHERE}:
        area = 4.0 * math.pi * rv_A**2
        dims = {"radius_nm": rv_nm, "diameter_nm": 2.0 * rv_nm}
        note = "Exact sphere volume and surface area."
    elif model_name == SPHEROID:
        kappa = float(aspect_ratio)
        a = rv_A * kappa ** (-1.0 / 3.0)
        c = rv_A * kappa ** (2.0 / 3.0)
        area = spheroid_surface_area(a, c)
        dims = {
            "equatorial_semi_axis_nm": a / 10.0,
            "polar_semi_axis_nm": c / 10.0,
            "equatorial_diameter_nm": 2.0 * a / 10.0,
            "polar_diameter_nm": 2.0 * c / 10.0,
        }
        note = "Exact oblate/prolate spheroid surface-area formula."
    elif model_name == CYLINDER:
        radius, length = cylinder_dimensions(rv_A, aspect_ratio)
        area = 2.0 * math.pi * radius * (radius + length)
        dims = {
            "cylinder_radius_nm": radius / 10.0,
            "cylinder_diameter_nm": 2.0 * radius / 10.0,
            "cylinder_length_nm": length / 10.0,
        }
        note = "Exact closed right-circular-cylinder surface area."
    elif model_name == TRIAXIAL:
        a, b, c = triaxial_axes(rv_A, aspect_ratio, secondary_aspect_ratio)
        p = 1.6075
        area = (
            4.0
            * math.pi
            * ((a**p * b**p + a**p * c**p + b**p * c**p) / 3.0) ** (1.0 / p)
        )
        dims = {
            "major_semi_axis_nm": a / 10.0,
            "intermediate_semi_axis_nm": b / 10.0,
            "minor_semi_axis_nm": c / 10.0,
            "major_dimension_nm": 2.0 * a / 10.0,
            "intermediate_dimension_nm": 2.0 * b / 10.0,
            "minor_dimension_nm": 2.0 * c / 10.0,
        }
        note = (
            "Knud Thomsen validated approximation for triaxial-ellipsoid surface area."
        )
    elif model_name == SHALE_PORE:
        a, b, c = rectangular_prism_dimensions(
            rv_A, aspect_ratio, secondary_aspect_ratio
        )
        area = 2.0 * (a * b + a * c + b * c)
        dims = {
            "length_nm": a / 10.0,
            "width_nm": b / 10.0,
            "aperture_nm": c / 10.0,
        }
        note = "Exact rectangular-prism volume and surface area; established prior-art model."
    else:
        raise ValueError(f"Unknown form-factor model: {model_name}")
    return GeometryArrays(sphere_volume, area, dims, note)


def pore_width_nm(
    model_name: str,
    equivalent_radius_nm: np.ndarray,
    aspect_ratio: float,
    secondary_aspect_ratio: float,
) -> np.ndarray:
    """Smallest pore dimension (the IUPAC pore width) for each equivalent radius.

    Sphere: diameter. Spheroid: the smaller of its two diameters. Cylinder: the smaller of
    diameter and length (a disc's width is its thickness). Triaxial ellipsoid: the minor
    diameter. Rectangular prism: its aperture (shortest edge)."""

    model_name = normalize_model_name(model_name)
    rv_A = np.asarray(equivalent_radius_nm, dtype=float) * 10.0
    if model_name in {CLASSIC_SPHERE, ANALYTICAL_SPHERE}:
        width = 2.0 * rv_A
    elif model_name == SPHEROID:
        kappa = float(aspect_ratio)
        width = 2.0 * rv_A * min(kappa ** (-1.0 / 3.0), kappa ** (2.0 / 3.0))
    elif model_name == CYLINDER:
        radius, length = cylinder_dimensions(rv_A, aspect_ratio)
        width = np.minimum(2.0 * radius, length)
    elif model_name == TRIAXIAL:
        width = 2.0 * triaxial_axes(rv_A, aspect_ratio, secondary_aspect_ratio)[2]
    elif model_name == SHALE_PORE:
        width = rectangular_prism_dimensions(
            rv_A, aspect_ratio, secondary_aspect_ratio
        )[2]
    else:
        raise ValueError(f"Unknown form-factor model: {model_name}")
    return width / 10.0


def midpoint_kernel(
    model_name: str,
    q_A_inv: np.ndarray,
    equivalent_radius_A: np.ndarray,
    contrast_A2: float,
    aspect_ratio: float,
    secondary_aspect_ratio: float,
    orientation_order: int,
    azimuth_order: int,
) -> np.ndarray:
    model_name = normalize_model_name(model_name)
    q = np.asarray(q_A_inv, dtype=float)
    rv = np.asarray(equivalent_radius_A, dtype=float)
    if model_name == CLASSIC_SPHERE:
        form = sphere_form_factor(q, rv)
    elif model_name == SPHEROID:
        form = spheroid_form_factor(q, rv, aspect_ratio, orientation_order)
    elif model_name == CYLINDER:
        form = cylinder_form_factor(q, rv, aspect_ratio, orientation_order)
    elif model_name == TRIAXIAL:
        form = triaxial_form_factor(
            q,
            rv,
            aspect_ratio,
            secondary_aspect_ratio,
            orientation_order,
            azimuth_order,
        )
    elif model_name == SHALE_PORE:
        form = rectangular_prism_form_factor(
            q,
            rv,
            aspect_ratio,
            secondary_aspect_ratio,
            orientation_order,
            azimuth_order,
        )
    else:
        raise ValueError(f"Unknown midpoint form-factor model: {model_name}")
    volume = 4.0 * math.pi * rv**3 / 3.0
    return contrast_A2**2 * ANGSTROM_INV_TO_CM_INV * form * volume[None, :]

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from ._lazy import lazy_callable

# SciPy/pandas load on first use to keep application start-up fast.
lsq_linear = lazy_callable("scipy.optimize", "lsq_linear")

FINITE_IFT_ID = "finite_object_ift"
FINITE_IFT_DISPLAY = "Regularized Finite-Object p(r)"
CORRELATION_ID = "isotropic_correlation_transform"
CORRELATION_DISPLAY = "Isotropic Two-Point Correlation"


@dataclass(frozen=True)
class IFTSettings:
    dmax_nm: float
    r_bins: int = 96
    regularization: float | None = None
    positivity: bool = True


def _trapezoid_weights(values: np.ndarray) -> np.ndarray:
    x = np.asarray(values, dtype=float)
    if x.ndim != 1 or x.size < 3 or np.any(np.diff(x) <= 0):
        raise ValueError(
            "Integration grid must contain at least three strictly increasing values."
        )
    w = np.empty_like(x)
    w[0] = 0.5 * (x[1] - x[0])
    w[-1] = 0.5 * (x[-1] - x[-2])
    w[1:-1] = 0.5 * (x[2:] - x[:-2])
    return w


def sphere_pair_distribution(radius_nm: float, r_nm: np.ndarray) -> np.ndarray:
    if radius_nm <= 0:
        raise ValueError("Sphere radius must be positive.")
    r = np.asarray(r_nm, dtype=float)
    if np.any(r < 0):
        raise ValueError("Real-space distance cannot be negative.")
    p = np.zeros_like(r)
    inside = r <= 2.0 * radius_nm
    x = r[inside]
    p[inside] = x**2 * (
        1.0 - 3.0 * x / (4.0 * radius_nm) + x**3 / (16.0 * radius_nm**3)
    )
    p = np.maximum(p, 0.0)
    area = float(np.trapezoid(p, r))
    if area <= 0:
        raise ValueError("Sphere pair distribution could not be normalized.")
    return p / (4.0 * math.pi * area)


def forward_pr(q_a_inv: np.ndarray, r_nm: np.ndarray, p_r: np.ndarray) -> np.ndarray:
    q = np.asarray(q_a_inv, dtype=float)
    r = np.asarray(r_nm, dtype=float)
    p = np.asarray(p_r, dtype=float)
    if (
        q.ndim != 1
        or r.ndim != 1
        or p.shape != r.shape
        or np.any(q < 0)
        or np.any(r < 0)
    ):
        raise ValueError("Forward transform inputs are invalid.")
    weights = _trapezoid_weights(r)
    kernel = 4.0 * math.pi * np.sinc((q[:, None] * r[None, :] * 10.0) / math.pi)
    return kernel @ (weights * p)


def _regularizer(size: int) -> np.ndarray:
    if size < 3:
        raise ValueError("At least three interior real-space points are required.")
    matrix = np.zeros((size - 2, size), dtype=float)
    row = np.arange(size - 2)
    matrix[row, row] = 1.0
    matrix[row, row + 1] = -2.0
    matrix[row, row + 2] = 1.0
    return matrix


def _solve_ift(
    q: np.ndarray,
    intensity: np.ndarray,
    sigma: np.ndarray,
    settings: IFTSettings,
    regularization: float,
) -> dict[str, object]:
    if settings.dmax_nm <= 0 or not 32 <= settings.r_bins <= 320:
        raise ValueError("Dmax or real-space grid size is outside the qualified range.")
    if regularization < 0 or not np.isfinite(regularization):
        raise ValueError("Regularization must be non-negative and finite.")
    r = np.linspace(0.0, settings.dmax_nm, int(settings.r_bins))
    weights = _trapezoid_weights(r)
    interior = r[1:-1]
    kernel = (
        4.0
        * math.pi
        * np.sinc((q[:, None] * interior[None, :] * 10.0) / math.pi)
        * weights[1:-1][None, :]
    )
    weighted_kernel = kernel / sigma[:, None]
    weighted_data = intensity / sigma
    reg = _regularizer(interior.size)
    normal_data = weighted_kernel.T @ weighted_kernel
    normal_reg = reg.T @ reg
    scale = float(np.trace(normal_data) / max(np.trace(normal_reg), 1e-30))
    strength = regularization * scale
    augmented = np.vstack((weighted_kernel, math.sqrt(strength) * reg))
    target = np.r_[weighted_data, np.zeros(reg.shape[0])]
    if settings.positivity:
        result = lsq_linear(
            augmented, target, bounds=(0.0, np.inf), lsmr_tol="auto", max_iter=2500
        )
        if not result.success:
            # The iterative solver can stall when Dmax exceeds the true size and
            # the outer p(r) bins are pinned at zero; the active-set solver
            # handles that case exactly.
            result = lsq_linear(
                augmented, target, bounds=(0.0, np.inf), method="bvls", max_iter=20000
            )
        if not result.success:
            raise ValueError("Positive regularized inverse transform did not converge.")
        interior_p = result.x
    else:
        interior_p = np.linalg.lstsq(augmented, target, rcond=1e-12)[0]
    p = np.r_[0.0, interior_p, 0.0]
    reconstructed = kernel @ interior_p
    residual = (intensity - reconstructed) / sigma
    normal = normal_data + strength * normal_reg
    covariance_interior = np.linalg.pinv(normal, rcond=1e-12)
    dof_scale = float(residual @ residual) / max(
        len(q) - np.linalg.matrix_rank(normal), 1
    )
    covariance_interior *= max(dof_scale, 1e-12)
    covariance = np.zeros((r.size, r.size), dtype=float)
    covariance[1:-1, 1:-1] = covariance_interior
    p_sigma = np.sqrt(np.maximum(np.diag(covariance), 0.0))
    reconstruction_sigma = np.sqrt(
        np.maximum(np.einsum("ij,jk,ik->i", kernel, covariance_interior, kernel), 0.0)
    )
    hat = weighted_kernel @ np.linalg.pinv(normal, rcond=1e-12) @ weighted_kernel.T
    effective_dof = float(np.trace(hat))
    rss = float(residual @ residual)
    gcv = rss / max((len(q) - effective_dof) ** 2, 1e-30)
    integral = float(np.trapezoid(p, r))
    i0 = 4.0 * math.pi * integral
    if integral > 0:
        rg_nm = math.sqrt(
            max(float(np.trapezoid(r * r * p, r)) / (2.0 * integral), 0.0)
        )
    else:
        rg_nm = float("nan")
    return {
        "r_nm": r,
        "p_r": p,
        "p_sigma": p_sigma,
        "reconstructed_intensity": reconstructed,
        "reconstructed_sigma": reconstruction_sigma,
        "weighted_residuals": residual,
        "regularization": float(regularization),
        "gcv": float(gcv),
        "effective_dof": effective_dof,
        "covariance": covariance,
        "i0": i0,
        "rg_nm": rg_nm,
        "dmax_nm": float(settings.dmax_nm),
        "positivity": bool(settings.positivity),
    }


def finite_object_ift(
    q_a_inv: np.ndarray,
    intensity_cm1: np.ndarray,
    uncertainty_cm1: np.ndarray,
    d_q_a_inv: np.ndarray,
    settings: IFTSettings,
) -> dict[str, object]:
    q = np.asarray(q_a_inv, dtype=float)
    intensity = np.asarray(intensity_cm1, dtype=float)
    base_sigma = np.asarray(uncertainty_cm1, dtype=float)
    dq = np.asarray(d_q_a_inv, dtype=float)
    if (
        q.ndim != 1
        or intensity.shape != q.shape
        or base_sigma.shape != q.shape
        or dq.shape != q.shape
    ):
        raise ValueError(
            "Finite-object transform arrays must be one-dimensional and aligned."
        )
    if (
        np.any(~np.isfinite(q))
        or np.any(q <= 0)
        or np.any(~np.isfinite(intensity))
        or np.any(~np.isfinite(base_sigma))
        or np.any(base_sigma <= 0)
    ):
        raise ValueError("Finite-object transform inputs contain invalid values.")
    sigma = base_sigma.copy()
    candidates = (
        np.array([settings.regularization], dtype=float)
        if settings.regularization is not None
        else np.logspace(-8, 2, 17)
    )
    scans = []
    best = None
    failures = []
    for value in candidates:
        try:
            current = _solve_ift(q, intensity, sigma, settings, float(value))
        except ValueError as exc:
            if settings.regularization is not None:
                raise
            failures.append(str(exc))
            continue
        scans.append(
            [float(value), float(current["gcv"]), float(current["effective_dof"])]
        )
        if best is None or float(current["gcv"]) < float(best["gcv"]):
            best = current
    if best is None:
        raise ValueError(
            "Positive regularized inverse transform did not converge for any "
            "regularization value; try a different Dmax."
        )
    for _ in range(2):
        slope = np.gradient(np.asarray(best["reconstructed_intensity"], dtype=float), q)
        sigma = np.sqrt(
            base_sigma**2
            + (slope * np.where(np.isfinite(dq) & (dq >= 0), dq, 0.0)) ** 2
        )
        best = _solve_ift(q, intensity, sigma, settings, float(best["regularization"]))
    best["regularization_scan"] = scans
    best["effective_uncertainty"] = sigma
    best["d_q_used"] = bool(np.any(dq > 0))
    return best


def scan_dmax(
    q_a_inv: np.ndarray,
    intensity_cm1: np.ndarray,
    uncertainty_cm1: np.ndarray,
    d_q_a_inv: np.ndarray,
    candidates_nm: np.ndarray,
    r_bins: int = 96,
    positivity: bool = True,
) -> dict[str, object]:
    rows = []
    best = None
    for dmax in np.asarray(candidates_nm, dtype=float):
        result = finite_object_ift(
            q_a_inv,
            intensity_cm1,
            uncertainty_cm1,
            d_q_a_inv,
            IFTSettings(float(dmax), r_bins, None, positivity),
        )
        rows.append(
            [float(dmax), float(result["gcv"]), float(result["regularization"])]
        )
        if best is None or float(result["gcv"]) < float(best["gcv"]):
            best = result
    assert best is not None
    best["dmax_scan"] = rows
    return best


def isotropic_correlation(
    q_a_inv: np.ndarray,
    intensity_cm1: np.ndarray,
    uncertainty_cm1: np.ndarray,
    d_q_a_inv: np.ndarray,
    r_max_nm: float,
    r_bins: int = 160,
    volume_fraction: float | None = None,
) -> dict[str, object]:
    q = np.asarray(q_a_inv, dtype=float)
    intensity = np.asarray(intensity_cm1, dtype=float)
    sigma = np.asarray(uncertainty_cm1, dtype=float)
    dq = np.asarray(d_q_a_inv, dtype=float)
    if (
        q.ndim != 1
        or intensity.shape != q.shape
        or sigma.shape != q.shape
        or dq.shape != q.shape
    ):
        raise ValueError("Correlation-transform arrays must be aligned.")
    if (
        q.size < 24
        or np.any(q <= 0)
        or np.any(np.diff(q) <= 0)
        or r_max_nm <= 0
        or not 48 <= r_bins <= 400
    ):
        raise ValueError("Correlation-transform domain is outside the qualified range.")
    if volume_fraction is not None and not 0 < volume_fraction < 1:
        raise ValueError(
            "Volume fraction must lie strictly between zero and one when supplied."
        )
    slope_q = np.gradient(intensity, q)
    effective_sigma = np.sqrt(
        sigma**2 + (slope_q * np.where(np.isfinite(dq) & (dq >= 0), dq, 0.0)) ** 2
    )
    r = np.linspace(0.0, float(r_max_nm), int(r_bins))
    taper = np.ones_like(q)
    tail = max(6, q.size // 8)
    taper[-tail:] = 0.5 * (1.0 + np.cos(np.linspace(0.0, math.pi, tail)))
    weights = _trapezoid_weights(q)
    kernel = np.sinc((q[:, None] * r[None, :] * 10.0) / math.pi)
    prefactor = (q**2 * weights * taper) / (2.0 * math.pi**2)
    raw = prefactor @ kernel
    corr = (prefactor * intensity) @ kernel
    if not np.isfinite(corr[0]) or abs(corr[0]) < 1e-30:
        raise ValueError(
            "Correlation transform has zero or invalid origin normalization."
        )
    gamma = corr / corr[0]
    jacobian = (prefactor[:, None] * kernel) / corr[0]
    variance = np.sum((jacobian * effective_sigma[:, None]) ** 2, axis=0)
    gamma_sigma = np.sqrt(np.maximum(variance, 0.0))
    positive = gamma > 0
    if np.count_nonzero(positive) >= 3:
        characteristic = float(np.trapezoid(np.where(positive, gamma, 0.0), r))
    else:
        characteristic = float("nan")
    specific_surface = None
    if volume_fraction is not None:
        count = min(7, r.size)
        derivative = float(np.polyfit(r[:count], gamma[:count], 1)[0])
        specific_surface = max(
            -4.0 * volume_fraction * (1.0 - volume_fraction) * derivative, 0.0
        )
    reconstructed = np.array(intensity, copy=True)
    return {
        "r_nm": r,
        "gamma_r": gamma,
        "gamma_sigma": gamma_sigma,
        "characteristic_length_nm": characteristic,
        "specific_surface_nm_inv": specific_surface,
        "volume_fraction": volume_fraction,
        "taper_points": int(tail),
        "effective_uncertainty": effective_sigma,
        "d_q_used": bool(np.any(dq > 0)),
        "reconstructed_intensity": reconstructed,
        "transform_origin_raw": float(corr[0]),
        "kernel_origin_check": float(raw[0]),
    }

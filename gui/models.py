from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from .sas import IntensityScale, ScatteringTechnique


@dataclass
class SASProfile:
    """A reduced one-dimensional SAS profile with probe-aware metadata."""

    name: str
    q: np.ndarray
    intensity: np.ndarray
    d_intensity: np.ndarray
    d_q: np.ndarray
    source_path: Path | None = None
    pressure_mpa: float | None = None
    temperature_c: float | None = None
    sld1_1e6_a2: float | None = None
    sld2_1e6_a2: float | None = None
    sld3_1e6_a2: float | None = None
    density1_g_cm3: float | None = None
    density2_g_cm3: float | None = None
    density3_g_cm3: float | None = None
    is_reference: bool = False
    analysis: ProfileAnalysis | None = None
    model_analysis: PDSPAnalysis | None = None
    technique: ScatteringTechnique | str = ScatteringTechnique.SANS
    intensity_scale: IntensityScale | str = IntensityScale.ABSOLUTE
    sample_metadata: dict[str, Any] = field(default_factory=dict)
    contrast_metadata: dict[str, Any] = field(default_factory=dict)
    acquisition_metadata: dict[str, Any] = field(default_factory=dict)
    wavelength_a: float | None = None
    xray_energy_kev: float | None = None
    source_provenance: str = "legacy/imported"
    reduction_state: str = "reduced_1d"

    def __post_init__(self) -> None:
        self.q = np.asarray(self.q, dtype=float)
        self.intensity = np.asarray(self.intensity, dtype=float)
        self.d_intensity = np.asarray(self.d_intensity, dtype=float)
        self.d_q = np.asarray(self.d_q, dtype=float)
        self.technique = ScatteringTechnique.parse(self.technique)
        self.intensity_scale = IntensityScale.parse(self.intensity_scale)
        sizes = {self.q.size, self.intensity.size, self.d_intensity.size, self.d_q.size}
        if len(sizes) != 1:
            raise ValueError("Q, intensity, dI, and dQ arrays must have equal length.")
        if self.q.ndim != 1:
            raise ValueError("SAS profile arrays must be one-dimensional.")
        if self.wavelength_a is not None and float(self.wavelength_a) <= 0:
            raise ValueError("Wavelength must be positive when supplied.")
        if self.xray_energy_kev is not None and float(self.xray_energy_kev) <= 0:
            raise ValueError("X-ray energy must be positive when supplied.")
        if self.technique is ScatteringTechnique.SANS and self.xray_energy_kev is not None:
            raise ValueError("X-ray energy is only valid for SAXS data.")

    @property
    def absolute_scale(self) -> bool | None:
        if self.intensity_scale is IntensityScale.ABSOLUTE:
            return True
        if self.intensity_scale is IntensityScale.RELATIVE:
            return False
        return None


SANSProfile = SASProfile


@dataclass
class AnalysisSettings:
    background_method: str = "porod_plus_constant"
    manual_background: float = 0.0
    cutoff_qmin: float | None = None
    cutoff_qmax: float | None = None
    background_qmin: float | None = None
    background_qmax: float | None = None
    guinier_qmin: float | None = None
    guinier_qmax: float | None = None
    fractal_qmin: float | None = None
    fractal_qmax: float | None = None
    porod_qmin: float | None = None
    porod_qmax: float | None = None
    porod_mode: str = "fixed_4"
    denoise_enabled: bool = False
    denoise_qmin: float | None = None
    denoise_qmax: float | None = None
    denoise_strength: float = 35.0
    clip_negative_for_invariant: bool = True
    phase2_expected_below_half: bool = True


@dataclass
class FitResult:
    success: bool
    message: str = ""
    values: dict[str, float] = field(default_factory=dict)
    statistics: dict[str, float | str] = field(default_factory=dict)
    covariance: list[list[float]] = field(default_factory=list)
    qmin: float | None = None
    qmax: float | None = None
    n_points: int = 0


@dataclass
class ProfileAnalysis:
    background: float
    corrected_intensity: np.ndarray
    q_guinier: float
    q_measured: float
    q_porod: float
    q_total: float
    guinier_fit: FitResult
    fractal_fit: FitResult
    porod_fit: FitResult
    background_uncertainty: float = float("nan")
    q_guinier_uncertainty: float = float("nan")
    q_measured_uncertainty: float = float("nan")
    q_porod_uncertainty: float = float("nan")
    q_total_uncertainty: float = float("nan")
    background_corrected_intensity: np.ndarray | None = None
    analysed_uncertainty: np.ndarray | None = None
    results: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)


@dataclass
class PDSPAnalysis:
    """Processed data, fitted PDSP curve, and size-resolved structural results."""

    model_name: str
    algorithm: str
    q: np.ndarray
    measured_intensity: np.ndarray
    processed_intensity: np.ndarray
    processed_uncertainty: np.ndarray
    effective_uncertainty: np.ndarray
    fitted_intensity: np.ndarray
    fitted_intensity_lower: np.ndarray
    fitted_intensity_upper: np.ndarray
    weighted_residuals: np.ndarray
    radius_nm: np.ndarray
    radius_edges_nm: np.ndarray
    number_probability: np.ndarray
    number_density_cm3: np.ndarray
    volume_fraction_bin: np.ndarray
    volume_fraction_lower: np.ndarray
    volume_fraction_upper: np.ndarray
    differential_volume_fraction_per_nm: np.ndarray
    logarithmic_volume_distribution: np.ndarray
    cumulative_volume_fraction: np.ndarray
    area_density_per_nm: np.ndarray
    logarithmic_area_distribution: np.ndarray
    cumulative_area_fraction: np.ndarray
    iq0_bin_cm1: np.ndarray
    background_cm1: float = 0.0
    background_uncertainty_cm1: float = float("nan")
    results: dict[str, Any] = field(default_factory=dict)
    statistics: dict[str, Any] = field(default_factory=dict)
    settings: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        array_fields = (
            "q",
            "measured_intensity",
            "processed_intensity",
            "processed_uncertainty",
            "effective_uncertainty",
            "fitted_intensity",
            "fitted_intensity_lower",
            "fitted_intensity_upper",
            "weighted_residuals",
            "radius_nm",
            "radius_edges_nm",
            "number_probability",
            "number_density_cm3",
            "volume_fraction_bin",
            "volume_fraction_lower",
            "volume_fraction_upper",
            "differential_volume_fraction_per_nm",
            "logarithmic_volume_distribution",
            "cumulative_volume_fraction",
            "area_density_per_nm",
            "logarithmic_area_distribution",
            "cumulative_area_fraction",
            "iq0_bin_cm1",
        )
        for name in array_fields:
            setattr(self, name, np.asarray(getattr(self, name), dtype=float))

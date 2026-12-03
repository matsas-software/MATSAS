"""Pressure-temperature porous-media systems with a gas-generic property layer.

Two physically different systems are provided:

* P-T sorption (``GAS_LAYER_ID``): gas-filled pores in a solid matrix.  Gas in the pore
  core is a free (bulk) phase at the state pressure and temperature; gas at the pore
  wall is an adsorbed layer whose thickness follows a reversible Langmuir-type
  isotherm, growing on pressurisation (adsorption) and shrinking on depressurisation
  (desorption).  There is no liquid in this system.
* P-T exsolution/dissolution (``FREE_GAS_ID``): a liquid-saturated pore space from
  which free-gas bubbles exsolve when pressure falls below the onset pressure and
  into which they dissolve again when pressure rises above it.

The gas is selectable.  Free-gas density comes from the Peng-Robinson equation of
state for the built-in gases, or per state from the sample's Properties table; a
"Custom" gas takes its scattering length densities from the Properties table only.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from numpy.polynomial.hermite import hermgauss

from .multicomponent_media import contrast_matrix
from .neutron_sld import calculate_neutron_sld
from .sas import ScatteringTechnique
from .xray_sld import calculate_xray_sld

FREE_GAS_ID = "free_gas_exsolution_population"
FREE_GAS_DISPLAY = "Free-Gas Exsolution/Dissolution Population"
GAS_LAYER_ID = "free_gas_sorbed_layer_matrix"
GAS_LAYER_DISPLAY = "Free-Gas plus Sorbed-Layer plus Matrix"
EOS_SOURCE_SUFFIX = "Peng-Robinson R2026.3"
USER_DENSITY_SOURCE = "Properties-table gas density"
USER_SLD_SOURCE = "Properties-table gas SLD"
CUSTOM_GAS = "Custom (SLDs from Properties)"
# Retained for projects and scripts written for the CO2-only release.
PROPERTY_SOURCE = f"CO2 {EOS_SOURCE_SUFFIX}"
PRESSURE_DOMAIN_MPA = (1.0e-4, 100.0)


@dataclass(frozen=True)
class GasRecord:
    name: str
    formula: str
    molar_mass_g_mol: float
    critical_temperature_k: float
    critical_pressure_mpa: float
    acentric_factor: float
    # Default adsorbed-phase density: liquid density at the normal boiling point
    # (triple-point liquid for CO2, which has no normal boiling point).  It is a
    # starting value that users replace with a measured or preferred value.
    sorbed_density_g_cm3: float
    note: str = ""


# Critical constants and acentric factors: NIST Chemistry WebBook / Poling, Prausnitz
# and O'Connell, The Properties of Gases and Liquids, 5th ed. (2001).
GASES: dict[str, GasRecord] = {
    record.name: record
    for record in (
        GasRecord("CO2", "CO2", 44.0095, 304.1282, 7.3773, 0.22394, 1.178),
        GasRecord("CH4", "CH4", 16.0425, 190.564, 4.5992, 0.01142, 0.4224),
        GasRecord(
            "CD4",
            "CD4",
            20.0676,
            190.564,
            4.5992,
            0.01142,
            0.528,
            "Critical constants of CH4 are used; sorbed density is CH4's scaled by molar mass.",
        ),
        GasRecord("N2", "N2", 28.0134, 126.192, 3.3958, 0.0372, 0.8061),
        GasRecord("Ar", "Ar", 39.948, 150.687, 4.863, -0.00219, 1.3954),
        GasRecord("H2", "H2", 2.01588, 33.145, 1.2964, -0.219, 0.07085),
        GasRecord("He", "He", 4.002602, 5.1953, 0.22832, -0.390, 0.1250),
        GasRecord("C2H6", "C2H6", 30.069, 305.322, 4.8722, 0.0995, 0.5446),
    )
}
GAS_OPTIONS = (*GASES, CUSTOM_GAS)


@dataclass(frozen=True)
class PTParameters:
    gas: str = "CO2"
    # Exsolution/dissolution: free-gas bubbles in a pore liquid below the onset pressure.
    onset_mpa: float = 2.4
    gas_fraction_slope: float = 0.035
    radius_onset_nm: float = 8.0
    radius_slope_nm_mpa: float = 4.0
    radius_cv: float = 0.20
    liquid_sld_1e6_a2: float = 6.0
    # Sorption: gas-filled pores with a free-gas core and an adsorbed wall layer.
    pore_radius_nm: float = 10.0
    pore_cv: float = 0.30
    pore_fraction: float = 0.05
    layer_capacity_nm: float = 0.8
    langmuir_pressure_mpa: float = 3.0
    sorbed_density_g_cm3: float = 0.0  # 0 = the selected gas's default
    # Shared matrix and background terms.
    matrix_sld_1e6_a2: float = 4.17
    matrix_scale_cm1: float = 0.02
    matrix_corr_nm: float = 25.0
    background_cm1: float = 0.001
    density_relative_uncertainty: float = 0.02


def gas_record(name: str) -> GasRecord | None:
    """Return the built-in gas record, or None for a custom gas."""

    text = str(name or "").strip()
    if text in GASES:
        return GASES[text]
    if text == CUSTOM_GAS or text.lower().startswith("custom"):
        return None
    raise ValueError(f"Unknown gas '{text}'. Choose one of: {', '.join(GAS_OPTIONS)}.")


def _check_state(pressure_mpa: float, temperature_k: float) -> None:
    if not PRESSURE_DOMAIN_MPA[0] <= pressure_mpa <= PRESSURE_DOMAIN_MPA[1]:
        raise ValueError(
            f"Pressure {pressure_mpa:g} MPa is outside the equation-of-state domain "
            f"{PRESSURE_DOMAIN_MPA[0]:g}-{PRESSURE_DOMAIN_MPA[1]:g} MPa."
        )
    if not temperature_k > 0:
        raise ValueError("Temperature must be above 0 K.")


def gas_density_pr_g_cm3(gas: str, pressure_mpa: float, temperature_k: float) -> float:
    """Peng-Robinson density of a pure gas; the stable (lowest-Gibbs-energy) root is used."""

    record = gas_record(gas)
    if record is None:
        raise ValueError(
            "A custom gas has no equation of state; enter its density or SLD in the Properties table."
        )
    _check_state(pressure_mpa, temperature_k)
    r = 8.314462618
    tc = record.critical_temperature_k
    pc = record.critical_pressure_mpa * 1e6
    omega = record.acentric_factor
    p = pressure_mpa * 1e6
    k = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
    alpha = (1 + k * (1 - math.sqrt(temperature_k / tc))) ** 2
    a = 0.45724 * r * r * tc * tc / pc * alpha
    b = 0.07780 * r * tc / pc
    A = a * p / (r * r * temperature_k**2)
    B = b * p / (r * temperature_k)
    roots = np.roots([1.0, -(1 - B), A - 3 * B * B - 2 * B, -(A * B - B * B - B**3)])
    real = sorted(float(z.real) for z in roots if abs(z.imag) < 1e-9 and z.real > B)
    if not real:
        raise ValueError(f"{record.name} cubic equation has no admissible compressibility root.")
    s2 = math.sqrt(2.0)

    def ln_fugacity_coefficient(z: float) -> float:
        return (
            z
            - 1
            - math.log(z - B)
            - A / (2 * s2 * B) * math.log((z + (1 + s2) * B) / (z + (1 - s2) * B))
        )

    z = min(real, key=ln_fugacity_coefficient)
    return p * record.molar_mass_g_mol * 1e-3 / (z * r * temperature_k) / 1000.0


def co2_density_pr_g_cm3(pressure_mpa: float, temperature_k: float) -> float:
    return gas_density_pr_g_cm3("CO2", pressure_mpa, temperature_k)


def gas_sld_1e6_a2(
    gas: str, density_g_cm3: float, technique: ScatteringTechnique | str = ScatteringTechnique.SANS
) -> float:
    record = gas_record(gas)
    if record is None:
        raise ValueError("A custom gas needs its SLD in the Properties table.")
    if density_g_cm3 < 0:
        raise ValueError("Gas density cannot be negative.")
    if ScatteringTechnique.parse(technique) is ScatteringTechnique.SANS:
        return float(calculate_neutron_sld(record.formula, density_g_cm3).sld_1e6_a2)
    return float(calculate_xray_sld(record.formula, density_g_cm3).sld_1e6_a2)


def co2_neutron_sld_1e6_a2(density_g_cm3: float) -> float:
    return gas_sld_1e6_a2("CO2", density_g_cm3, ScatteringTechnique.SANS)


def co2_xray_sld_1e6_a2(density_g_cm3: float) -> float:
    return gas_sld_1e6_a2("CO2", density_g_cm3, ScatteringTechnique.SAXS)


def co2_sld_1e6_a2(density_g_cm3: float) -> float:
    return co2_neutron_sld_1e6_a2(density_g_cm3)


def evaluate_properties(
    pressure_mpa: float,
    temperature_k: float,
    relative_uncertainty: float = 0.02,
    technique: ScatteringTechnique | str = ScatteringTechnique.SANS,
    density_override_g_cm3: float | None = None,
    gas: str = "CO2",
    sld_override_1e6_a2: float | None = None,
) -> dict[str, float | str | None]:
    """Free-gas density and SLD at one state.

    Precedence: a Properties-table SLD, then a Properties-table density, then the
    Peng-Robinson density of the selected gas.
    """

    if relative_uncertainty < 0:
        raise ValueError("Property uncertainty cannot be negative.")
    probe = ScatteringTechnique.parse(technique)
    record = gas_record(gas)
    gas_name = record.name if record is not None else CUSTOM_GAS
    rho: float | None
    if sld_override_1e6_a2 is not None:
        sld = float(sld_override_1e6_a2)
        rho = None if density_override_g_cm3 is None else float(density_override_g_cm3)
        source = USER_SLD_SOURCE
    else:
        if density_override_g_cm3 is not None:
            rho = float(density_override_g_cm3)
            if not np.isfinite(rho) or rho <= 0 or rho > 2.0:
                raise ValueError("Gas density must be between 0 and 2 g/cm³.")
            source = USER_DENSITY_SOURCE
        else:
            if record is None:
                raise ValueError(
                    "A custom gas needs its SLD (or density) for every state in the Properties table."
                )
            rho = gas_density_pr_g_cm3(gas_name, pressure_mpa, temperature_k)
            source = f"{gas_name} {EOS_SOURCE_SUFFIX}"
        if record is None:
            raise ValueError("A custom gas needs its SLD in the Properties table.")
        sld = gas_sld_1e6_a2(gas_name, rho, probe)
    return {
        "gas": gas_name,
        "pressure_mpa": pressure_mpa,
        "temperature_k": temperature_k,
        "gas_density_g_cm3": rho,
        "gas_sld_1e6_a2": sld,
        "scattering_technique": probe.value,
        "contrast_definition": (
            "neutron coherent scattering-length density"
            if probe is ScatteringTechnique.SANS
            else "X-ray electron-density scattering-length density"
        ),
        "density_sigma_g_cm3": None if rho is None else rho * relative_uncertainty,
        "sld_sigma_1e6_a2": abs(sld) * relative_uncertainty,
        "source": source,
    }


def sorbed_phase_sld_1e6_a2(
    p: PTParameters,
    technique: ScatteringTechnique | str = ScatteringTechnique.SANS,
    density_override_g_cm3: float | None = None,
    sld_override_1e6_a2: float | None = None,
) -> tuple[float, float | None]:
    """SLD and density of the adsorbed phase (Properties SLD, Properties density, then panel)."""

    if sld_override_1e6_a2 is not None:
        return float(sld_override_1e6_a2), density_override_g_cm3
    record = gas_record(p.gas)
    if record is None:
        raise ValueError("A custom gas needs the sorbed-phase SLD (SLD₃) in the Properties table.")
    rho = density_override_g_cm3
    if rho is None:
        rho = p.sorbed_density_g_cm3 if p.sorbed_density_g_cm3 > 0 else record.sorbed_density_g_cm3
    if rho <= 0:
        raise ValueError("Sorbed-phase density must be positive.")
    return gas_sld_1e6_a2(record.name, rho, technique), float(rho)


def _sphere_amp(x):
    x = np.asarray(x, float)
    out = np.ones_like(x)
    m = np.abs(x) > 1e-4
    z = x[m]
    out[m] = 3 * (np.sin(z) - z * np.cos(z)) / z**3
    zz = x[~m]
    out[~m] = 1 - zz**2 / 10 + zz**4 / 280
    return out


def _lognormal_nodes(median_nm: float, cv: float, n: int = 28):
    if median_nm <= 0 or not 0 <= cv <= 0.6:
        raise ValueError("Distribution median or width is outside its qualified range.")
    if cv == 0:
        return np.array([median_nm]), np.array([1.0])
    sigma = math.sqrt(math.log1p(cv * cv))
    x, w = hermgauss(n)
    r = np.exp(math.log(median_nm) + math.sqrt(2) * sigma * x)
    return r, w / math.sqrt(math.pi)


def sphere_population(q_a_inv, median_nm, cv, volume_fraction, contrast_1e6_a2):
    q = np.asarray(q_a_inv, float)
    r, w = _lognormal_nodes(median_nm, cv)
    ra = r * 10
    v = 4 * math.pi / 3 * ra**3
    amp = _sphere_amp(q[:, None] * ra[None, :])
    mean_v = float(np.sum(w * v))
    kernel = np.sum(w[None, :] * v[None, :] ** 2 * amp**2, axis=1) / mean_v
    dr = contrast_1e6_a2 * 1e-6
    return volume_fraction * dr * dr * kernel * 1e8, r, w


def shell_population(
    q_a_inv,
    wall_radius_nm,
    median_thickness_nm,
    cv,
    volume_fraction,
    shell_sld,
    matrix_sld,
):
    q = np.asarray(q_a_inv, float)
    t, w = _lognormal_nodes(median_thickness_nm, cv)
    core = wall_radius_nm * 10
    outer = (wall_radius_nm + t) * 10
    vc = 4 * math.pi / 3 * core**3
    vo = 4 * math.pi / 3 * outer**3
    vs = vo - vc
    fo = _sphere_amp(q[:, None] * outer[None, :])
    fc = _sphere_amp(q * core)
    amp = (shell_sld - matrix_sld) * 1e-6 * (vo[None, :] * fo - vc * fc[:, None])
    kernel = np.sum(w[None, :] * amp**2, axis=1) / max(float(np.sum(w * vs)), 1e-30)
    return volume_fraction * kernel * 1e8, t, w


def sorbed_thickness_nm(pressure_mpa: float, p: PTParameters) -> float:
    """Reversible Langmuir-type layer thickness: t = t_max P / (P_L + P)."""

    pressure = max(float(pressure_mpa), 0.0)
    if p.layer_capacity_nm <= 0:
        return 0.0
    if p.langmuir_pressure_mpa <= 0:
        raise ValueError("Langmuir pressure must be positive.")
    return p.layer_capacity_nm * pressure / (p.langmuir_pressure_mpa + pressure)


def sorption_pore_population(
    q_a_inv,
    p: PTParameters,
    thickness_nm: float,
    free_gas_sld: float,
    sorbed_sld: float,
):
    """Polydisperse spherical pores with a free-gas core and an adsorbed wall layer.

    Each pore of radius R holds an adsorbed shell of thickness t (capped at 0.95 R)
    around a free-gas core of radius R - t, embedded in the matrix.
    """

    q = np.asarray(q_a_inv, float)
    r, w = _lognormal_nodes(p.pore_radius_nm, p.pore_cv)
    t = np.minimum(thickness_nm, 0.95 * r)
    outer = r * 10
    core = (r - t) * 10
    vo = 4 * math.pi / 3 * outer**3
    vc = 4 * math.pi / 3 * core**3
    amp = (sorbed_sld - p.matrix_sld_1e6_a2) * 1e-6 * vo[None, :] * _sphere_amp(
        q[:, None] * outer[None, :]
    ) + (free_gas_sld - sorbed_sld) * 1e-6 * vc[None, :] * _sphere_amp(
        q[:, None] * core[None, :]
    )
    mean_vo = float(np.sum(w * vo))
    intensity = p.pore_fraction * np.sum(w[None, :] * amp**2, axis=1) / mean_vo * 1e8
    sorbed_fraction = p.pore_fraction * float(np.sum(w * (vo - vc))) / mean_vo
    free_fraction = p.pore_fraction - sorbed_fraction
    return intensity, r, w, sorbed_fraction, free_fraction


def state_values(pressure_mpa: float, p: PTParameters) -> dict[str, float]:
    drive = max(p.onset_mpa - pressure_mpa, 0.0)
    gas = min(max(p.gas_fraction_slope * drive, 0), 0.45)
    radius = max(p.radius_onset_nm + p.radius_slope_nm_mpa * drive, 0.05)
    return {
        "drive_mpa": drive,
        "gas_fraction": gas,
        "bubble_median_nm": radius,
        "layer_median_nm": sorbed_thickness_nm(pressure_mpa, p)
        if p.layer_capacity_nm > 0 and p.langmuir_pressure_mpa > 0
        else 0.0,
    }


def _matrix_term(q, p: PTParameters):
    return p.matrix_scale_cm1 / (1 + (q * p.matrix_corr_nm * 10) ** 2) ** 2


def pt_intensity(
    q_a_inv,
    pressure_mpa,
    temperature_k,
    model_id,
    p: PTParameters,
    technique: ScatteringTechnique | str = ScatteringTechnique.SANS,
    co2_density_g_cm3: float | None = None,
    *,
    gas_density_g_cm3: float | None = None,
    gas_sld_override_1e6_a2: float | None = None,
    sorbed_density_override_g_cm3: float | None = None,
    sorbed_sld_override_1e6_a2: float | None = None,
):
    if gas_density_g_cm3 is None:
        gas_density_g_cm3 = co2_density_g_cm3
    props = evaluate_properties(
        pressure_mpa,
        temperature_k,
        p.density_relative_uncertainty,
        technique,
        density_override_g_cm3=gas_density_g_cm3,
        gas=p.gas,
        sld_override_1e6_a2=gas_sld_override_1e6_a2,
    )
    gas_sld = float(props["gas_sld_1e6_a2"])
    q = np.asarray(q_a_inv, float)
    matrix = _matrix_term(q, p)
    if model_id == GAS_LAYER_ID:
        sorbed_sld, sorbed_rho = sorbed_phase_sld_1e6_a2(
            p, technique, sorbed_density_override_g_cm3, sorbed_sld_override_1e6_a2
        )
        thickness = sorbed_thickness_nm(pressure_mpa, p)
        pores, r, w, sorbed_fraction, free_fraction = sorption_pore_population(
            q, p, thickness, gas_sld, sorbed_sld
        )
        total = pores + matrix + p.background_cm1
        gas_rho = props["gas_density_g_cm3"]
        excess = (
            None
            if sorbed_rho is None or gas_rho is None
            else sorbed_fraction * (float(sorbed_rho) - float(gas_rho))
        )
        return total, {
            "pore_intensity_cm1": pores,
            "free_gas_intensity_cm1": np.zeros_like(q),
            "sorbed_layer_intensity_cm1": pores,
            "matrix_intensity_cm1": matrix,
            "property_state": props,
            "sorbed_sld_1e6_a2": sorbed_sld,
            "sorbed_density_g_cm3": sorbed_rho,
            "contrast_matrix_a4": contrast_matrix((p.matrix_sld_1e6_a2, gas_sld, sorbed_sld)),
            "sorbed_layer_thickness_nm": thickness,
            "layer_median_nm": thickness,
            "sorbed_volume_fraction": sorbed_fraction,
            "free_gas_fraction": free_fraction,
            "excess_sorbed_mass_g_cm3": excess,
            "pore_radius_nodes_nm": r,
            "pore_radius_weights": w,
            "bubble_radius_nodes_nm": r,
            "bubble_radius_weights": w,
            "layer_thickness_nodes_nm": np.array([thickness]),
            "layer_thickness_weights": np.array([1.0]),
            "sorption_state": "adsorbed layer present" if thickness > 0 else "no adsorbed layer",
        }
    if model_id != FREE_GAS_ID:
        raise ValueError("Unknown pressure-temperature model.")
    sv = state_values(pressure_mpa, p)
    free, r, w = sphere_population(
        q,
        sv["bubble_median_nm"],
        p.radius_cv,
        sv["gas_fraction"],
        gas_sld - p.liquid_sld_1e6_a2,
    )
    total = free + matrix + p.background_cm1
    cm = contrast_matrix((p.matrix_sld_1e6_a2, p.liquid_sld_1e6_a2, gas_sld))
    return total, {
        "free_gas_intensity_cm1": free,
        "sorbed_layer_intensity_cm1": np.zeros_like(q),
        "matrix_intensity_cm1": matrix,
        "property_state": props,
        "contrast_matrix_a4": cm,
        "free_gas_fraction": sv["gas_fraction"],
        "bubble_median_nm": sv["bubble_median_nm"],
        "bubble_radius_nodes_nm": r,
        "bubble_radius_weights": w,
        "layer_thickness_nodes_nm": np.array([0.0]),
        "layer_thickness_weights": np.array([1.0]),
        "exsolution_active": bool(sv["gas_fraction"] > 0),
    }


def series_diagnostics(
    pressures: list[float], values: list[float], increasing: bool = False
) -> dict[str, object]:
    """Path diagnostics for a pressure series.

    ``values`` is the free-gas fraction (exsolution/dissolution, expected to fall as
    pressure rises) or the sorbed amount (sorption, expected to rise with pressure).
    """

    p = np.asarray(pressures, float)
    f = np.asarray(values, float)
    order = np.argsort(p)
    steps = np.diff(f[order])
    monotonic = bool(np.all(steps >= -1e-8) if increasing else np.all(steps <= 1e-8))
    turns = (
        np.where(np.sign(np.diff(p))[1:] != np.sign(np.diff(p))[:-1])[0] + 1
        if len(p) > 2
        else np.array([], int)
    )
    return {
        "monotonic_with_pressure": monotonic,
        "path_reversals": len(turns),
        "hysteresis_flag": bool(len(turns) > 0 and not monotonic),
    }


def parse_co2_density_entry(text: str) -> dict[float, float] | float | None:
    """Parse the gas-density entry of projects saved before per-state Properties densities.

    Blank = equation of state, one number = every state, or comma/semicolon-separated
    ``pressure_MPa:density`` pairs for a pressure series."""

    raw = str(text or "").strip()
    if not raw:
        return None
    if ":" not in raw:
        value = float(raw)
        if not np.isfinite(value) or value <= 0 or value > 2.0:
            raise ValueError("Gas density must be between 0 and 2 g/cm³.")
        return value
    table: dict[float, float] = {}
    for item in raw.replace(";", ",").split(","):
        item = item.strip()
        if not item:
            continue
        if ":" not in item:
            raise ValueError("Use pressure:density pairs, e.g. 8:0.42, 10:0.63.")
        pressure_text, density_text = item.split(":", 1)
        pressure, density = float(pressure_text), float(density_text)
        if not np.isfinite(density) or density <= 0 or density > 2.0:
            raise ValueError("Gas density must be between 0 and 2 g/cm³.")
        table[pressure] = density
    if not table:
        return None
    return table


def co2_density_for_state(
    entry: dict[float, float] | float | None, pressure_mpa: float
) -> float | None:
    if entry is None or isinstance(entry, float):
        return entry
    for pressure, density in entry.items():
        if abs(pressure - float(pressure_mpa)) <= 1e-6 * max(1.0, abs(pressure)):
            return density
    raise ValueError(
        f"No gas density was given for the {pressure_mpa:g} MPa dataset."
    )

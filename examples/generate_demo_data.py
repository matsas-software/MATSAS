from __future__ import annotations

import math
from pathlib import Path

import numpy as np

TWO_PI_SQUARED = 2.0 * math.pi**2
OUTPUT = Path(__file__).with_name("demo_data")


def profile_from_invariant(
    invariant_a4: float, xi_a: float = 100.0, background: float = 0.02
):
    q = np.geomspace(5.0e-4, 0.5, 600)
    i0 = (invariant_a4 / 1.0e-8) * 4.0 * xi_a**3 / math.pi
    coherent = i0 / (1.0 + (q * xi_a) ** 2) ** 2
    intensity = coherent + background
    d_i = np.maximum(0.01 * intensity, 1.0e-5)
    d_q = 0.02 * q
    return np.column_stack((q, intensity, d_i, d_q))


def two_phase_invariant(phi1: float, phi2: float, rho1: float, rho2: float) -> float:
    return TWO_PI_SQUARED * phi1 * phi2 * (rho1 - rho2) ** 2


def three_phase_invariant(
    phi1: float, phi2: float, phi3: float, rho1: float, rho2: float, rho3: float
) -> float:
    return TWO_PI_SQUARED * (
        phi1 * phi2 * (rho1 - rho2) ** 2
        + phi1 * phi3 * (rho1 - rho3) ** 2
        + phi2 * phi3 * (rho2 - rho3) ** 2
    )


def save(name: str, data: np.ndarray) -> None:
    np.savetxt(
        OUTPUT / name,
        data,
        delimiter=",",
        header="Q_A-1,I_cm-1,dI_cm-1,dQ_A-1",
        comments="",
    )


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    phi1 = 0.78
    phi_pore = 0.22
    rho1 = 4.17e-6
    rho_air = 0.0
    q_ref = two_phase_invariant(phi1, phi_pore, rho1, rho_air)
    save("sandstone_dry_reference.csv", profile_from_invariant(q_ref))

    rho_solution = 6.20e-6
    rho_gas = 0.30e-6
    rows = []
    for pressure, phi3 in ((2.4, 0.02), (1.5, 0.06), (0.7, 0.10)):
        phi2 = phi_pore - phi3
        q_total = three_phase_invariant(phi1, phi2, phi3, rho1, rho_solution, rho_gas)
        name = f"sandstone_{pressure:g}MPa.csv"
        save(name, profile_from_invariant(q_total))
        rows.append((Path(name).stem, pressure, 50.0, 4.17, 6.20, 0.30))

    np.savetxt(
        OUTPUT / "three_phase_metadata.csv",
        np.asarray(rows, dtype=object),
        fmt="%s",
        delimiter=",",
        header="name,pressure_MPa,temperature_C,SLD1,SLD2,SLD3",
        comments="",
    )


if __name__ == "__main__":
    main()

from __future__ import annotations

from pathlib import Path

from gui.porous_registry import families, models_for_family

ROOT = Path(__file__).resolve().parents[1]

EQUATIONS = {
    "ra_pdsp": "I(q)=integral n(R) (Delta rho V)^2 P_sphere(q,R) dR + B, with the sealed analytical population treatment.",
    "pdsp": "I(q)=sum_j n_j (Delta rho V_j)^2 P_sphere(q,R_j) + B.",
    "polydisperse_spheroid": "I(q)=sum_j n_j (Delta rho V_j)^2 <|F_spheroid(q,orientation)|^2> + B.",
    "polydisperse_cylinder": "I(q)=sum_j n_j (Delta rho V_j)^2 <|F_cylinder(q,orientation)|^2> + B.",
    "polydisperse_triaxial_ellipsoid": "I(q)=sum_j n_j (Delta rho V_j)^2 <|F_triaxial(q,orientation)|^2> + B.",
    "finite_shale_pore": "I(q)=sum_j n_j (Delta rho V_j)^2 <prod_k sinc^2(q_k L_k/2)> + B.",
    "dab_random_correlation": "I(q)=I(0)/[1+(q xi)^2]^2 + B; gamma(r)=exp(-r/xi).",
    "gaussian_random_correlation": "I(q)=I(0) exp[-(q xi)^2/4] + B; gamma(r)=exp[-(r/xi)^2].",
    "finite_surface_fractal": "Finite-correlation surface-fractal spectrum with 2<=Ds<3 and explicit lower/upper structural cutoffs.",
    "diffuse_interface_porod": "Finite-domain Porod spectrum multiplied by Gaussian interface damping exp[-(q sigma)^2].",
    "mass_fractal": "I(q)=A P_primary(q) S_f(q;Dm,xi)+B using the finite-correlation mass-fractal transform.",
    "combined_mass_surface_fractal": "I(q)=A[1+q^2 a]^(-Dm/2)[1+q^2 b]^(-(6-Ds-Dm)/2)+B.",
    "multilevel_unified": "I(q)=sum_l {G_l exp[-q^2 Rg_l^2/3] + B_l exp[-q^2 Rg_(l+1)^2/3] [erf(q Rg_l/sqrt(6))^3/q]^P_l}+B.",
    "teubner_strey": "I(q)=A a2/(a2+c1 q^2+c2 q^4)+B with coefficient constraints tied to correlation length and periodicity.",
    "broad_correlation_peak": "Qualified empirical broad-peak term plus q^-4 tail, with explicit peak/correlation scales and restricted domain.",
    "polydisperse_core_shell_sphere": "I(q)=population average of |(rho_c-rho_s)V_c F_c+(rho_s-rho_m)V_o F_o|^2 plus B.",
    "polydisperse_core_shell_spheroid": "Orientation and population average of the core-shell spheroid amplitude squared plus B.",
    "polydisperse_core_shell_cylinder": "Orientation and population average of the core-shell cylinder amplitude squared plus B.",
    "single_lamella": "I(q)=scale 2 pi Delta rho^2 t sinc^2(qt/2)/q^2 + B under the infinite in-plane convention.",
    "finite_slit_pore_stack": "I(q)=P_lamella(q) S_N(q;d,N,disorder)+B with a finite coherent stack factor.",
    "paracrystalline_stack": "I(q)=P_lamella(q) S_para(q;d,N,disorder)+B.",
    "caille_stack": "I(q)=P_lamella(q) S_Caille(q;d,N,eta)+B within the qualified fluctuation domain.",
    "hard_sphere_sq": "I(q)=scale P_sphere(q) S_HS(q;phi,R_eff)+B using the Percus-Yevick hard-sphere structure factor.",
    "sticky_hard_sphere_sq": "I(q)=scale P_sphere(q) S_sticky(q)+B using the qualified adhesive hard-sphere closure.",
    "square_well_sq": "I(q)=scale P_sphere(q) S_SW(q)+B in the declared low-density shallow-attraction domain.",
    "screened_charge_rpa_sq": "I(q)=scale P_sphere(q) S_ref-RPA(q;charge,screening)+B; this is not Hayter-MSA.",
    "reference_multicomponent_correlation": "Qinv=2 pi^2 sum_(i<j) phi_i phi_j (rho_i-rho_j)^2 with constrained composition roots and a DAB correlation spectrum.",
    "joint_contrast_correlation": "Multiple contrast datasets share structural correlation parameters while retaining dataset-specific contrast, scale, and background terms.",
    "free_gas_exsolution_population": "I(q,P,T)=I_free(q;phi_g(P),R_g(P),rho_g(P,T))+I_matrix(q)+B with persisted state properties.",
    "free_gas_sorbed_layer_matrix": "I(q,P,T)=phi_p <[(rho_s-rho_m)V_R F(qR)+(rho_g(P,T)-rho_s)V_c F(q(R-t))]^2>/<V_R>+I_matrix(q)+B, t(P)=t_max P/(P_L+P).",
    "bounded_composition": "I(q)=sum_k s_k I_k(q)+B with typed compatible nodes, deterministic order, explicit unit-compatible links, and bounded complexity.",
    "finite_object_ift": "I(q)=4 pi integral_0^Dmax p(r) sinc(qr) dr; p(r) is recovered by regularized weighted inversion with zero endpoints.",
    "isotropic_correlation_transform": "gamma(r) proportional to integral q^2 I(q) sinc(qr) dq and is normalized by gamma(0); specific surface is assumption-gated.",
}

REFERENCES = {
    "pdsp": "sealed MATSAS finite-geometry qualification",
    "random_correlation": "Debye-Anderson-Brumberger and Gaussian correlation transforms",
    "interface_model": "finite-cutoff fractal / diffuse-interface Porod qualification evidence",
    "aggregate_fractal": "finite-correlation mass-fractal and combined-fractal qualification evidence",
    "hierarchical": "Beaucage unified scattering; Teubner-Strey; qualified broad-correlation-peak prior-art audit",
    "core_shell": "published sphere/spheroid/cylinder core-shell amplitudes and direct orientation quadrature",
    "layered": "lamellar, finite-stack, paracrystalline and validity-restricted Caille formulations",
    "interaction": "qualified hard, adhesive, square-well and screened-charge structure-factor references",
    "multicomponent": "multicomponent invariant algebra and reference-assisted contrast constraints",
    "pt_system": "gas-generic Peng-Robinson property source (CO2, CH4, CD4, N2, Ar, H2, He, C2H6) or per-state Properties values, plus sealed finite-geometry scattering kernels",
    "composite": "exact reductions to sealed standalone component kernels",
    "realspace": "isotropic Fourier-transform identities and analytical sphere / exponential-correlation oracles",
}

LIMITS = {
    "pdsp": "Isotropic or orientation-averaged finite homogeneous populations; no new 2D anisotropy workflow.",
    "random_correlation": "Statistical correlation scale is not a unique pore radius or morphology.",
    "interface_model": "Interpretation requires Q support across the declared finite structural window.",
    "aggregate_fractal": "Multiple fractal regimes require scale separation and identifiability evidence.",
    "hierarchical": "Structural levels are phenomenological unless independently constrained.",
    "core_shell": "Independent size/thickness distributions are restricted by identifiability gates.",
    "layered": "Layer thickness, aperture, spacing and disorder require sufficient observable orders.",
    "interaction": "P(q)S(q) coupling is restricted to declared compatible nodes and approximation domains.",
    "multicomponent": "One 1D contrast curve does not uniquely determine all pairwise morphology.",
    "pt_system": "Built-in PR properties are versioned engineering state estimates; thermodynamic and scattering evidence remain separate.",
    "composite": "At most five typed components; not a free-form equation editor.",
    "realspace": "Finite-object p(r) and statistical correlation assumptions are separated; chord-length/interface-distance inversion is omitted.",
}


def main() -> None:
    lines = [
        "# MATSAS Porous-Media Model Inventory R2026.3.16",
        "",
        "This inventory records the public porous-media model families, mathematical form, units, validity contract, reference basis, reductions, known limitations, and migration behavior of the current R2026.3.16 SANS/SAXS release.",
        "",
    ]
    for family in families():
        lines += [f"## {family.display_name}", "", family.provenance, ""]
        for model in models_for_family(family.display_name):
            units = ", ".join(f"{key}: {value}" for key, value in model.units.items())
            lines += [
                f"### {model.display_name}",
                "",
                f"- Registry ID: `{model.model_id}`",
                f"- Mathematical form: {EQUATIONS.get(model.model_id, model.provenance)}",
                f"- Units: {units}",
                f"- Validity: {model.validity_domain}",
                f"- Reference basis: {REFERENCES.get(model.engine, model.provenance)}",
                "- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.",
                f"- Known limitation: {LIMITS.get(model.engine, 'Use only inside the registered validity and identifiability contract.')}",
                "- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.",
                "",
            ]
    lines += [
        "## Cross-family release contract",
        "",
        "All models publish through the common analysis/result schema while retaining family-specific arrays and diagnostics. dI and dQ dispositions, fit or transform settings, warnings, provenance, uncertainty evidence, and completed arrays are persisted. Old projects without a family field migrate to Pores and Particles. Existing family/model states migrate by registry alias without silent parameter reinterpretation.",
        "",
        "The release remains scoped to isotropic or sector-averaged SAS data. A full orientation-resolved 2D anisotropy workflow is outside this release.",
        "",
    ]
    (ROOT / "MODEL_INVENTORY_R2026_2.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()

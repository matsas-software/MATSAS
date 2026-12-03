# MATSAS Porous-Media Model Inventory R2026.3.16

This inventory records the public porous-media model families, mathematical form, units, validity contract, reference basis, reductions, known limitations, and migration behavior of the current R2026.3.16 SANS/SAXS release.

## Pores and Particles

Qualified finite homogeneous pore and inclusion population models.

### Rezaeyan Analytical Polydisperse Sphere — RA-PDSP

- Registry ID: `ra_pdsp`
- Mathematical form: I(q)=integral n(R) (Delta rho V)^2 P_sphere(q,R) dR + B, with the sealed analytical population treatment.
- Units: q: A^-1, size: nm, intensity: cm^-1
- Validity: Positive finite Q and size; geometry-specific bounds are enforced by the sealed kernel.
- Reference basis: sealed MATSAS finite-geometry qualification
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Isotropic or orientation-averaged finite homogeneous populations; no new 2D anisotropy workflow.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Polydisperse Sphere — PDSP

- Registry ID: `pdsp`
- Mathematical form: I(q)=sum_j n_j (Delta rho V_j)^2 P_sphere(q,R_j) + B.
- Units: q: A^-1, size: nm, intensity: cm^-1
- Validity: Positive finite Q and size; geometry-specific bounds are enforced by the sealed kernel.
- Reference basis: sealed MATSAS finite-geometry qualification
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Isotropic or orientation-averaged finite homogeneous populations; no new 2D anisotropy workflow.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Polydisperse Spheroid

- Registry ID: `polydisperse_spheroid`
- Mathematical form: I(q)=sum_j n_j (Delta rho V_j)^2 <|F_spheroid(q,orientation)|^2> + B.
- Units: q: A^-1, size: nm, intensity: cm^-1
- Validity: Positive finite Q and size; geometry-specific bounds are enforced by the sealed kernel.
- Reference basis: sealed MATSAS finite-geometry qualification
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Isotropic or orientation-averaged finite homogeneous populations; no new 2D anisotropy workflow.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Polydisperse Cylinder

- Registry ID: `polydisperse_cylinder`
- Mathematical form: I(q)=sum_j n_j (Delta rho V_j)^2 <|F_cylinder(q,orientation)|^2> + B.
- Units: q: A^-1, size: nm, intensity: cm^-1
- Validity: Positive finite Q and size; geometry-specific bounds are enforced by the sealed kernel.
- Reference basis: sealed MATSAS finite-geometry qualification
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Isotropic or orientation-averaged finite homogeneous populations; no new 2D anisotropy workflow.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Polydisperse Triaxial Ellipsoid

- Registry ID: `polydisperse_triaxial_ellipsoid`
- Mathematical form: I(q)=sum_j n_j (Delta rho V_j)^2 <|F_triaxial(q,orientation)|^2> + B.
- Units: q: A^-1, size: nm, intensity: cm^-1
- Validity: Positive finite Q and size; geometry-specific bounds are enforced by the sealed kernel.
- Reference basis: sealed MATSAS finite-geometry qualification
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Isotropic or orientation-averaged finite homogeneous populations; no new 2D anisotropy workflow.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Polydisperse Rectangular Prism — Finite Shale Pore

- Registry ID: `finite_shale_pore`
- Mathematical form: I(q)=sum_j n_j (Delta rho V_j)^2 <prod_k sinc^2(q_k L_k/2)> + B.
- Units: q: A^-1, size: nm, intensity: cm^-1
- Validity: Positive finite Q and size; geometry-specific bounds are enforced by the sealed kernel.
- Reference basis: sealed MATSAS finite-geometry qualification
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Isotropic or orientation-averaged finite homogeneous populations; no new 2D anisotropy workflow.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Random Two-Phase Media

Statistically homogeneous porous media described by two-point correlation functions.

### Random Two-Phase Correlation — DAB

- Registry ID: `dab_random_correlation`
- Mathematical form: I(q)=I(0)/[1+(q xi)^2]^2 + B; gamma(r)=exp(-r/xi).
- Units: q: A^-1, correlation_length: nm, intensity: cm^-1
- Validity: Positive finite correlation length; 0 <= volume fraction <= 1 in absolute mode.
- Reference basis: Debye-Anderson-Brumberger and Gaussian correlation transforms
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Statistical correlation scale is not a unique pore radius or morphology.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Gaussian Random Correlation

- Registry ID: `gaussian_random_correlation`
- Mathematical form: I(q)=I(0) exp[-(q xi)^2/4] + B; gamma(r)=exp[-(r/xi)^2].
- Units: q: A^-1, correlation_length: nm, intensity: cm^-1
- Validity: Positive finite correlation length; 0 <= volume fraction <= 1 in absolute mode.
- Reference basis: Debye-Anderson-Brumberger and Gaussian correlation transforms
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Statistical correlation scale is not a unique pore radius or morphology.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Fractal Interfaces and Aggregates

Finite-domain rough and diffuse pore-solid interface models.

### Finite-Domain Surface Fractal

- Registry ID: `finite_surface_fractal`
- Mathematical form: Finite-correlation surface-fractal spectrum with 2<=Ds<3 and explicit lower/upper structural cutoffs.
- Units: q: A^-1, length: nm, intensity: cm^-1
- Validity: 2 <= surface dimension <= 3 and 0 < lower cutoff < upper cutoff.
- Reference basis: finite-cutoff fractal / diffuse-interface Porod qualification evidence
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Interpretation requires Q support across the declared finite structural window.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Diffuse-Interface Porod

- Registry ID: `diffuse_interface_porod`
- Mathematical form: Finite-domain Porod spectrum multiplied by Gaussian interface damping exp[-(q sigma)^2].
- Units: q: A^-1, length: nm, intensity: cm^-1
- Validity: Positive finite domain scale and non-negative interface width.
- Reference basis: finite-cutoff fractal / diffuse-interface Porod qualification evidence
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Interpretation requires Q support across the declared finite structural window.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Mass Fractal

- Registry ID: `mass_fractal`
- Mathematical form: I(q)=A P_primary(q) S_f(q;Dm,xi)+B using the finite-correlation mass-fractal transform.
- Units: q: A^-1, length: nm, intensity: cm^-1
- Validity: 1 < mass dimension < 3 and 0 < primary unit < correlation length.
- Reference basis: finite-correlation mass-fractal and combined-fractal qualification evidence
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Multiple fractal regimes require scale separation and identifiability evidence.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Combined Mass-Surface Fractal

- Registry ID: `combined_mass_surface_fractal`
- Mathematical form: I(q)=A[1+q^2 a]^(-Dm/2)[1+q^2 b]^(-(6-Ds-Dm)/2)+B.
- Units: q: A^-1, length: nm, intensity: cm^-1
- Validity: 1 < Dm < 3, 2 <= Ds < 3, Dm + Ds < 6, and ordered structural scales.
- Reference basis: finite-correlation mass-fractal and combined-fractal qualification evidence
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Multiple fractal regimes require scale separation and identifiability evidence.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Hierarchical and Bicontinuous Media

Ordered multilevel and bicontinuous correlation-peak descriptions.

### Multilevel Unified Scattering

- Registry ID: `multilevel_unified`
- Mathematical form: I(q)=sum_l {G_l exp[-q^2 Rg_l^2/3] + B_l exp[-q^2 Rg_(l+1)^2/3] [erf(q Rg_l/sqrt(6))^3/q]^P_l}+B.
- Units: q: A^-1, rg: nm, intensity: cm^-1
- Validity: One to three strictly ordered levels with 1 <= power <= 4 and non-negative level scales.
- Reference basis: Beaucage unified scattering; Teubner-Strey; qualified broad-correlation-peak prior-art audit
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Structural levels are phenomenological unless independently constrained.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Teubner-Strey

- Registry ID: `teubner_strey`
- Mathematical form: I(q)=A a2/(a2+c1 q^2+c2 q^4)+B with coefficient constraints tied to correlation length and periodicity.
- Units: q: A^-1, length: nm, intensity: cm^-1
- Validity: Positive periodicity/correlation length in the c1 < 0 peak domain.
- Reference basis: Beaucage unified scattering; Teubner-Strey; qualified broad-correlation-peak prior-art audit
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Structural levels are phenomenological unless independently constrained.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Broad Correlation Peak

- Registry ID: `broad_correlation_peak`
- Mathematical form: Qualified empirical broad-peak term plus q^-4 tail, with explicit peak/correlation scales and restricted domain.
- Units: q: A^-1, length: nm, intensity: cm^-1
- Validity: Positive peak position and correlation length; non-negative peak and Porod scales.
- Reference basis: Beaucage unified scattering; Teubner-Strey; qualified broad-correlation-peak prior-art audit
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Structural levels are phenomenological unless independently constrained.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Core-Shell, Coatings, and Adsorbed Layers

Core-shell pores/inclusions, coatings, alteration rims, and adsorbed layers.

### Polydisperse Core-Shell Sphere

- Registry ID: `polydisperse_core_shell_sphere`
- Mathematical form: I(q)=population average of |(rho_c-rho_s)V_c F_c+(rho_s-rho_m)V_o F_o|^2 plus B.
- Units: q: A^-1, length: nm, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: Positive core radius, non-negative shell thickness, 0 <= width <= 0.5 and non-negative outer-particle volume fraction.
- Reference basis: published sphere/spheroid/cylinder core-shell amplitudes and direct orientation quadrature
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Independent size/thickness distributions are restricted by identifiability gates.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Polydisperse Core-Shell Spheroid

- Registry ID: `polydisperse_core_shell_spheroid`
- Mathematical form: Orientation and population average of the core-shell spheroid amplitude squared plus B.
- Units: q: A^-1, length: nm, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: Positive equatorial core radius, shell thickness and ratios with deterministic random-orientation averaging.
- Reference basis: published sphere/spheroid/cylinder core-shell amplitudes and direct orientation quadrature
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Independent size/thickness distributions are restricted by identifiability gates.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Polydisperse Core-Shell Cylinder

- Registry ID: `polydisperse_core_shell_cylinder`
- Mathematical form: Orientation and population average of the core-shell cylinder amplitude squared plus B.
- Units: q: A^-1, length: nm, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: Positive core radius, length ratio and shell thickness with shell end caps and deterministic random-orientation averaging.
- Reference basis: published sphere/spheroid/cylinder core-shell amplitudes and direct orientation quadrature
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Independent size/thickness distributions are restricted by identifiability gates.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Layered, Slit-Pore, and Clay Structures

Finite sheets, slit-pore stacks, paracrystalline disorder, and validity-restricted Caille fluctuations.

### Single Lamella

- Registry ID: `single_lamella`
- Mathematical form: I(q)=scale 2 pi Delta rho^2 t sinc^2(qt/2)/q^2 + B under the infinite in-plane convention.
- Units: q: A^-1, length: nm, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: Strictly positive Q and layer thickness; infinite in-plane random-sheet normalization.
- Reference basis: lamellar, finite-stack, paracrystalline and validity-restricted Caille formulations
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Layer thickness, aperture, spacing and disorder require sufficient observable orders.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Finite Lamellar / Slit-Pore Stack

- Registry ID: `finite_slit_pore_stack`
- Mathematical form: I(q)=P_lamella(q) S_N(q;d,N,disorder)+B with a finite coherent stack factor.
- Units: q: A^-1, length: nm, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: Positive wall thickness, non-negative gap, 1-500 layers and bounded Gaussian stack disorder.
- Reference basis: lamellar, finite-stack, paracrystalline and validity-restricted Caille formulations
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Layer thickness, aperture, spacing and disorder require sufficient observable orders.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Paracrystalline Stack

- Registry ID: `paracrystalline_stack`
- Mathematical form: I(q)=P_lamella(q) S_para(q;d,N,disorder)+B.
- Units: q: A^-1, length: nm, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: Finite stack with relative spacing disorder in [0,0.5].
- Reference basis: lamellar, finite-stack, paracrystalline and validity-restricted Caille formulations
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Layer thickness, aperture, spacing and disorder require sufficient observable orders.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Caille-Type Fluctuating Stack

- Registry ID: `caille_stack`
- Mathematical form: I(q)=P_lamella(q) S_Caille(q;d,N,eta)+B within the qualified fluctuation domain.
- Units: q: A^-1, length: nm, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: Finite stack with 0 <= Caille parameter <= 0.8.
- Reference basis: lamellar, finite-stack, paracrystalline and validity-restricted Caille formulations
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Layer thickness, aperture, spacing and disorder require sufficient observable orders.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Pore Spatial Correlations and Interactions

Explicit form-factor times structure-factor coupling for spatially correlated pores, inclusions, droplets, bubbles, and particles.

### Hard-Sphere Structure Factor

- Registry ID: `hard_sphere_sq`
- Mathematical form: I(q)=scale P_sphere(q) S_HS(q;phi,R_eff)+B using the Percus-Yevick hard-sphere structure factor.
- Units: q: A^-1, radius: nm, intensity: cm^-1
- Validity: 0 <= volume fraction < 0.60 and positive effective radius.
- Reference basis: qualified hard, adhesive, square-well and screened-charge structure-factor references
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: P(q)S(q) coupling is restricted to declared compatible nodes and approximation domains.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Sticky-Hard-Sphere Structure Factor

- Registry ID: `sticky_hard_sphere_sq`
- Mathematical form: I(q)=scale P_sphere(q) S_sticky(q)+B using the qualified adhesive hard-sphere closure.
- Units: q: A^-1, radius: nm, intensity: cm^-1
- Validity: Positive stickiness, 0.01 <= perturbation <= 0.10, and physical Baxter branch.
- Reference basis: qualified hard, adhesive, square-well and screened-charge structure-factor references
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: P(q)S(q) coupling is restricted to declared compatible nodes and approximation domains.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Square-Well Structure Factor

- Registry ID: `square_well_sq`
- Mathematical form: I(q)=scale P_sphere(q) S_SW(q)+B in the declared low-density shallow-attraction domain.
- Units: q: A^-1, radius: nm, intensity: cm^-1
- Validity: 0 < volume fraction < 0.08, 0 <= well depth < 1.5 kBT, and 1 < width ratio <= 1.5.
- Reference basis: qualified hard, adhesive, square-well and screened-charge structure-factor references
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: P(q)S(q) coupling is restricted to declared compatible nodes and approximation domains.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Screened-Charge Reference-RPA

- Registry ID: `screened_charge_rpa_sq`
- Mathematical form: I(q)=scale P_sphere(q) S_ref-RPA(q;charge,screening)+B; this is not Hayter-MSA.
- Units: q: A^-1, radius: nm, temperature: K, intensity: cm^-1
- Validity: Positive screening length and dielectric constant; bounded dimensionless screening ratio.
- Reference basis: qualified hard, adhesive, square-well and screened-charge structure-factor references
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: P(q)S(q) coupling is restricted to declared compatible nodes and approximation domains.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Multiphase and Contrast-Variation Media

Reference-assisted three-component invariants and globally linked contrast-series correlation analysis.

### Reference-Assisted Three-Component Correlation

- Registry ID: `reference_multicomponent_correlation`
- Mathematical form: Qinv=2 pi^2 sum_(i<j) phi_i phi_j (rho_i-rho_j)^2 with constrained composition roots and a DAB correlation spectrum.
- Units: q: A^-1, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: Non-negative fractions summing to one; distinct component SLDs where separation is claimed.
- Reference basis: multicomponent invariant algebra and reference-assisted contrast constraints
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: One 1D contrast curve does not uniquely determine all pairwise morphology.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Joint Contrast-Series Correlation

- Registry ID: `joint_contrast_correlation`
- Mathematical form: Multiple contrast datasets share structural correlation parameters while retaining dataset-specific contrast, scale, and background terms.
- Units: q: A^-1, sld: 10^-6 A^-2, intensity: cm^-1
- Validity: At least two contrast states with explicit three-component SLD triplets and shared structural parameters.
- Reference basis: multicomponent invariant algebra and reference-assisted contrast constraints
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: One 1D contrast curve does not uniquely determine all pairwise morphology.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## P-T Sorption Systems

Pressure-temperature dependent sorbed layers on pore walls together with free gas and matrix scattering.

### Free-Gas plus Sorbed-Layer plus Matrix

- Registry ID: `free_gas_sorbed_layer_matrix`
- Mathematical form: I(q,P,T)=phi_p <[(rho_s-rho_m)V_R F(qR)+(rho_g(P,T)-rho_s)V_c F(q(R-t))]^2>/<V_R>+I_matrix(q)+B, t(P)=t_max P/(P_L+P).
- Units: q: A^-1, pressure: MPa, temperature: K, size: nm, intensity: cm^-1
- Validity: Peng-Robinson free-gas density for the built-in gases within 1e-4-100 MPa, or per-state Properties SLDs/densities for any gas; reversible Langmuir layer capped at 0.95 of each pore radius; no liquid phase.
- Reference basis: gas-generic Peng-Robinson property source (CO2, CH4, CD4, N2, Ar, H2, He, C2H6) or per-state Properties values, plus sealed finite-geometry scattering kernels
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Built-in PR properties are versioned engineering state estimates; thermodynamic and scattering evidence remain separate.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## P-T Exsolution/Dissolution Systems

Pressure-temperature dependent exsolution/dissolution of a gas phase from or into a pore liquid (free-gas populations).

### Free-Gas Exsolution/Dissolution Population

- Registry ID: `free_gas_exsolution_population`
- Mathematical form: I(q,P,T)=I_free(q;phi_g(P),R_g(P),rho_g(P,T))+I_matrix(q)+B with persisted state properties.
- Units: q: A^-1, pressure: MPa, temperature: K, size: nm, intensity: cm^-1
- Validity: Peng-Robinson gas density for the built-in gases within 1e-4-100 MPa, or per-state Properties SLDs/densities for any gas; non-negative gas population that grows below the onset pressure (exsolution) and vanishes above it (dissolution).
- Reference basis: gas-generic Peng-Robinson property source (CO2, CH4, CD4, N2, Ar, H2, He, C2H6) or per-state Properties values, plus sealed finite-geometry scattering kernels
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Built-in PR properties are versioned engineering state estimates; thermodynamic and scattering evidence remain separate.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Composite and Multicontinuum Media

Bounded typed combinations of qualified porous-media components with explicit links and identifiability safeguards.

### Bounded Composite Builder

- Registry ID: `bounded_composition`
- Mathematical form: I(q)=sum_k s_k I_k(q)+B with typed compatible nodes, deterministic order, explicit unit-compatible links, and bounded complexity.
- Units: q: A^-1, intensity: cm^-1
- Validity: One to five typed components; non-negative component scales; one global background; unit-compatible named links; declared fractions must not exceed unity.
- Reference basis: exact reductions to sealed standalone component kernels
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: At most five typed components; not a free-form equation editor.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Real-Space Porous-Media Analysis

Assumption-aware finite-object indirect transforms and statistically isotropic correlation analysis.

### Regularized Finite-Object p(r)

- Registry ID: `finite_object_ift`
- Mathematical form: I(q)=4 pi integral_0^Dmax p(r) sinc(qr) dr; p(r) is recovered by regularized weighted inversion with zero endpoints.
- Units: q: A^-1, r: nm, intensity: cm^-1
- Validity: Finite-object or finite-domain interpretation only; positive Dmax; bounded real-space grid; regularization selected explicitly or by GCV.
- Reference basis: isotropic Fourier-transform identities and analytical sphere / exponential-correlation oracles
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Finite-object p(r) and statistical correlation assumptions are separated; chord-length/interface-distance inversion is omitted.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

### Isotropic Two-Point Correlation

- Registry ID: `isotropic_correlation_transform`
- Mathematical form: gamma(r) proportional to integral q^2 I(q) sinc(qr) dq and is normalized by gamma(0); specific surface is assumption-gated.
- Units: q: A^-1, r: nm, specific_surface: nm^-1
- Validity: Statistically isotropic correlation interpretation; specific surface requires a supplied physical volume fraction and normalized binary-medium assumptions.
- Reference basis: isotropic Fourier-transform identities and analytical sphere / exponential-correlation oracles
- Reductions: validated nested/zero-amplitude/zero-contrast limits are retained in the family qualification tests where mathematically applicable.
- Known limitation: Finite-object p(r) and statistical correlation assumptions are separated; chord-length/interface-distance inversion is omitted.
- Persistence/migration: stored by versioned family/model registry ID and reopened without refitting; legacy aliases are resolved by the registry.

## Cross-family release contract

All models publish through the common analysis/result schema while retaining family-specific arrays and diagnostics. dI and dQ dispositions, fit or transform settings, warnings, provenance, uncertainty evidence, and completed arrays are persisted. Old projects without a family field migrate to Pores and Particles. Existing family/model states migrate by registry alias without silent parameter reinterpretation.

The release remains scoped to isotropic or sector-averaged SAS data. A full orientation-resolved 2D anisotropy workflow is outside this release.

## Conventional SANS/SAXS applicability

All 12 registered model families and all 33 registered models use the shared SAS mathematical core and are qualified for conventional SANS and conventional SAXS under matched contrast inputs. Probe-specific material contrast is supplied by the central contrast provider; model geometry, morphology, interaction and real-space kernels are not duplicated by technique. ASAXS is outside the current production scope.


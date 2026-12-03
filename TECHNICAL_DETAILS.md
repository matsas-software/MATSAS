# MATSAS Technical Details

**Release R2026.1** · Reference for the equations, symbols, units, algorithms and numerical conventions used by MATSAS.

This document defines every analysis that MATSAS performs. Each model is stated with its governing equation, a symbol table giving the meaning and unit of every quantity, the parameters that are fitted, the validity domain that MATSAS enforces, and the diagnostics it reports. The companion **User Manual** (`MANUAL.md`) explains how to run these analyses in the application.

## Contents

- [1. Conventions, notation and units](#1-conventions-notation-and-units)
- [2. Scattering technique and contrast](#2-scattering-technique-and-contrast)
- [3. SLD calculators and the material library](#3-sld-calculators-and-the-material-library)
- [4. Reduced data, intensity scale and validation](#4-reduced-data-intensity-scale-and-validation)
- [5. Invariant workflow: processing sequence](#5-invariant-workflow-processing-sequence)
- [6. Cut-off and fit ranges](#6-cut-off-and-fit-ranges)
- [7. Background models](#7-background-models)
- [8. Denoising by local polynomial regression](#8-denoising-by-local-polynomial-regression)
- [9. Guinier model](#9-guinier-model)
- [10. Power-law, fractal and Porod fits](#10-power-law-fractal-and-porod-fits)
- [11. Scattering invariant](#11-scattering-invariant)
- [12. Boundary-continuity diagnostics](#12-boundary-continuity-diagnostics)
- [13. Fit-quality statistics](#13-fit-quality-statistics)
- [14. Uncertainty propagation in the invariant workflow](#14-uncertainty-propagation-in-the-invariant-workflow)
- [15. Two-phase inversion](#15-two-phase-inversion)
- [16. Three-phase inversion](#16-three-phase-inversion)
- [17. Scattering Models: common framework](#17-scattering-models-common-framework)
- [18. Pores and Particles (PDSP framework)](#18-pores-and-particles-pdsp-framework)
- [19. Random Two-Phase Media](#19-random-two-phase-media)
- [20. Fractal Interfaces and Aggregates](#20-fractal-interfaces-and-aggregates)
- [21. Hierarchical and Bicontinuous Media](#21-hierarchical-and-bicontinuous-media)
- [22. Core-Shell, Coatings, and Adsorbed Layers](#22-core-shell-coatings-and-adsorbed-layers)
- [23. Layered, Slit-Pore, and Clay Structures](#23-layered-slit-pore-and-clay-structures)
- [24. Pore Spatial Correlations and Interactions](#24-pore-spatial-correlations-and-interactions)
- [25. Multiphase and Contrast-Variation Media](#25-multiphase-and-contrast-variation-media)
- [26. P-T Sorption Systems](#26-p-t-sorption-systems)
- [27. P-T Exsolution/Dissolution Systems](#27-p-t-exsolutiondissolution-systems)
- [28. Composite and Multicontinuum Media](#28-composite-and-multicontinuum-media)
- [29. Real-Space Porous-Media Analysis](#29-real-space-porous-media-analysis)
- [30. Contrast-source precedence](#30-contrast-source-precedence)
- [31. Profile merging](#31-profile-merging)
- [32. Projects, reports and exports](#32-projects-reports-and-exports)
- [33. Help viewer and graph state](#33-help-viewer-and-graph-state)
- [34. Performance and packaging](#34-performance-and-packaging)
- [35. Limitations](#35-limitations)
- [36. References](#36-references)
- [37. Release notes](#37-release-notes)

---

## 1. Conventions, notation and units

### 1.1 Units used throughout

MATSAS reads, stores and reports quantities in the following units. Internally, lengths entered in nanometres are converted to ångström before any scattering kernel is evaluated, so that $q r$ is dimensionless.

| Quantity | Symbol | Unit in MATSAS | Notes |
|---|---|---|---|
| Scattering vector magnitude | q | Å⁻¹ | q = 4π sin θ / λ, with 2θ the scattering angle and λ the wavelength. |
| Intensity (differential cross-section per unit volume) | I(q) | cm⁻¹ | Absolute only when calibration is verified. |
| Intensity uncertainty | dI, σ_I | cm⁻¹ | One standard deviation. |
| q resolution | dQ, σ_q | Å⁻¹ | One standard deviation. |
| Scattering-length density | ρ, SLD | 10⁻⁶ Å⁻² | Numerically equal to 10¹⁰ cm⁻². |
| Lengths entered in panels (radii, thicknesses, correlation lengths) | R, t, ξ | nm | Converted to Å (× 10) for kernels. |
| Mass density | ρ_m | g cm⁻³ | Phase densities ρ₁, ρ₂, ρ₃ in Properties. |
| Pressure | P | MPa | Properties table. |
| Temperature | T | °C in Properties, K in equations | T(K) = T(°C) + 273.15. |
| Volume fraction | φ | dimensionless | Fraction of total sample volume. |
| Scattering invariant | Q | Å⁻⁴ | Integral of q² I(q), see Section 11. |
| Specific surface area | SSA | m² g⁻¹ | Per gram of the named phase. |
| Interfacial area density | S/V | m² cm⁻³ | Interface area per unit bulk volume. |
| Pore volume | V_p | cm³ g⁻¹ | Per gram of phase 1 (the solid). |
| Number density | n | cm⁻³ | Particles or pores per cm³ of sample. |

### 1.2 Unit conversion factors

Two conversion factors appear in nearly every model:

$$
1\ \mathrm{\AA^{-1}} = 10^{8}\ \mathrm{cm^{-1}}
$$

so that $(\Delta\rho\,[\mathrm{\AA^{-2}}])^2\,V\,[\mathrm{\AA^{3}}]\times 10^{8}$ is an intensity in cm⁻¹. When the contrast is held in the panel unit of 10⁻⁶ Å⁻², the same product becomes

$$
I\,[\mathrm{cm^{-1}}] = 10^{-4}\,(\Delta\rho\,[10^{-6}\,\mathrm{\AA^{-2}}])^2\,V\,[\mathrm{\AA^{3}}]\times(\mathrm{dimensionless\ shape\ terms}),
$$

because $(10^{-6})^2 \times 10^{8} = 10^{-4}$. Invariant integrals of $q^2 I$ with q in Å⁻¹ and I in cm⁻¹ are converted to Å⁻⁴ with the factor $10^{-8}$. Interface area per unit volume in Å⁻¹ is converted to m² cm⁻³ with the factor $10^{4}$, and a number density in Å⁻³ is converted to cm⁻³ by dividing by $10^{-24}$.

### 1.3 Recurring functions

The following functions are used by several models.

**Homogeneous-sphere amplitude.** For a sphere of radius R,

$$
\Phi(x) = \frac{3\left(\sin x - x\cos x\right)}{x^{3}}, \qquad x = qR, \qquad \Phi(0) = 1 .
$$

The sphere form factor is $P_{\mathrm{s}}(q,R) = \Phi(qR)^2$. For $|x| < 10^{-4}$ MATSAS uses the series $\Phi(x) = 1 - x^2/10 + x^4/280 - x^6/15120$ to avoid cancellation.

**Unnormalised sinc.** $\mathrm{sinc}(x) = \sin x / x$, with $\mathrm{sinc}(0) = 1$ and a series form for $|x| < 10^{-5}$.

**Jinc.** $\Lambda_1(x) = 2J_1(x)/x$, with $J_1$ the Bessel function of the first kind of order one, $\Lambda_1(0) = 1$, and a series form for $|x| < 10^{-5}$.

**Orientation average.** For an anisotropic particle with orientation-dependent amplitude $F(\mathbf{q})$, randomly oriented particles scatter as

$$
\langle |F|^2 \rangle = \frac{1}{4\pi}\int_{0}^{2\pi}\int_{0}^{\pi} |F(q,\theta,\varphi)|^2 \sin\theta\, d\theta\, d\varphi .
$$

Axially symmetric bodies reduce this to $\int_0^1 |F(q,\mu)|^2\, d\mu$ with $\mu = \cos\theta$. MATSAS evaluates these integrals deterministically (Section 17.6).

### 1.4 Phase numbering

MATSAS numbers the phases of a sample consistently in every workspace:

| Phase | Typical meaning | SLD | Density |
|---|---|---|---|
| Phase 1 | Solid matrix or grain (the reference phase for mass-normalised outputs) | ρ₁ = SLD₁ | ρ_m,1 (shown as ρ₁ in Properties) |
| Phase 2 | Pores, particles, inclusions or the first pore fluid | ρ₂ = SLD₂ | ρ_m,2 |
| Phase 3 | Third component, for example a second pore fluid, a sorbed phase or a free gas | ρ₃ = SLD₃ | ρ_m,3 |

The specific role of each phase in each model family is listed in Section 30.

---

## 2. Scattering technique and contrast

MATSAS uses one probe-independent analysis core for conventional SANS and conventional SAXS. Only the contrast provider depends on the probe. Selecting **SANS** or **SAXS** in the project bar selects that provider and the associated metadata and validation.

### 2.1 Neutron scattering-length density (SANS)

The coherent neutron SLD of a material with chemical formula $\sum_j n_j X_j$ and mass density $\rho_m$ is

$$
\rho_{n} = \frac{\rho_m N_A}{M}\sum_j n_j\, b_{c,j},
$$

| Symbol | Meaning | Unit |
|---|---|---|
| ρ_n | Coherent neutron SLD | Å⁻² (reported as 10⁻⁶ Å⁻²) |
| ρ_m | Mass density of the material | g cm⁻³ |
| N_A | Avogadro constant, 6.02214076 × 10²³ | mol⁻¹ |
| M | Molar mass of one formula unit | g mol⁻¹ |
| n_j | Number of atoms of element j per formula unit | dimensionless |
| b_c,j | Bound coherent scattering length of element j | fm (converted to Å) |

Natural isotopic composition is used for ordinary element symbols. `D` explicitly denotes deuterium (²H). Coherent scattering lengths follow the NIST Center for Neutron Research table.

### 2.2 X-ray scattering-length density (SAXS)

For conventional SAXS away from absorption edges the X-ray SLD is the electron density multiplied by the classical electron radius:

$$
\rho_X = r_e\, n_e, \qquad n_e = \frac{\rho_m N_A}{M}\sum_j n_j Z_j ,
$$

| Symbol | Meaning | Unit |
|---|---|---|
| ρ_X | X-ray SLD | Å⁻² (reported as 10⁻⁶ Å⁻²) |
| r_e | Classical electron radius, 2.8179403 × 10⁻⁵ | Å |
| n_e | Electron density | e Å⁻³ |
| Z_j | Atomic number of element j | electrons |

`D` has the same electron count as H but the isotopic mass of deuterium.

### 2.3 Contrast

For two phases the contrast is the difference of their SLDs, $\Delta\rho = \rho_1 - \rho_2$, using the neutron SLD for SANS and the X-ray SLD for SAXS. Every intensity model depends on $\Delta\rho^2$, so the sign of the contrast matters only in multi-shell amplitudes (core–shell, sorbed layers), where MATSAS keeps the signed difference.

### 2.4 Anomalous SAXS guard

Near an absorption edge the atomic scattering factor becomes complex and energy dependent,

$$
f(E) = f_0 + f'(E) + i\,f''(E),
$$

so the scalar contrast above no longer applies. MATSAS does not offer ASAXS as a production mode. In energy-series workflows it checks declared formulas against a table of K-edge energies (C, O, Al, Si, P, S, Ca, Ti, Cr, Mn, Fe, Co, Ni, Cu, Zn, Se, Br, Mo) and blocks the conventional scalar-SLD treatment when an absorption-edge risk is identified.

---

## 3. SLD calculators and the material library

### 3.1 Pure-material calculation

The **Calculate Neutron SLD** (SANS) and **Calculate X-ray SLD** (SAXS) dialogs evaluate Section 2.1 or 2.2 from a chemical formula and a mass density. The formula parser accepts element symbols with integer or fractional stoichiometry, parenthesised groups such as `Al2Si2O5(OH)4`, and hydrates written with a middle dot, for example `CuSO4·5H2O`. The neutron calculator also reports the coherent scattering length per formula unit, and the X-ray calculator reports the electron density in e Å⁻³.

The shared library contains 83 minerals, fluids, gases and common materials with a reference formula and an editable reference density. Gas entries (CO₂, CH₄, H₂, D₂, N₂, O₂, He, Ar) use ideal-gas densities at 25 °C and 1 atm. The calculator does not infer porosity, hydration state, interlayer water or pressure–temperature dependence: the user supplies the density appropriate to the experiment.

### 3.2 Homogeneous mixtures

The **Mixture** tab computes the effective SLD of one homogeneous component made of several materials. With volume fractions $\phi_i$ ($\sum_i \phi_i = 1$):

$$
\rho_{\mathrm{mix}} = \sum_i \phi_i\, \rho_i .
$$

With mass fractions $w_i$ and component densities $\rho_{m,i}$, the mass fractions are first converted to volume fractions:

$$
\phi_i = \frac{w_i/\rho_{m,i}}{\sum_j w_j/\rho_{m,j}} .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| ρ_mix | Effective SLD of the mixture | 10⁻⁶ Å⁻² |
| ρ_i | SLD of component i | 10⁻⁶ Å⁻² |
| φ_i | Volume fraction of component i in the mixture | dimensionless |
| w_i | Mass fraction of component i | dimensionless |
| ρ_m,i | Mass density of component i | g cm⁻³ |

For SAXS the volume-weighted electron density is reported as well. Percent inputs are divided by 100 and must close to 100 %. The mixture rule applies only to a compositionally homogeneous phase. Spatially separate domains that create their own interfaces must remain separate phases in the analysis.

---

## 4. Reduced data, intensity scale and validation

### 4.1 Accepted data

MATSAS analyses reduced, azimuthally averaged one-dimensional profiles. On import, the first four numeric columns are read as q, I, dI and dQ (dI and dQ are optional). Rows with non-finite q or I, or with $q \leq 0$, are discarded; rows are sorted by q; duplicate q values are merged by averaging I, dI and dQ. At least three valid rows are required.

### 4.2 Intensity-scale policy

Each profile carries an intensity-scale status: **Absolute**, **Relative**, or **Unknown/unverified**. Imported profiles start as Unknown/unverified, or as declared by an `intensity_scale` line in the file header; the user sets the status per profile in the **Scale** column of the Properties table (and in the Three-phase reference properties). It is stored in the project. Intensity units alone never establish absolute calibration. Quantities whose definition requires calibrated intensity (invariant-derived volume fractions, absolute number densities, porosity, absolute surface areas) are produced only for absolute data. Relative or unverified data remain available for shape, exponent, Guinier, correlation-length and other relative analyses, and new exports never label such data as cm⁻¹.

### 4.3 Reduced-data validation

Before invariant or model preprocessing, MATSAS checks the declared reduction state: positive sample thickness when supplied; transmission in the interval (0, 1]; declarations of empty-cell or capillary subtraction and solvent or background subtraction; and consistency between a declared absolute intensity and its calibration provenance. Missing SAXS provenance produces a warning rather than an assumed value. Processing performed inside MATSAS (cut-off, background subtraction, smoothing) is recorded separately from upstream reduction metadata.

### 4.4 Report provenance

Every report records the scattering technique, radiation, source profile, intensity-scale status, q, intensity and SLD units, the contrast definition, wavelength, X-ray energy (SAXS only), analysis identity, preprocessing and uncertainty provenance, and the MATSAS version. Summary keys are technique neutral; for example the measured invariant is stored as `invariant_measured_A-4`, and the legacy key `invariant_measured_SANS_A-4` is mapped to it when older records are read.

---

## 5. Invariant workflow: processing sequence

The Two-phase and Three-phase Invariant workspaces apply the following steps to every selected profile, in this order:

1. Remove non-finite rows and non-positive q values.
2. Validate the cut-off interval.
3. Validate every explicitly entered fit range against the cut-off (Section 6).
4. Retain only data inside the cut-off.
5. Estimate and subtract the selected background (Section 7).
6. Optionally denoise the selected q interval (Section 8).
7. Fit the Guinier, fractal and Porod regions using retained data only (Sections 9 and 10).
8. Compute fit-quality statistics and validation diagnostics (Sections 12 and 13).
9. Integrate the retained experimental profile and add the low-q and high-q extrapolations (Section 11).
10. Propagate uncertainty (Section 11.5).
11. Invert the invariant for phase fractions and, for three phases, pore saturations (Sections 15 and 16).

---

## 6. Cut-off and fit ranges

### 6.1 Cut-off

The cut-off defines the retained experimental interval $q_{\min}^{\mathrm{cut}} \leq q \leq q_{\max}^{\mathrm{cut}}$. A blank bound leaves that side unconstrained. Only retained data are corrected, fitted and integrated.

### 6.2 Fit-range validation

Every explicitly entered fit range must satisfy

$$
q_{\min}^{\mathrm{cut}} \leq q_{\min}^{\mathrm{fit}} < q_{\max}^{\mathrm{fit}} \leq q_{\max}^{\mathrm{cut}} .
$$

A violation stops the analysis with an error; MATSAS never silently clips a requested range.

### 6.3 Automatic fit ranges

A blank fit range is generated from quantiles of the retained q values:

| Region | Lower quantile | Upper quantile |
|---|---:|---:|
| Background, Porod-plus-constant method | 0.70 | 1.00 |
| Background, high-q mean method | 0.85 | 1.00 |
| Guinier | 0.00 | 0.20 |
| Fractal (power law) | 0.25 | 0.70 |
| Porod | 0.80 | 1.00 |

Automatic ranges are starting estimates. They do not prove that a physical regime exists in that interval; inspect every fitted region.

---

## 7. Background models

The background $B$ is a q-independent incoherent or residual term that is subtracted before fitting and integration: $I_{\mathrm{corr}}(q) = I(q) - B$.

### 7.1 Porod plus constant (`porod_plus_constant`)

$$
I(q) = K q^{-4} + B
$$

| Symbol | Meaning | Unit |
|---|---|---|
| K | Porod constant of the tail | cm⁻¹ Å⁻⁴ |
| B | Constant background (subtracted) | cm⁻¹ |

Only $B$ is subtracted. Its standard uncertainty is taken from the covariance matrix of the non-linear fit. At least five points are required.

### 7.2 High-q mean (`high_q_mean`)

$B$ is the mean intensity over the background range. When at least three positive dI values are available, the inverse-variance weighted mean $B = \sum_i w_i I_i / \sum_i w_i$ with $w_i = 1/dI_i^2$ is used and $\sigma_B = (\sum_i w_i)^{-1/2}$. Otherwise the unweighted mean and its standard error are used. At least three points are required.

### 7.3 Manual and none

`manual` subtracts the value entered in **Manual I** (cm⁻¹) with zero assigned uncertainty. `none` subtracts nothing.

### 7.4 Porod tail option

The **Porod tail** selector chooses how the high-q extrapolation is fitted: `fixed_4` fixes the exponent at $n = 4$; `fit_exponent` fits $n$ freely (Section 10).

---

## 8. Denoising by local polynomial regression

When **Apply local polynomial smoothing** is enabled, each point $q_i$ inside the denoising interval is replaced by the intercept of a local quadratic fit in logarithmic q:

$$
x = \ln q - \ln q_i, \qquad I(x) \approx \beta_0 + \beta_1 x + \beta_2 x^2, \qquad I_{\mathrm{denoised}}(q_i) = \beta_0 .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| x | Logarithmic distance from the target point | dimensionless |
| β₀, β₁, β₂ | Local regression coefficients | cm⁻¹ |
| S | User strength | % (0 to 100) |

The neighbourhood holds an odd number of points between 5 and 51; its width grows linearly with the **Strength** percentage. Windows near the ends of the interval are shifted rather than truncated. With at least three valid positive dI values the regression is weighted by $1/dI^2$; otherwise it is unweighted and the prediction variance is scaled by the residual variance. The pointwise uncertainty of the smoothed value comes from the local information matrix.

Denoising changes the data used for fitting and integration. Overlapping windows correlate neighbouring smoothed points, and this correlation is **not** carried into the trapezoidal invariant uncertainty; every denoised result states this exclusion. The background-corrected unsmoothed profile is kept and exported separately.

---

## 9. Guinier model

$$
I(q) = I(0)\,\exp\!\left(-\frac{q^2 R_g^2}{3}\right)
$$

| Symbol | Meaning | Unit |
|---|---|---|
| I(0) | Forward-scattering intensity | cm⁻¹ |
| R_g | Radius of gyration | Å |

MATSAS fits $\ln I$ against $q^2$ by weighted linear regression, reports the full intercept–slope covariance, and derives $I(0)$ and $R_g$ with their uncertainties. The regime diagnostic is

$$
\eta_G = q_{\max}^{\mathrm{Guinier}}\, R_g ,
$$

and a warning is issued when $\eta_G > 1.30$. The fit may still converge, but the interval is then unlikely to be a defensible Guinier region.

---

## 10. Power-law, fractal and Porod fits

The general power law is

$$
I(q) = A\, q^{-n},
$$

| Symbol | Meaning | Unit |
|---|---|---|
| A | Power-law prefactor | cm⁻¹ Å⁻ⁿ |
| n | Power-law exponent | dimensionless |

It is fitted by weighted linear regression of $\ln I$ on $\ln q$. The exponent of the **fractal** region is classified as follows:

| Exponent range | Interpretation | Fractal dimension |
|---|---|---|
| 1 < n < 3 | Mass fractal | D_m = n |
| 3 < n < 4 | Surface fractal | D_s = 6 − n |
| otherwise | No standard mass or surface classification | none |

For the **Porod** region with the `fixed_4` option, $n = 4$ and $A$ is estimated from $I q^4$. A finite high-q invariant contribution requires $n > 3$.

---

## 11. Scattering invariant

### 11.1 Definition

For a statistically isotropic sample made of N homogeneous phases with volume fractions $\phi_i$ and SLDs $\rho_i$,

$$
Q = \int_0^{\infty} q^2 I(q)\, dq = 2\pi^2 \sum_{i<j} \phi_i\, \phi_j\, (\rho_i - \rho_j)^2 .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| Q | Scattering invariant | Å⁻⁴ |
| φ_i | Volume fraction of phase i (∑ φ_i = 1) | dimensionless |
| ρ_i | SLD of phase i | Å⁻² in this equation |

For two phases this reduces to $Q = 2\pi^2 \phi_1 \phi_2 (\rho_1 - \rho_2)^2$.

### 11.2 Low-q (Guinier) contribution

$$
Q_{\mathrm{G}} = 10^{-8}\int_0^{q_{\mathrm{first}}} q^2\, I_{\mathrm{G}}(q)\, dq ,
$$

where $I_{\mathrm{G}}$ is the fitted Guinier model and $q_{\mathrm{first}}$ is the first retained q. The integral is evaluated analytically, and its uncertainty is propagated from the Guinier intercept–slope covariance by numerical differentiation.

### 11.3 Measured contribution

$$
Q_{\mathrm{M}} = 10^{-8}\int_{q_{\mathrm{first}}}^{q_{\mathrm{last}}} q^2\, I_{\mathrm{an}}(q)\, dq ,
$$

evaluated by the trapezoidal rule over the analysed (background-corrected and, if enabled, denoised) intensity $I_{\mathrm{an}}$. Independent dI terms are propagated with the trapezoidal weights. The background uncertainty is treated as a fully correlated offset over the integrated points and combined in quadrature with the dI term. The option **Clip negative analysed intensity only during invariant integration** sets negative analysed intensities to zero inside this integral only.

### 11.4 High-q (Porod) contribution

For a fitted tail $I = A q^{-n}$ with $n > 3$:

$$
Q_{\mathrm{P}} = 10^{-8}\,\frac{A\, q_{\mathrm{last}}^{\,3-n}}{n-3}, \qquad Q_{\mathrm{P}}(n = 4) = 10^{-8}\,\frac{A}{q_{\mathrm{last}}} .
$$

The uncertainty is propagated from the fit covariance.

### 11.5 Total invariant and its uncertainty

$$
Q_{\mathrm{total}} = Q_{\mathrm{G}} + Q_{\mathrm{M}} + Q_{\mathrm{P}}, \qquad \sigma_Q = \sqrt{\sigma_{\mathrm{G}}^2 + \sigma_{\mathrm{M}}^2 + \sigma_{\mathrm{P}}^2} .
$$

The three components are treated as independent. If any required component uncertainty is unavailable, the total uncertainty is reported as unavailable, not as zero.

### 11.6 Partial invariant

If the Guinier or Porod extrapolation cannot be formed, the missing term is set to zero only so that the retained contribution can be reported. The result is then marked `invariant_status = partial` and `invariant_is_partial = true`, a warning names the missing contribution, and every volume fraction or saturation derived from it is flagged as based on a partial invariant.

---

## 12. Boundary-continuity diagnostics

At the two ends of the retained interval MATSAS compares each extrapolation model with the analysed data:

$$
\epsilon_{\mathrm{low}} = \frac{I_{\mathrm{G}}(q_{\mathrm{first}}) - I_{\mathrm{an}}(q_{\mathrm{first}})}{I_{\mathrm{an}}(q_{\mathrm{first}})}, \qquad
\epsilon_{\mathrm{high}} = \frac{I_{\mathrm{P}}(q_{\mathrm{last}}) - I_{\mathrm{an}}(q_{\mathrm{last}})}{I_{\mathrm{an}}(q_{\mathrm{last}})} .
$$

It reports the signed fractional mismatch, the absolute percent mismatch, the model-to-data ratio and, when dI is valid, the standardised mismatch $(I_{\mathrm{model}} - I_{\mathrm{an}})/dI$. A warning is issued when the absolute mismatch exceeds 20 %.

---

## 13. Fit-quality statistics

For every fit MATSAS reports the number of observations $n$, the degrees of freedom $ν = n - p$ ($p$ fitted parameters), and

$$
\mathrm{RSS} = \sum_i r_i^2, \qquad R^2 = 1 - \frac{\mathrm{RSS}}{\sum_i (y_i - \bar{y})^2}, \qquad R^2_{\mathrm{adj}} = 1 - (1 - R^2)\frac{n-1}{ν},
$$

$$
\mathrm{RMSE} = \sqrt{\mathrm{RSS}/n}, \qquad \mathrm{MAE} = \frac{1}{n}\sum_i |r_i|, \qquad \chi^2 = \sum_i \left(\frac{r_i}{\sigma_i}\right)^2, \qquad \chi^2_{ν} = \chi^2/ν ,
$$

where $r_i = y_i - \hat{y}_i$ is the residual and $\sigma_i$ the uncertainty. Scattering-model fits additionally report

$$
\mathrm{AIC} = n\ln\left(\mathrm{RSS}/n\right) + 2p, \qquad \mathrm{BIC} = n\ln\left(\mathrm{RSS}/n\right) + p\ln n, \qquad \mathrm{DW} = \frac{\sum_i (r_{i+1} - r_i)^2}{\mathrm{RSS}} .
$$

The Durbin–Watson statistic DW is close to 2 for uncorrelated residuals; values well below 2 indicate systematic misfit. Guinier and free-exponent power-law fits report statistics both in the transformed (logarithmic) regression space and in linear intensity. χ² values are reported only when valid uncertainties are available.

---

## 14. Uncertainty propagation in the invariant workflow

MATSAS propagates, to first order: the background uncertainty; dI through the measured invariant; the Guinier covariance through the low-q extrapolation; the Porod covariance through the high-q extrapolation; the total-invariant uncertainty into the two-phase volume fractions; and the reference pore-fraction and profile-invariant uncertainties into three-phase fractions and saturations.

The following are **not** included and are listed in the exported technical fields: SLD uncertainty; covariance between the background estimate and the extrapolation fits; cross-correlation introduced by denoising; q-resolution (dQ) effects; model-form uncertainty; and the sensitivity to the chosen fit ranges.

---

## 15. Two-phase inversion

Define the normalised invariant

$$
Y = \frac{Q_{\mathrm{total}}}{2\pi^2 (\rho_1 - \rho_2)^2}, \qquad 0 \leq Y \leq 0.25 .
$$

Because $Y = \phi_2(1 - \phi_2)$, the phase-2 volume fraction has two complementary roots:

$$
\phi_2 = \frac{1 \pm \sqrt{1 - 4Y}}{2}, \qquad \phi_1 = 1 - \phi_2 .
$$

The option **Use the phase-2 root below 0.5** (on by default) selects the minus sign. With the SLDs treated as exact,

$$
\sigma_Y = \frac{\sigma_Q}{2\pi^2(\rho_1 - \rho_2)^2}, \qquad \sigma_{\phi} = \frac{\sigma_Y}{\sqrt{1 - 4Y}} .
$$

The uncertainty grows without bound as $Y \to 0.25$, where the two roots merge. A value of $Y$ outside $[0, 0.25]$ stops the inversion and indicates inconsistent absolute scaling, background, extrapolation, SLD units or sample homogeneity.

---

## 16. Three-phase inversion

A two-phase **reference** sample of the same solid, analysed once, fixes the solid fraction $\phi_1$ and the pore fraction $\phi_{\mathrm{p}} = 1 - \phi_1$. For each three-phase profile the pore space is shared by phases 2 and 3, $\phi_2 = \phi_{\mathrm{p}} - \phi_3$. Writing

$$
a = (\rho_1 - \rho_2)^2, \qquad b = (\rho_1 - \rho_3)^2, \qquad c = (\rho_2 - \rho_3)^2, \qquad K = \frac{Q_{\mathrm{total}}}{2\pi^2},
$$

the invariant becomes a quadratic in $\phi_3$:

$$
c\,\phi_3^2 - L\,\phi_3 + \Delta K = 0, \qquad L = \phi_1(b - a) + \phi_{\mathrm{p}}\, c, \qquad \Delta K = K - \phi_1\phi_{\mathrm{p}}\, a ,
$$

with roots

$$
\phi_3 = \frac{L \pm \sqrt{L^2 - 4c\,\Delta K}}{2c} .
$$

Only roots with $0 \leq \phi_3 \leq \phi_{\mathrm{p}}$ are physical. When two physical roots exist the smaller is reported and both are listed. The pore saturations are

$$
S_2 = \frac{\phi_2}{\phi_{\mathrm{p}}}, \qquad S_3 = \frac{\phi_3}{\phi_{\mathrm{p}}} .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| φ_p | Pore fraction from the reference | dimensionless |
| ρ₁, ρ₂, ρ₃ | SLDs of solid, phase 2 and phase 3 | Å⁻² in these equations |
| S₂, S₃ | Fraction of the pore volume occupied by phase 2 or 3 | dimensionless |

The inversion requires $\rho_2 ≠ \rho_3$. A negative discriminant $L^2 - 4c\Delta K$ indicates that the invariant, SLDs, reference porosity, background or extrapolation are mutually inconsistent. The current invariant uncertainty and the reference pore-fraction uncertainty are propagated through local numerical derivatives of the selected root into $\phi_2$, $\phi_3$, $S_2$ and $S_3$.

---

## 17. Scattering Models: common framework

The **Scattering Models** workspace offers 33 models in 12 families. All of them share the preprocessing chain, the uncertainty model, the fitting algorithms and the result contract described in this section. Sections 18 to 29 define each family.

### 17.1 Families and models

| Family | Models | Section |
|---|---|---|
| Pores and Particles | RA-PDSP; PDSP; Polydisperse Spheroid; Polydisperse Cylinder; Polydisperse Triaxial Ellipsoid; Polydisperse Rectangular Prism (Finite Shale Pore) | 18 |
| Random Two-Phase Media | Random Two-Phase Correlation (DAB); Gaussian Random Correlation | 19 |
| Fractal Interfaces and Aggregates | Finite-Domain Surface Fractal; Diffuse-Interface Porod; Mass Fractal; Combined Mass-Surface Fractal | 20 |
| Hierarchical and Bicontinuous Media | Multilevel Unified Scattering; Teubner-Strey; Broad Correlation Peak | 21 |
| Core-Shell, Coatings, and Adsorbed Layers | Polydisperse Core-Shell Sphere; Core-Shell Spheroid; Core-Shell Cylinder | 22 |
| Layered, Slit-Pore, and Clay Structures | Single Lamella; Finite Lamellar / Slit-Pore Stack; Paracrystalline Stack; Caille-Type Fluctuating Stack | 23 |
| Pore Spatial Correlations and Interactions | Hard-Sphere; Sticky-Hard-Sphere; Square-Well; Screened-Charge Reference-RPA | 24 |
| Multiphase and Contrast-Variation Media | Reference-Assisted Three-Component Correlation; Joint Contrast-Series Correlation | 25 |
| P-T Sorption Systems | Free-Gas plus Sorbed-Layer plus Matrix | 26 |
| P-T Exsolution/Dissolution Systems | Free-Gas Exsolution/Dissolution Population | 27 |
| Composite and Multicontinuum Media | Bounded Composite Builder | 28 |
| Real-Space Porous-Media Analysis | Regularized Finite-Object p(r); Isotropic Two-Point Correlation | 29 |

### 17.2 Preprocessing

Preprocessing is applied automatically when **Analyse** is pressed, always in the order **cut-off → background → smoothing**. The cut-off (Section 6.1), background methods (Section 7) and local polynomial smoothing (Section 8, default strength 35 %) are the same as in the invariant workflow. Background subtraction is enabled by default; cut-off and smoothing are disabled by default. Models that include their own constant background term (most families other than Pores and Particles) fit that term in addition to any background removed during preprocessing.

### 17.3 Effective variance (dI and dQ weighting)

When **Use dI weighting** is on, the measured dI is used. Missing or non-positive dI values are replaced by $\max(0.05\,|I|,\ 0.01\,\mathrm{median}|I|)$ and a warning is recorded. When **Use dQ weighting** is on and at least three valid dQ values exist, the q resolution is converted to an equivalent intensity uncertainty through the local slope of the current model:

$$
\sigma_{\mathrm{eff},i}^2 = \sigma_{I,i}^2 + \left(\left.\frac{\partial I_{\mathrm{model}}}{\partial q}\right|_{q_i}\sigma_{q,i}\right)^2 .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| σ_eff,i | Effective standard uncertainty of point i | cm⁻¹ |
| σ_I,i | Intensity uncertainty dI | cm⁻¹ |
| σ_q,i | q resolution dQ | Å⁻¹ |
| ∂I_model/∂q | Local slope of the current model | cm⁻¹ Å |

Because the slope depends on the fit, MATSAS alternates fitting and re-evaluating $\sigma_{\mathrm{eff}}$ for up to **dQ iterations** passes (1 to 8, default 3), stopping early when the relative change of $\sigma_{\mathrm{eff}}$ falls below $10^{-3}$. This is a weighting treatment: MATSAS does not smear the model with a resolution function and does not desmear the data.

### 17.4 Objective and algorithms

All families minimise a weighted least-squares objective

$$
\chi^2(\mathbf{\theta}) = \sum_i \left(\frac{I_{\mathrm{model}}(q_i;\mathbf{\theta}) - I_{\mathrm{an}}(q_i)}{\sigma_{\mathrm{eff},i}}\right)^2
$$

over bounded parameters $\mathbf{\theta}$, with family-specific regularisation where stated. Three algorithms are available:

| Algorithm | Method | Settings |
|---|---|---|
| Trust-region least squares | Bounded trust-region reflective non-linear least squares | Robust loss: `linear`, `soft_l1` (default), `huber`, `cauchy`, `arctan`; Uncertainty draws |
| Nelder–Mead | Adaptive derivative-free simplex on the scalar objective | Uncertainty draws |
| Bayesian MAP | Maximum a-posteriori estimate with L-BFGS-B, Gaussian prior on the log-amplitudes (Section 18.3) | Posterior draws |

**Maximum iterations** (default 2500) and **Tolerance** (default 10⁻⁷, used for the function, parameter and gradient criteria) control convergence. Families other than Pores and Particles use the trust-region solver; the robust loss applies only when Trust-region is selected.

### 17.5 Covariance, intervals and draws

The parameter covariance is estimated from the Jacobian $J$ of the weighted residuals at the optimum:

$$
\mathbf{C} = \chi^2_{ν}\,(J^{\mathrm{T}}J)^{+},
$$

where $^{+}$ denotes the pseudo-inverse and $\chi^2_{ν}$ the reduced chi-square. Regularisation rows are included in the Hessian of the Pores and Particles family, and for Bayesian MAP the prior precision is added and the $\chi^2_{ν}$ scaling is omitted. **Uncertainty draws** or **Posterior draws** (default 400, fixed random seed 1729 for reproducibility) sample the Gaussian approximation $\mathcal{N}(\hat{\mathbf{\theta}}, \mathbf{C})$ and propagate each draw to the fitted curve, distributions and derived quantities. Reported intervals are the 2.5th and 97.5th percentiles (95 %). Ill-conditioned covariance matrices produce an explicit identifiability warning.

### 17.6 Orientation quadrature

Axially symmetric orientation averages use Gauss–Legendre quadrature in $\mu = \cos\theta$ on [0, 1] with **Orientation order** nodes. Triaxial and prism averages use Gauss–Legendre in $\mu \in [-1, 1]$ combined with a uniform midpoint rule in the azimuth $\varphi \in [0, 2\pi)$ with **Azimuth order** nodes; the direction cosines are $n_x = \sqrt{1-\mu^2}\cos\varphi$, $n_y = \sqrt{1-\mu^2}\sin\varphi$ and $n_z = \mu$. The defaults are 32 × 48 for the triaxial ellipsoid and 96 × 144 for the rectangular prism, whose flat faces produce sharp intensity spikes along the face normals: a 32 × 48 grid overestimates prism surface area several-fold, whereas 96 × 144 is converged. A warning is issued whenever a lower order than the recommended one is used.

### 17.7 Common result contract

Each completed fit publishes, where applicable: the experimental q, I, dI and dQ; the processed intensity and effective uncertainty; the fitted intensity with its 95 % band and the weighted residuals; scalar structural results with uncertainties; fit statistics (Section 13); size coordinates and number-, area- and volume-weighted distributions; geometry dimensions and ratios; covariance and correlation matrices; warnings; and provenance. Missing quantities remain explicitly unavailable rather than being synthesised. Completed fits are stored in the project file and reopen without refitting.

---

## 18. Pores and Particles (PDSP framework)

This family recovers a non-negative, continuous size distribution of homogeneous pores or particles (phase 2) in a matrix (phase 1). The spherical formulation follows Rezaeyan, Pipich and Busch (2021); non-spherical kernels are established form factors that retain descriptive names.

### 18.1 Discretised forward model

The equivalent-volume radius axis $R_v \in [R_{\min}, R_{\max}]$ is divided into $N_b$ bins (**Distribution bins**, 12 to 400, default 72) with logarithmically spaced edges $R_{j-1/2}$ and geometric-mean centres $R_j = \sqrt{R_{j-1/2}R_{j+1/2}}$. The background-corrected intensity is modelled as

$$
I(q) = \sum_{j=1}^{N_b} K_j(q)\,\phi_j, \qquad K_j(q) = 10^{8}\,(\Delta\rho)^2\, V_j\, P_j(q),
$$

| Symbol | Meaning | Unit |
|---|---|---|
| φ_j | Phase-2 volume fraction carried by bin j (fitted, ≥ 0) | dimensionless |
| K_j(q) | Intensity per unit volume fraction of bin j | cm⁻¹ |
| Δρ | Contrast, ∣SLD₁ − SLD₂∣ | Å⁻² in this equation |
| V_j | Particle volume at R_j, 4πR_j³/3 | Å³ |
| P_j(q) | Orientation-averaged form factor, P(0) = 1 | dimensionless |
| R_v | Equivalent-volume radius: radius of the sphere of equal volume | nm (Å inside kernels) |

Both SLD₁ and SLD₂ and both densities ρ_m,1 and ρ_m,2 are required for this family.

### 18.2 Distribution basis and regularisation

The bin fractions are expressed through $M$ non-negative basis coefficients (**Basis functions**, 4 to 40 and at most $N_b$, default 12):

$$
\phi_j = \sum_{k=1}^{M} B_{jk}\, c_k, \qquad c_k = e^{\theta_k} > 0 ,
$$

where $B$ is a column-normalised set of linear hat (tent) functions with knots equally spaced in $\ln R$. Writing the coefficients as exponentials enforces positivity. Smoothness is imposed on the log-coefficients through the second-difference operator $D_2$ (rows $(1, -2, 1)$):

$$
\Phi(\mathbf{\theta}) = \sum_i \left(\frac{I_{\mathrm{model},i} - I_{\mathrm{an},i}}{\sigma_{\mathrm{eff},i}}\right)^2 + \lambda\, s^2\, \|D_2\mathbf{\theta}\|^2, \qquad s = \max\!\left(\mathrm{median}\left|\frac{I_{\mathrm{an}}}{\sigma_{\mathrm{eff}}}\right|,\ 1\right),
$$

with $\lambda$ the **Smoothness** setting (default 0.08). The scaling $s$ makes the regularisation strength comparable between data sets of different signal-to-noise ratio. Each $\theta_k$ is bounded to $[-40, 2]$.

### 18.3 Bayesian MAP prior

With **Bayesian MAP**, a Gaussian prior centred on the starting log-coefficients $\mathbf{\theta}_0$ is added:

$$
-\ln p(\mathbf{\theta}\mid I) = \frac{1}{2}\left[\Phi(\mathbf{\theta}) + 0.05^2\,\|\mathbf{\theta} - \mathbf{\theta}_0\|^2\right] + \mathrm{const},
$$

and the posterior covariance is the inverse of the corresponding Hessian (Section 17.5).

### 18.4 Initialisation

The starting distribution follows a fractal number distribution $f_N(R) \propto R^{-(1+D_0)}$, whose volume per logarithmic interval scales as $R^{3-D_0}$. This shape is projected onto the basis and scaled by linear least squares to the data. **Initial distribution exponent (D₀)** (0 < D₀ < 6, default 2.8) sets the exponent. With **Fractal-based** initialisation only the entered D₀ is used. With **Automatic** initialisation the candidates D₀ ∈ {entered value, 1.2, 1.8, 2.3, 2.8, 3.2, 3.7, 4.2} are evaluated, the best start is recorded, and a warning is issued when materially different distributions reach near-equivalent objectives. D₀ never constrains the final distribution.

### 18.5 Size range

Blank size limits are derived from the processed q range after converting q to nm⁻¹ ($q_{\mathrm{nm^{-1}}} = 10\,q_{\mathrm{\AA^{-1}}}$):

$$
R_{v,\min} = \frac{0.5}{q_{\max}}, \qquad R_{v,\max} = \frac{4.4934}{q_{\min}},
$$

where 4.4934 is the first zero of the sphere amplitude $\Phi$. Entered limits are expert overrides in the selected basis. The size-range diagnostic reports whether each limit was automatic or manual, the resolved limits as radius and diameter, the distribution mass and mode near either boundary, conflicts between manual limits and the q sensitivity window, and the change produced by an expanded-bound refit.

### 18.6 Radius and diameter basis

$R_v$ is the internal coordinate. Selecting **Equivalent-volume diameter** displays and exports $D_v = 2R_v$. Differential densities use the Jacobian

$$
\frac{d\phi}{dD_v} = \frac{1}{2}\frac{d\phi}{dR_v},
$$

while bin-integrated quantities, cumulative values and logarithmic densities ($d\phi/d\log_{10}R$) are unchanged. For spheres $R_v$ and $D_v$ are the actual radius and diameter; for other shapes they describe the sphere of equal volume, and the true dimensions are reported separately (Section 18.9).

### 18.7 Form-factor kernels

**PDSP (bin centre).** $P_j(q) = \Phi(qR_j)^2$, evaluated at the bin centre. This reproduces the legacy MATSAS implementation.

**RA-PDSP (analytical radius bin).** The number density is taken as uniform in $r$ inside each bin $[r_{0,j}, r_{1,j}]$, and $\phi_j$ remains the volume fraction carried by that bin. The kernel is the exact bin average

$$
K_j(q) = 10^{8}\,(\Delta\rho)^2\,\frac{N_j(q)}{D_j}, \qquad
D_j = \int_{r_{0,j}}^{r_{1,j}} V(r)\,dr = \frac{\pi}{3}\left(r_{1,j}^4 - r_{0,j}^4\right), \qquad
N_j(q) = \int_{r_{0,j}}^{r_{1,j}} V(r)^2\,\Phi(qr)^2\,dr ,
$$

with $V(r) = 4\pi r^3/3$. Because $V^2\Phi^2 = 16\pi^2(\sin x - x\cos x)^2/q^6$ with $x = qr$, the integral has the closed form

$$
N_j(q) = \frac{16\pi^2}{q^7}\left[G(qr_{1,j}) - G(qr_{0,j})\right],
$$

$$
G(x) = \frac{x^3}{6} + \frac{x^2}{4}\sin 2x + \frac{3x}{4}\cos 2x + \frac{x}{2} - \frac{5}{8}\sin 2x .
$$

The terms of $G$ are of order $x^3$ while the bin integral is of order $x^7$, so the difference cancels catastrophically at small $qr$. For every bin with $qr_{1,j} < 1$ the kernel therefore uses the moment series

$$
\Phi(x)^2 = \sum_{k=0}^{6} c_k\, x^{2k}, \qquad
N_j(q) = \left(\frac{4\pi}{3}\right)^2 \sum_{k=0}^{6} c_k\, q^{2k}\, \frac{r_{1,j}^{7+2k} - r_{0,j}^{7+2k}}{7+2k},
$$

with $c_0, \ldots, c_6$ = 1, −1/5, 3/175, −4/4725, 2/72765, −1/1576575, 1/91216125. The power difference is computed as $-r_{1,j}^{e}\,\mathrm{expm1}\left(e\ln(r_{0,j}/r_{1,j})\right)$ with $e = 7 + 2k$, which keeps narrow bins accurate; the truncation error at $qr_{1,j} = 1$ is below 10⁻¹². The choice is made per bin, so wide USANS ranges where small and large bins coexist stay accurate, including on platforms where extended precision equals double precision. As $q \to 0$, $N_j/D_j$ tends to the volume-weighted mean volume of the bin,

$$
\langle V\rangle_j = \frac{16\pi}{21}\,\frac{r_{1,j}^7 - r_{0,j}^7}{r_{1,j}^4 - r_{0,j}^4} .
$$

The production kernel agrees with an independent adaptive-quadrature reference to about 10⁻¹⁴ (relative) at ordinary q and about 10⁻⁷ at q = 10⁻⁵ Å⁻¹, where the quadrature reference itself limits the comparison.

**Polydisperse Spheroid.** A spheroid with equatorial semi-axis $a$, polar semi-axis $c$ and aspect ratio $\kappa = c/a$ ($\kappa < 1$ oblate, $\kappa > 1$ prolate):

$$
P(q) = \int_0^1 \Phi\!\left(q\sqrt{a^2(1-\mu^2) + c^2\mu^2}\right)^2 d\mu .
$$

**Polydisperse Cylinder.** A closed right-circular cylinder of radius $R$, length $L$ and ratio $\lambda = L/(2R)$:

$$
P(q) = \int_0^1 \left[\Lambda_1\!\left(qR\sqrt{1-\mu^2}\right)\,\mathrm{sinc}\!\left(\frac{qL\mu}{2}\right)\right]^2 d\mu .
$$

**Polydisperse Triaxial Ellipsoid.** Semi-axes $a \geq b \geq c$ with ratios $\beta = b/a$ and $\gamma = c/a$:

$$
P(q) = \frac{1}{4\pi}\int \Phi\!\left(q\sqrt{a^2 n_x^2 + b^2 n_y^2 + c^2 n_z^2}\right)^2 d\Omega .
$$

**Polydisperse Rectangular Prism (Finite Shale Pore).** Edge lengths $a \geq b \geq c$ (length, width, aperture) with $\beta = b/a$, $\gamma = c/a$:

$$
P(q) = \frac{1}{4\pi}\int \left[\mathrm{sinc}\!\left(\frac{q a n_x}{2}\right)\mathrm{sinc}\!\left(\frac{q b n_y}{2}\right)\mathrm{sinc}\!\left(\frac{q c n_z}{2}\right)\right]^2 d\Omega .
$$

This is the established parallelepiped form factor used to represent a finite slit or block-shaped pore; no eponymous claim is made.

### 18.8 Geometry from the equivalent-volume radius

Each bin's true dimensions follow from $R_v$ and the shape ratios, holding the volume equal to $4\pi R_v^3/3$:

| Model | Dimensions | Volume | Surface area |
|---|---|---|---|
| Sphere (PDSP, RA-PDSP) | R = R_v | 4πR³/3 | 4πR² |
| Spheroid, κ = c/a | a = R_v κ^(−1/3), c = R_v κ^(2/3) | 4πa²c/3 | Exact oblate or prolate formula (below) |
| Cylinder, λ = L/(2R) | R = (2R_v³/(3λ))^(1/3), L = 2λR | πR²L | 2πR(R + L) |
| Triaxial ellipsoid, β = b/a, γ = c/a | a = R_v (βγ)^(−1/3), b = βa, c = γa | 4πabc/3 | Knud Thomsen approximation, p = 1.6075 (below) |
| Rectangular prism, β = b/a, γ = c/a | a = (4πR_v³/(3βγ))^(1/3), b = βa, c = γa | abc | 2(ab + ac + bc) |

The spheroid surface area is exact. For a prolate spheroid ($c > a$) with eccentricity $e = \sqrt{1 - a^2/c^2}$, and for an oblate spheroid ($c < a$) with $e = \sqrt{1 - c^2/a^2}$:

$$
S_{\mathrm{prolate}} = 2\pi a^2\left(1 + \frac{c}{a e}\arcsin e\right), \qquad
S_{\mathrm{oblate}} = 2\pi a^2\left(1 + \frac{1-e^2}{e}\,\mathrm{artanh}\, e\right).
$$

The triaxial surface area uses the Knud Thomsen approximation (relative error about 1 %):

$$
S \approx 4\pi\left(\frac{a^p b^p + a^p c^p + b^p c^p}{3}\right)^{1/p}, \qquad p = 1.6075 .
$$

### 18.9 Shape-ratio fitting modes

For non-spherical models the ratio parameters can be held or fitted:

| Mode | Behaviour |
|---|---|
| Fixed | The entered ratios are used; only the size distribution is fitted. |
| Sample-specific | The size distribution and the ratio(s) are fitted jointly for each sample. |
| Globally fitted | One ratio set is shared by all selected samples, each keeping its own size distribution. |

Spheroid and cylinder ratios are fitted as $\ln\kappa$ inside a branch chosen by the starting value: a start below 0.95 restricts the ratio to [0.02, 1] (oblate or disc-like), a start above 1.05 to [1, 50] (prolate or rod-like), and a start in between to [0.1, 10]. Triaxial and prism ratios are encoded so that the ordering is always satisfied:

$$
\beta = 0.01 + 0.99\,\sigma(u_1), \qquad \gamma = 0.01 + (\beta - 0.01)\,\sigma(u_2), \qquad \sigma(u) = \frac{1}{1 + e^{-u}},
$$

which enforces $0.01 < \gamma \leq \beta < 1$. The ratio search is a deterministic multi-basin profile-likelihood survey around the selected branch, with the distribution coefficients re-optimised at every ratio. The reported covariance is the full joint Hessian, including distribution–shape terms and, for global fits, cross-sample terms. The report records the profile survey, optimiser disposition, correlation matrix, ratio intervals and warnings for restricted q ranges or competing likelihood basins.

### 18.10 Structural outputs

From the fitted bin fractions $\phi_j$, particle volumes $V_j$ and surface areas $S_j$ (Section 18.8), with phase densities $\rho_{m,1}$ and $\rho_{m,2}$:

| Output | Definition | Unit |
|---|---|---|
| Phase-2 volume fraction (porosity) | φ = ∑_j φ_j | dimensionless |
| Phase-1 volume fraction | 1 − φ | dimensionless |
| Number density in bin j | n_j = φ_j / V_j | cm⁻³ |
| Total number density | ∑_j n_j | cm⁻³ |
| Number probability | f_j = n_j / ∑_k n_k | dimensionless |
| Interfacial area density | S/V = ∑_j n_j S_j | m² cm⁻³ |
| Pore volume per gram of phase 1 | V_p = φ / [ρ_m,1 (1 − φ)] | cm³ g⁻¹ |
| Specific surface area, phase 1 | SSA₁ = (S/V) / [ρ_m,1 (1 − φ)] | m² g⁻¹ |
| Specific surface area, phase 2 | SSA₂ = (S/V) / (ρ_m,2 φ) | m² g⁻¹ |
| Bulk density | ρ_bulk = ρ_m,1 (1 − φ) + ρ_m,2 φ | g cm⁻³ |
| Phase-2 mass fraction | w₂ = ρ_m,2 φ / ρ_bulk | dimensionless |
| Forward intensity | I(0) = 10⁸ Δρ² ∑_j φ_j V_j | cm⁻¹ |
| Mean particle volume and surface | ∑_j f_j V_j and ∑_j f_j S_j | nm³, nm² |
| Mean radius by number, volume, area | ∑_j R_j w_j with weights f_j, φ_j/φ, or n_j S_j / (S/V) | nm |
| Mode radius by volume or area | Maximum of dφ/dlog₁₀R or of the area density per log₁₀R | nm |
| Quantiles | 5, 25, 50, 75, 95 % points of the number, volume and area distributions | nm |

Distribution arrays include number probability, number density by size, volume fraction by size, dφ/dR (nm⁻¹), dφ/dlog₁₀R, area density by size (m² cm⁻³ nm⁻¹), area density per log₁₀R, cumulative volume fraction, cumulative area fraction, and the bin-resolved I(0) contribution. Shape-specific mean dimensions (spheroid equatorial and polar diameters, cylinder radius, diameter and length, triaxial major, intermediate and minor dimensions, prism length, width and aperture) are reported number- and volume-weighted. A warning is issued when the recovered porosity exceeds **Porosity warning** (default 0.60).

### 18.11 Pore-size classes

Micro-, meso- and macropore shares follow the IUPAC definition based on **pore width**, the smallest pore dimension, not on the equivalent-sphere diameter:

| Model | Pore width w |
|---|---|
| Sphere | 2R |
| Spheroid | 2 min(a, c) |
| Cylinder | min(2R, L) |
| Triaxial ellipsoid | 2c |
| Rectangular prism | c (aperture) |

Micropores have w < 2 nm, mesopores 2 ≤ w ≤ 50 nm, and macropores w > 50 nm. Volume and area shares are reported for each class.

### 18.12 Classic MATSAS outputs (Rezaeyan et al. 2021)

For any fit in this family MATSAS also computes, on demand, the output set of the original MATSAS publication (Rezaeyan, Pipich and Busch 2021, Eqs. 16–18 and Table 2). With grain (phase-1) density $\rho_g$, bin volume fractions $\phi_k$ and bin interfacial area densities $S_{v,k}$:

$$
\mathrm{SSA} = \frac{1}{\rho_g}\sum_k S_{v,k}\ \ (\mathrm{m^2\,g^{-1}}), \qquad
\phi = \sum_k \phi_k, \qquad
V_p = \frac{1}{\rho_g}\sum_k \frac{\phi_k}{1 - \phi_k}\ \ (\mathrm{cm^3\,g^{-1}}).
$$

The set also includes incremental, cumulative, differential ($dV/dD$, $dA/dD$) and logarithmic-differential ($dV/d\log D$, $dA/d\log D$) pore volume and area distributions per gram of grain; porosity, pore volume and SSA split into micro-, meso- and macropores; the number probability density $f(r)$ (nm⁻¹) and the slope of its power law; the scattering slope $m$ of $\log I$ against $\log q$ and the fractal dimensions $D_f = 6 + m$ (whole range), $D_s = 6 + m_s$ (surface-fractal range, default 0.003–0.03 Å⁻¹) and $D_p = -m_p$ (pore-fractal range, default 0.0003–0.003 Å⁻¹); the incoherent background; SSQ, the mean squared log₁₀ residual; and the error sensitivity $d\,\mathrm{SSQ}/d\log_{10}(I_0)$ of each bin.

---

## 19. Random Two-Phase Media

These models describe statistically homogeneous two-phase media by a two-point correlation function $\gamma(r)$ rather than by discrete objects.

### 19.1 Random Two-Phase Correlation (Debye–Anderson–Brumberger)

$$
\gamma(r) = e^{-r/\xi}, \qquad I(q) = \frac{I(0)}{\left[1 + (q\xi)^2\right]^2} + B .
$$

### 19.2 Gaussian Random Correlation

$$
\gamma(r) = e^{-(r/\xi)^2}, \qquad I(q) = I(0)\,\exp\!\left(-\frac{(q\xi)^2}{4}\right) + B .
$$

### 19.3 Normalisation

In **Relative amplitude** mode, $I(0)$ is a free amplitude. In **Absolute contrast** mode it is fixed by the composition and contrast:

$$
I_{\mathrm{DAB}}(0) = 10^{8}\cdot 8\pi\,\phi(1-\phi)\,\Delta\rho^2\,\xi^3, \qquad
I_{\mathrm{Gauss}}(0) = 10^{8}\cdot \pi^{3/2}\,\phi(1-\phi)\,\Delta\rho^2\,\xi^3 .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| ξ | Correlation length | nm (Å inside the equations) |
| I(0) | Zero-angle amplitude | cm⁻¹ |
| φ | Volume fraction of one phase (supplied, 0 ≤ φ ≤ 1) | dimensionless |
| Δρ | SLD contrast (∣SLD₁ − SLD₂∣ from Properties when available) | Å⁻² in this equation |
| B | Model background | cm⁻¹ |

Fitted parameters: ξ, I(0) and B in relative mode; ξ and B in absolute mode, where φ and Δρ are supplied inputs (with optional uncertainties) because one curve cannot identify both. A warning is issued when the q range does not reach the low-q plateau ($q_{\min}\xi > 0.35$) or does not extend well beyond the crossover ($q_{\max}\xi < 3$). The correlation length is a statistical scale, not a pore radius.

---

## 20. Fractal Interfaces and Aggregates

### 20.1 Finite-Domain Surface Fractal

A rough interface with surface-fractal dimension $D_s$ between a lower structural cut-off $r_0$ and an upper cut-off $\xi$:

$$
I(q) = A\,\frac{\Phi(qr_0)^2\, C_s(q)}{\Phi(q_{\mathrm{ref}}r_0)^2\, C_s(q_{\mathrm{ref}})} + B, \qquad
C_s(q) = \Gamma(5 - D_s)\,\xi^{5-D_s}\left[1 + (q\xi)^2\right]^{-\frac{5-D_s}{2}}\,\frac{\sin\left[(D_s - 5)\arctan(q\xi)\right]}{q} .
$$

Negative values of the product are set to zero. The curve is normalised at the reference wavevector $q_{\mathrm{ref}} = \sqrt{q_{\mathrm{lo}} q_{\mathrm{hi}}}$, the geometric centre of the validity window

$$
q_{\mathrm{lo}} = \frac{5}{(3 - D_s)\,\xi}, \qquad q_{\mathrm{hi}} = \frac{1}{r_0},
$$

so that $A$ is the intensity at $q_{\mathrm{ref}}$.

| Symbol | Meaning | Unit |
|---|---|---|
| D_s | Surface-fractal dimension, 2 ≤ D_s < 3 | dimensionless |
| r₀ | Lower cut-off (building-block size) | nm |
| ξ | Upper cut-off (correlation length), ξ > r₀ | nm |
| A | Amplitude at q_ref | cm⁻¹ |
| B | Background | cm⁻¹ |

All five are fitted. Parameter sets with no validity window ($q_{\mathrm{lo}} \geq q_{\mathrm{hi}}$) are rejected. Warnings are issued when less than one decade of the retained q range lies inside the window, when part of the data lies outside it, and when $D_s$ is within 0.05 of a bound.

### 20.2 Diffuse-Interface Porod

A finite-domain Porod law damped by a Gaussian interfacial profile of width $\sigma$:

$$
I(q) = A\,\frac{\exp\left[-(q\sigma)^2\right]}{1 + (qL)^4} + B .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| L | Domain scale | nm |
| σ | Interface width (≥ 0) | nm |
| A | Amplitude | cm⁻¹ |
| B | Background | cm⁻¹ |

All four are fitted. The damping is distinct from instrumental dQ smearing; a warning is issued when $q_{\max}\sigma < 0.7$ because the damping is then weakly resolved.

### 20.3 Mass Fractal

Primary units of radius $r_0$ aggregated with mass-fractal dimension $D_m$ up to a correlation length $\xi$:

$$
I(q) = A\,\Phi(qr_0)^2\,\frac{C_m(q)}{C_m(0)} + B, \qquad
C_m(q) = \Gamma(D_m - 1)\,\xi^{D_m - 1}\left[1 + (q\xi)^2\right]^{-\frac{D_m - 1}{2}}\,\frac{\sin\left[(D_m - 1)\arctan(q\xi)\right]}{q},
$$

with $C_m(0) = \Gamma(D_m)\,\xi^{D_m}$, so that $A$ is the forward intensity.

| Symbol | Meaning | Unit |
|---|---|---|
| D_m | Mass-fractal dimension, 1 < D_m < 3 | dimensionless |
| r₀ | Primary-unit radius | nm |
| ξ | Aggregate correlation length, ξ > r₀ | nm |
| A | Forward amplitude | cm⁻¹ |
| B | Background | cm⁻¹ |

All five are fitted. A warning is issued when less than one decade of q lies between $1/\xi$ and $1/r_0$.

### 20.4 Combined Mass-Surface Fractal

Mass-fractal aggregates of surface-fractal primary units:

$$
I(q) = A\left[1 + q^2 a\right]^{-D_m/2}\left[1 + q^2 b\right]^{-(6 - D_s - D_m)/2} + B, \qquad
a = \frac{2R_{g,\mathrm{agg}}^2}{3D_m}, \qquad b = \frac{2R_{g,\mathrm{prim}}^2}{3(6 - D_s - D_m)} .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| D_m | Mass-fractal dimension, 1 < D_m < 3 | dimensionless |
| D_s | Surface-fractal dimension, 2 ≤ D_s < 3, with D_m + D_s < 6 | dimensionless |
| R_g,prim | Primary-unit radius of gyration | nm |
| R_g,agg | Aggregate radius of gyration, > R_g,prim | nm |
| A, B | Amplitude and background | cm⁻¹ |

All six are fitted. Warnings are issued when the two scales are separated by less than a factor of 10 and when the q range does not cover both crossovers.

---

## 21. Hierarchical and Bicontinuous Media

### 21.1 Multilevel Unified Scattering (Beaucage)

One to three structural levels $l$, ordered from largest to smallest radius of gyration:

$$
I(q) = \sum_{l=1}^{L}\left\{G_l\,e^{-q^2R_{g,l}^2/3} + B_l\,e^{-q^2R_{g,l+1}^2/3}\left[\frac{\mathrm{erf}\left(qR_{g,l}/\sqrt{6}\right)^3}{q}\right]^{P_l}\right\} + B, \qquad R_{g,L+1} = 0 .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| L | Number of levels (1 to 3) | integer |
| R_g,l | Radius of gyration of level l, strictly decreasing with l | nm |
| G_l | Guinier prefactor of level l | cm⁻¹ |
| B_l | Power-law prefactor of level l ("Power scales") | cm⁻¹ Å^(−P_l) |
| P_l | Power-law exponent of level l, 1 ≤ P_l ≤ 4 | dimensionless |
| B | Background | cm⁻¹ |

The factor $e^{-q^2R_{g,l+1}^2/3}$ cuts off the power law of level $l$ at the size of the next smaller level. All $4L + 1$ parameters are fitted. Warnings are issued when adjacent levels differ by less than a factor of 2 in $R_g$ and when a crossover $1/R_{g,l}$ lies outside the q range.

### 21.2 Teubner–Strey

A bicontinuous (microemulsion-like) structure with quasi-periodicity $d$ and correlation length $\xi$:

$$
I(q) = A\,\frac{a_2}{a_2 + c_1 q^2 + c_2 q^4} + B, \qquad
a_2 = \left[1 + \left(\frac{2\pi\xi}{d}\right)^2\right]^2, \quad
c_1 = 2\xi^2\left[1 - \left(\frac{2\pi\xi}{d}\right)^2\right], \quad
c_2 = \xi^4 .
$$

The model is restricted to the peaked domain $c_1 < 0$ (that is $2\pi\xi > d$). The peak lies at $q_{\mathrm{peak}} = \sqrt{-c_1/(2c_2)}$ and the effective spacing $2\pi/q_{\mathrm{peak}}$ is reported.

| Symbol | Meaning | Unit |
|---|---|---|
| d | Periodicity | nm |
| ξ | Correlation length | nm |
| A | Amplitude, I(0) − B | cm⁻¹ |
| B | Background | cm⁻¹ |

All four are fitted. A warning is issued when the peak lies outside the q range.

### 21.3 Broad Correlation Peak

An empirical Lorentzian peak with a Porod tail:

$$
I(q) = \frac{C}{1 + \left(|q - q_0|\,\xi\right)^2} + \frac{A_P}{q^4} + B .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| q₀ | Peak position | Å⁻¹ |
| ξ | Correlation length (inverse peak width) | nm |
| C | Peak scale | cm⁻¹ |
| A_P | Q⁻⁴ tail scale | cm⁻¹ Å⁻⁴ |
| B | Background | cm⁻¹ |

All five are fitted. This is a validity-restricted descriptive model, distinct from Teubner–Strey; a warning is issued when $q_0$ lies outside the data.

---

## 22. Core-Shell, Coatings, and Adsorbed Layers

The three core-shell models describe a dilute population of particles or pores made of a homogeneous core of SLD $\rho_c$ surrounded by a shell of uniform thickness and SLD $\rho_s$, embedded in a matrix of SLD $\rho_m$. They are used for coated grains, pores lined with an adsorbed or precipitated layer, and bubbles with a dense skin.

### 22.1 Scattering amplitude

For one particle with core volume $V_c$ and outer volume $V_o$ (core plus shell), the amplitude is the sum of two homogeneous-body amplitudes with signed contrasts:

$$
F(q) = (\rho_c - \rho_s)\,V_c\,f_c(q) + (\rho_s - \rho_m)\,V_o\,f_o(q) .
$$

The shape amplitudes $f$ are normalised so that $f(0) = 1$:

| Model | Core and outer amplitude | Orientation average |
|---|---|---|
| Polydisperse Core-Shell Sphere | Φ(qR_c) and Φ(qR_o) with R_o = R_c + t | None (isotropic) |
| Polydisperse Core-Shell Spheroid | Φ(qR_c(μ)) and Φ(qR_o(μ)) with R(μ) = √(R_e²(1 − μ²) + R_p²μ²) | Gauss–Legendre over μ ∈ [0, 1] |
| Polydisperse Core-Shell Cylinder | sinc(qLμ/2) · 2J₁(qR√(1 − μ²))/(qR√(1 − μ²)) for core and outer cylinder | Gauss–Legendre over μ ∈ [0, 1] |

where $\Phi(x) = 3(\sin x - x\cos x)/x^3$ is the sphere amplitude (Section 1.3). For the spheroid, the core has equatorial radius $R_{e,c} = R_c$ and polar radius $R_{p,c} = \epsilon R_c$; the shell adds $t$ at the equator and $t\,\epsilon_s$ at the pole. For the cylinder, the core has radius $R_c$ and length $L_c = 2R_c\,(L/2R)$; the shell adds $t$ to the radius and $2t$ to the length (end caps are coated). The orientation-averaged squared amplitude is $\langle F^2\rangle_\mu = \sum_k w_k F^2(q, \mu_k)$.

### 22.2 Polydispersity and normalisation

The intensity follows the SasView polydispersity convention, so that **scale** equals the particle (outer) volume fraction for any distribution width:

$$
I(q) = s \cdot 10^{-4}\,\frac{\left\langle F^2(q)\right\rangle_D}{\left\langle V_o\right\rangle_D} + B .
$$

$\langle\cdot\rangle_D$ is a number-weighted average over the size distribution, evaluated by Gauss–Hermite quadrature of a normal distribution with relative width (coefficient of variation) $w$. The factor $10^{-4}$ converts $(10^{-6}\,\mathrm{Å}^{-2})^2\,\mathrm{Å}^3$ to cm⁻¹. Two distribution modes are offered:

| Distribution mode | Distributed coordinate | Fixed coordinate |
|---|---|---|
| Total-size distribution, fixed shell thickness | Outer radius R_o = R_c + t, mean R̄_c + t | Shell thickness t |
| Shell-thickness distribution, fixed core size | Shell thickness t, mean t̄ | Core radius R_c |

In total-size mode, 17 Gauss–Hermite nodes are used for $w \leq 0.12$ and 33 nodes for broader distributions. Nodes whose derived core radius would be zero or negative are removed and the remaining weights are renormalised; this truncates the normal distribution at zero core size. If more than 5 % of the distribution would be removed, the parameter set is rejected; otherwise the truncated share is reported and a warning states that the fitted width describes the truncated distribution. Shell-thickness mode uses 17 nodes.

| Symbol | Meaning | Unit |
|---|---|---|
| R_c | Core radius (mean in shell-thickness mode) | nm |
| t | Shell thickness (mean in shell-thickness mode) | nm |
| ε | Core axial ratio R_p/R_e (spheroid) | dimensionless |
| ε_s | Polar/equatorial shell-thickness ratio (spheroid) | dimensionless |
| L/(2R) | Core length-to-diameter ratio (cylinder) | dimensionless |
| ρ_c, ρ_s, ρ_m | Core, shell and matrix SLD | 10⁻⁶ Å⁻² |
| w | Distribution width (σ/mean), 0 to 0.50 | dimensionless |
| V_c, V_o | Core and outer particle volume | Å³ |
| s | Scale, the outer volume fraction | dimensionless |
| B | Background | cm⁻¹ |
| μ | Cosine of the angle between q and the particle axis | dimensionless |

### 22.3 Contrast source and fitted parameters

**Matrix SLD** and **Core SLD** are entered in the panel. When the Properties table holds SLD₁ for a dataset, it replaces the matrix SLD; when it holds SLD₂, it replaces the core SLD. The shell SLD is always a fitted parameter. The fitted vector is

$$
\mathbf{\theta} = \left(R_c,\ t,\ \rho_s,\ w,\ s,\ B\right),
$$

with the spheroid and cylinder shape ratios and the orientation order (default 48, minimum 12) held at their entered values. Because the core-shell objective has several local minima, the fit first screens a coarse grid of outer size, shell share of the outer size and shell SLD; for each grid point the scale and background are solved linearly. The best grid point and the entered values are both used as starting points, the better one first, and the fit with the lower $\chi^2$ is kept. A fit of the cylinder model can take up to about 40 s.

### 22.4 Reported quantities and warnings

The result reports the core, shell and total radius, the mean core, outer and shell volumes, the mean outer surface area (Knud Thomsen approximation for the spheroid, $p = 1.6075$), the contrasts $\rho_c - \rho_s$ and $\rho_s - \rho_m$, the node-by-node size distribution, and the number-, area- and volume-weighted cumulative fractions. Warnings are issued when:

- the low-q plateau is not reached ($q_{\min}\,R_o > 0.5$), so total size is weakly constrained;
- the shell is too thin for the q range ($q_{\max}\,t < 1$);
- one boundary has less than 8 % of the core–matrix contrast, so layer thickness and SLD are poorly identifiable;
- all three SLDs are matched (no structural information);
- the width exceeds 0.30, which damps oscillations and confounds shell thickness;
- the orientation order is below 32 (spheroid and cylinder).

---

## 23. Layered, Slit-Pore, and Clay Structures

These models describe randomly oriented sheets: clay platelets, lamellar mesophases, slit pores and fracture sets. A layer of thickness $t$ and SLD $\rho_L$ is separated from the next by a gap (pore aperture) $g$ filled with fluid of SLD $\rho_F$; the repeat spacing is $d = t + g$.

### 23.1 Single sheet

The intensity of laterally infinite, randomly oriented sheets is

$$
I_{\mathrm{L}}(q) = s \cdot 10^{-4}\,\frac{2\pi\,\Delta\rho^2\,t}{q^2}\,\mathrm{sinc}^2\!\left(\frac{qt}{2}\right), \qquad \Delta\rho = \rho_L - \rho_F ,
$$

with $\mathrm{sinc}(x) = \sin x / x$, $t$ in Å and $q$ in Å⁻¹. This equals the SasView lamellar model, $2\pi P(q)/(q^2 t)$ with $P(q) = 4\Delta\rho^2\sin^2(qt/2)/q^2$. Here $s$ is the volume fraction of sheet material (not of pores). The **Single Lamella** model averages $I_{\mathrm{L}}$ over a normal thickness distribution of relative width **Thickness CV** (17 Gauss–Hermite nodes).

### 23.2 Stacks of N sheets

Stack models multiply the single-sheet intensity by a one-dimensional structure factor for $N$ parallel sheets:

$$
I(q) = I_{\mathrm{L}}(q)\,S_N(q) + B, \qquad
S_N(q) = 1 + 2\sum_{k=1}^{N-1}\left(1 - \frac{k}{N}\right)\cos(kqd)\,D_k(q) .
$$

The three stack models differ only in the damping factor $D_k$ that describes how the position correlation between sheets $k$ apart is lost:

| Model | Damping D_k(q) | Physical meaning |
|---|---|---|
| Finite Lamellar / Slit-Pore Stack | exp(−½ (q d σ_d k)²) | Spacing errors are fully correlated (a uniform strain); the spread grows in proportion to k |
| Paracrystalline Stack | exp(−½ (q d σ_d)² k) | Independent spacing fluctuations accumulate (paracrystal); the variance grows in proportion to k |
| Caillé-Type Fluctuating Stack | exp(−(qd)² α_k), α_k = η/(4π²)·(ln πk + γ_E) | Thermal undulations of flexible membranes; the variance grows logarithmically with k |

| Symbol | Meaning | Unit |
|---|---|---|
| t | Layer (wall) thickness | nm |
| g | Aperture (gap) between layers | nm |
| d = t + g | Repeat spacing | nm |
| N | Number of layers in a stack, 1 to 500 | integer |
| σ_d | Spacing disorder, standard deviation relative to d, 0 to 0.5 | dimensionless |
| η | Caillé parameter, 0 to 0.8 | dimensionless |
| γ_E | Euler–Mascheroni constant, 0.5772 | dimensionless |
| ρ_L, ρ_F | Layer and pore-fluid SLD | 10⁻⁶ Å⁻² |
| s | Scale, sheet-material volume fraction | dimensionless |
| B | Background | cm⁻¹ |

The first-order Bragg peak is at $q_1 = 2\pi/d$. The overall stack thickness $Nt + (N-1)g$ is reported.

### 23.3 Contrast source and fitted parameters

**Layer SLD** and **Pore-fluid SLD** are entered in the panel; Properties SLD₁ replaces the layer SLD and SLD₂ replaces the pore-fluid SLD. The fitted parameters are:

| Model | Fitted |
|---|---|
| Single Lamella | t, thickness CV, s, B |
| Finite Lamellar / Slit-Pore Stack | t, g, σ_d, s, B, and N when **Fit layer count** is on |
| Paracrystalline Stack | t, g, σ_d, s, B, and N when **Fit layer count** is on |
| Caillé-Type Fluctuating Stack | t, g, η, s, B, and N when **Fit layer count** is on |

The scale is bounded above by 1 only when the data are on an absolute scale. Stack fits screen a grid of starting spacings derived from Bragg peaks found in $I(q)\,q^2$. When **Fit layer count** is on (the default), $N$ is first relaxed to a continuous variable and fitted, then the integer counts around that value are scanned and the one with the lowest $\chi^2$ is kept; the entered count is only the starting value.

**Globally link swelling series** fits several selected datasets together as a swelling series: the layer thickness $t$ is shared, and each dataset has its own gap $g_i$ (and own scale and background). This describes clays that swell by changing the interlayer water while the sheets stay the same.

### 23.4 Warnings

Warnings are issued when fewer than two Bragg orders lie inside the q range (thickness, aperture and disorder may then not be separable), when the low-q side of the first peak is poorly covered ($q_{\min} > 0.6\,q_1$), when $N > 200$ (indistinguishable from an infinite stack), when $\eta > 0.6$, when the layer and fluid are contrast matched, and, for the single lamella, as a reminder that the scale is the sheet-material fraction. A stack with no Bragg peak in the q range is not identifiable.

---

## 24. Pore Spatial Correlations and Interactions

These models describe concentrated populations of spheres whose positions are correlated. The intensity is the product of a form factor and a structure factor in the decoupling (monodisperse structure factor) approximation:

$$
I(q) = A\,\left\langle P(q)\right\rangle\,S(q) + B .
$$

### 24.1 Form factor

$P(q) = \Phi^2(qR)$ is the homogeneous-sphere form factor with $P(0) = 1$. When **Radius polydispersity** $p = \sigma_R/\bar R$ is greater than zero, $\langle P(q)\rangle$ is the volume-squared weighted average over a Schulz distribution,

$$
f(R) \propto x^{z}e^{-(z+1)x}, \quad x = R/\bar R, \quad z = \frac{1}{p^2} - 1, \qquad
\left\langle P(q)\right\rangle = \frac{\int f(R)\,R^6\,\Phi^2(qR)\,dR}{\int f(R)\,R^6\,dR},
$$

evaluated on 61 radii from $\max(\bar R(1-5p), 10^{-3}\bar R)$ to $\bar R(1+6p)$. $S(q)$ is always evaluated at the mean radius. $p$ is limited to 0.5 and is fitted when it is entered as a positive value.

### 24.2 Structure factors

In all four models $R$ is the effective interaction radius, $\sigma = 2R$ the hard-core diameter, $\phi$ the volume fraction, and $x = q\sigma$ with $q$ in Å⁻¹ and $\sigma$ in Å.

**Hard sphere (Percus–Yevick).** With

$$
\alpha = \frac{(1+2\phi)^2}{(1-\phi)^4}, \qquad \beta = -6\phi\,\frac{(1+\phi/2)^2}{(1-\phi)^4}, \qquad \gamma = \frac{\phi\,\alpha}{2},
$$

$$
G(x) = \frac{\alpha(\sin x - x\cos x)}{x^2} + \frac{\beta\left[2x\sin x - (x^2-2)\cos x - 2\right]}{x^3} + \frac{\gamma\left[(4x^3-24x)\sin x - (x^4-12x^2+24)\cos x + 24\right]}{x^5},
$$

$$
S_{\mathrm{HS}}(q) = \frac{1}{1 + 24\phi\,G(x)/x} .
$$

Series expansions are used for $x < 0.05$, and $S(0) = 1/\alpha$. Qualified for $0 \leq \phi < 0.60$.

**Sticky hard sphere (Baxter, Menon perturbative solution).** With perturbation $\epsilon$ (the well width relative to the diameter) and stickiness $\tau$, the perturbed packing fraction and diameter are $\eta = \phi/(1-\epsilon)^3$ and $\sigma' = 2R/(1-\epsilon)$. The adhesion parameter $\lambda$ is the smaller root of

$$
\frac{\eta}{12}\lambda^2 - \left(\tau + \frac{\eta}{1-\eta}\right)\lambda + \frac{1 + \eta/2}{(1-\eta)^2} = 0 ,
$$

and with $\mu = \lambda\eta(1-\eta)$, which must satisfy $\mu \leq 1 + 2\eta$,

$$
a = \frac{1 + 2\eta - \mu}{(1-\eta)^2}, \qquad b = \frac{\mu - 3\eta}{2(1-\eta)^2}, \qquad k = q\sigma' ,
$$

$$
A(k) = 1 + 12\eta\left[\frac{a(\sin k - k\cos k)}{k^3} + \frac{b(1-\cos k)}{k^2} - \frac{\lambda\sin k}{12k}\right],
$$

$$
B(k) = 12\eta\left[a\left(\frac{1}{2k} - \frac{\sin k}{k^2} + \frac{1-\cos k}{k^3}\right) + b\left(\frac{1}{k} - \frac{\sin k}{k^2}\right) - \frac{\lambda(1-\cos k)}{12k}\right],
$$

$$
S_{\mathrm{SHS}}(q) = \frac{1}{A^2(k) + B^2(k)} .
$$

Qualified for $0.01 \leq \epsilon \leq 0.10$, $\tau > 0$ and $\eta < 0.60$. Smaller $\tau$ means stronger attraction.

**Square well (mean spherical approximation, Sharma and Sharma).** With well depth $\varepsilon/k_BT$ and well width $\lambda$ (outer well radius divided by the hard-core diameter),

$$
\alpha = \frac{(1+2\phi)^2 + \phi^3(\phi-4)}{(1-\phi)^4}, \quad
\beta = -\frac{\phi}{3}\,\frac{18 + 20\phi - 12\phi^2 + \phi^4}{(1-\phi)^4}, \quad
\gamma = \frac{\phi}{2}\,\alpha ,
$$

$$
c(x) = -\frac{24\phi}{x^6}\left\{\alpha x^3(\sin x - x\cos x) + 2\beta x^2\left[x\sin x - (x^2/2 - 1)\cos x - 1\right] + \gamma\left[(4x^3 - 24x)\sin x - (x^4 - 12x^2 + 24)\cos x + 24\right] - \frac{\varepsilon}{k_BT}x^3\left[\sin\lambda x + x(\cos x - \lambda\cos\lambda x) - \sin x\right]\right\},
$$

$$
S_{\mathrm{SW}}(q) = \frac{1}{1 - c(x)} .
$$

This expression is validity-restricted to $0 < \phi < 0.08$, $0 \leq \varepsilon/k_BT < 1.5$ and $1 < \lambda \leq 1.5$; MATSAS refuses parameters outside that domain and always issues a validity warning.

**Screened charge (reference random-phase approximation).** A Yukawa repulsion between spheres of charge $Z$ is added to the hard-sphere reference in the random-phase approximation:

$$
S_{\mathrm{SC}}(q) = \left[\frac{1}{S_{\mathrm{HS}}(q)} + \frac{4\pi n\,Z^2\ell_B}{q^2 + \kappa^2}\,\frac{e^{2R\kappa}}{(1+R\kappa)^2}\right]^{-1},
\qquad n = \frac{3\phi}{4\pi R^3}, \qquad \ell_B = \frac{e^2}{4\pi\varepsilon_0\varepsilon_r k_B T},
$$

with $q$ in nm⁻¹ and $R$, $\kappa^{-1}$ and $\ell_B$ in nm. This is not the Hayter–Penfold mean spherical approximation, and charge and screening length can be strongly correlated over a narrow q window. The temperature is taken from the dataset's Properties T (°C, converted to K); the panel value **Temperature (K), used when Properties T is blank** is the fallback. Qualified for $2R\kappa \leq 50$.

| Symbol | Meaning | Unit |
|---|---|---|
| R | Effective interaction radius (half the hard-core contact distance) | nm |
| φ | Volume fraction of interacting spheres, 0 to 0.60 | dimensionless |
| p | Radius polydispersity σ_R/R̄ (Schulz), 0 to 0.5 | dimensionless |
| τ | Stickiness (Baxter parameter) | dimensionless |
| ε | Perturbation, well width relative to the diameter, 0.01 to 0.10 | dimensionless |
| ε/k_BT | Square-well depth | units of k_BT |
| λ | Square-well width / diameter | dimensionless |
| Z | Particle charge | elementary charges e |
| κ⁻¹ | Debye screening length | nm |
| T | Temperature | K |
| ε_r | Relative dielectric constant of the medium (78.3 for water at 25 °C) | dimensionless |
| ℓ_B | Bjerrum length | nm |
| n | Number density of spheres | nm⁻³ |
| A | Model scale | cm⁻¹ |
| B | Background | cm⁻¹ |

### 24.3 Fitted parameters and outputs

All models fit $R$, $\phi$, $A$ and $B$ (and $p$ when positive). In addition, the sticky model fits $\tau$, the square-well model fits the depth and width, and the screened-charge model fits $Z$ and $\kappa^{-1}$. The result reports $P(q)$ and $S(q)$ separately, the position of the interaction peak, the compressibility limit $S(q\to 0)$ and the mean centre-to-centre spacing $(4\pi R^3/3\phi)^{1/3}$. Warnings are issued when $q_{\min}R > 0.5$ (the low-q compressibility limit is not constrained), when $q_{\max}R < 5$ (the approach of $S$ to 1 is not established) and when $\phi < 0.01$ (interactions are weakly identifiable).

---

## 25. Multiphase and Contrast-Variation Media

Both models describe a random three-component medium (for example solid, open pores filled with fluid, and a second pore fluid or a third mineral) with a Debye–Anderson–Brumberger correlation function shared by all component pairs.

### 25.1 Forward model

With component volume fractions $\phi_1$ (solid), $\phi_3$ (third component) and $\phi_2 = 1 - \phi_1 - \phi_3$, and SLDs $\rho_1$, $\rho_2$, $\rho_3$ for dataset $i$, the contrast variance is

$$
K_i = \sum_{j<k}\phi_j\phi_k\left(\rho_{j,i} - \rho_{k,i}\right)^2 ,
$$

and the intensity is

$$
I_i(q) = c\,\frac{8\pi K_i\,\xi^3}{\left(1 + q^2\xi^2\right)^2}\cdot 10^{8} + B_i ,
$$

with $\xi$ in Å, SLDs in Å⁻², and $10^8$ converting Å⁻¹ to cm⁻¹. The theoretical invariant is $Q = 2\pi^2 K_i$ (Å⁻⁴). When an SLD uncertainty $\sigma_\rho$ is given, it is propagated to the intensity through $\partial K/\partial\rho_j = 2\phi_j\sum_{k≠ j}\phi_k(\rho_j - \rho_k)$ and reported as a property-uncertainty band.

| Symbol | Meaning | Unit |
|---|---|---|
| φ₁ | Solid fraction | dimensionless |
| φ₃ | Third-component fraction | dimensionless |
| φ₂ | Second-component fraction, 1 − φ₁ − φ₃ | dimensionless |
| ρ₁, ρ₂, ρ₃ | Component SLDs from Properties SLD₁, SLD₂, SLD₃ | 10⁻⁶ Å⁻² |
| K | Contrast variance | Å⁻⁴ |
| ξ | Shared correlation length | nm (Å in the equation) |
| c | Shared calibration scale, 0 to 10 | dimensionless |
| B_i | Background of dataset i | cm⁻¹ |
| σ_ρ | SLD uncertainty | 10⁻⁶ Å⁻² |

### 25.2 The two models

**Reference-Assisted Three-Component Correlation** is intended for one dataset, or a few, where the fractions come from an independent reference: typically the three-phase invariant inversion (Section 16) or a porosity measurement. The **reference provenance** text records where the fractions came from and is written to the report.

**Joint Contrast-Series Correlation** fits a contrast-variation series, for example the same sample with different H₂O/D₂O mixtures in the pores, where each dataset has a different SLD triplet but the same structure. Sharing $\xi$ and $c$ across the series is what makes the contrast series informative.

Both models take $\rho_1$, $\rho_2$ and $\rho_3$ per dataset from the Properties table; all three are required. The fractions are fixed at the entered values. The fitted parameters are the shared $\xi$, the shared $c$ and one background $B_i$ per dataset. A series may not mix SANS and SAXS data. For SAXS series measured at different X-ray energies, MATSAS blocks the analysis if any energy lies near an absorption edge of an element in the declared composition (anomalous scattering, Section 2.4), and otherwise warns that the conventional scalar SLD treatment is assumed. A single dataset is analysed but joint identifiability is not claimed.

---

## 26. P-T Sorption Systems

The **Free-Gas plus Sorbed-Layer plus Matrix** model describes a gas-filled porous solid measured at several pressures and temperatures. Each pore holds free gas in its core and a dense adsorbed (sorbed) layer on its wall. There is no liquid phase.

### 26.1 Gas properties

The free-gas density at each state $(P, T)$ comes from the first available source:

1. the dataset's Properties SLD₂ (used directly as the free-gas SLD);
2. the dataset's Properties ρ₂ (density, converted to SLD from the gas formula);
3. the Peng–Robinson equation of state for the selected gas.

The Peng–Robinson equation is

$$
P = \frac{RT}{V_m - b} - \frac{a\,\alpha(T)}{V_m^2 + 2bV_m - b^2}, \qquad
a = 0.45724\,\frac{R^2T_c^2}{P_c}, \quad b = 0.07780\,\frac{RT_c}{P_c},
$$

$$
\alpha(T) = \left[1 + k\left(1 - \sqrt{T/T_c}\right)\right]^2, \qquad k = 0.37464 + 1.54226\,\omega - 0.26992\,\omega^2 .
$$

It is solved as a cubic in the compressibility factor $Z = PV_m/RT$; when there are three real roots, the one with the lowest fugacity (the stable phase) is used. The density is $\rho_g = PM/(ZRT)$. The equation of state is used between $10^{-4}$ and 100 MPa. It is about 10 % low for CO₂ in the dense supercritical region; enter measured densities in Properties ρ₂ when accuracy matters there.

| Gas | M (g mol⁻¹) | T_c (K) | P_c (MPa) | ω | Default sorbed density (g cm⁻³) |
|---|---|---|---|---|---|
| CO2 | 44.0095 | 304.128 | 7.3773 | 0.22394 | 1.178 |
| CH4 | 16.0425 | 190.564 | 4.5992 | 0.01142 | 0.4224 |
| CD4 | 20.0676 | 190.564 | 4.5992 | 0.01142 | 0.528 |
| N2 | 28.0134 | 126.192 | 3.3958 | 0.0372 | 0.8061 |
| Ar | 39.948 | 150.687 | 4.863 | −0.00219 | 1.3954 |
| H2 | 2.01588 | 33.145 | 1.2964 | −0.219 | 0.07085 |
| He | 4.002602 | 5.1953 | 0.22832 | −0.390 | 0.1250 |
| C2H6 | 30.069 | 305.322 | 4.8722 | 0.0995 | 0.5446 |

Critical constants are from the NIST Chemistry WebBook and Poling, Prausnitz and O'Connell (2001). CD₄ uses the critical constants of CH₄, and its sorbed density is that of CH₄ scaled by molar mass. The default sorbed densities are starting values (close to the liquid density at the normal boiling point) that should be replaced by measured or preferred values. The SLD of a gas follows from its formula and density with the neutron or X-ray calculator of Section 2. A **Custom** gas has no equation of state, so its SLDs must be given in the Properties table. The **Gas property uncertainty** (relative, default 0.02) is propagated to the gas SLD.

### 26.2 Sorbed-layer thickness

The thickness of the adsorbed layer follows a Langmuir isotherm:

$$
t(P) = t_{\max}\,\frac{P}{P_L + P} ,
$$

capped in each pore at $0.95R$ so that a free-gas core always remains.

### 26.3 Pore population and intensity

Pore radii follow a lognormal distribution with median $R_m$ and coefficient of variation $\mathrm{CV}$, so $\sigma_{\ln} = \sqrt{\ln(1 + \mathrm{CV}^2)}$, evaluated with 28 quadrature nodes. For a pore of radius $R$ with outer volume $V_o = \frac{4}{3}\pi R^3$ and free-gas core volume $V_c = \frac{4}{3}\pi(R - t)^3$, the amplitude is

$$
F(q, R) = (\rho_a - \rho_m)\,V_o\,\Phi(qR) + (\rho_g - \rho_a)\,V_c\,\Phi\left(q(R - t)\right),
$$

where $\rho_a$, $\rho_g$ and $\rho_m$ are the SLDs of the sorbed phase, the free gas and the matrix. The pore intensity, normalised so that $\phi_p$ is the pore volume fraction, is

$$
I_{\mathrm{pore}}(q) = \phi_p\,\frac{\left\langle F^2(q,R)\right\rangle_R}{\left\langle V_o\right\rangle_R}\cdot 10^{8},
$$

with SLDs in Å⁻² and volumes in Å³. A Debye–Anderson–Brumberger term describes scattering from the matrix itself (for example clay or organic heterogeneity that does not change with pressure):

$$
I(q; P, T) = I_{\mathrm{pore}}(q; P, T) + \frac{A_m}{\left(1 + q^2\xi_m^2\right)^2} + B .
$$

### 26.4 Symbols

| Symbol | Meaning | Unit |
|---|---|---|
| P | Pressure of the dataset (Properties) | MPa |
| T | Temperature of the dataset (Properties, °C; K in the equation of state) | K |
| ρ_g | Free-gas SLD (from Properties SLD₂, ρ₂ or Peng–Robinson) | 10⁻⁶ Å⁻² |
| ρ_a | Sorbed-phase SLD (from Properties SLD₃, ρ₃ or the panel sorbed density) | 10⁻⁶ Å⁻² |
| ρ_m | Matrix SLD (panel, or Properties SLD₁) | 10⁻⁶ Å⁻² |
| R_m | Pore median radius | nm |
| CV | Coefficient of variation of the pore radius, 0 to 0.6 | dimensionless |
| φ_p | Pore volume fraction, 0 to 0.6 | dimensionless |
| t_max | Sorbed-layer capacity (thickness at P → ∞), 0 to 20 | nm |
| P_L | Langmuir pressure (P at which t = t_max/2), 0.01 to 100 | MPa |
| t | Sorbed-layer thickness at P | nm |
| A_m | Matrix amplitude | cm⁻¹ |
| ξ_m | Matrix correlation length | nm |
| B | Background | cm⁻¹ |
| T_c, P_c, ω, M | Critical temperature, critical pressure, acentric factor and molar mass of the gas | K, MPa, –, g mol⁻¹ |

### 26.5 Properties mapping and fitting

| Properties column | Role in the sorption model |
|---|---|
| P (MPa), T (°C) | State of each dataset; required for every dataset |
| SLD₁ | Matrix SLD (replaces the panel value) |
| SLD₂ | Free-gas SLD |
| ρ₂ | Free-gas density, used when SLD₂ is blank |
| SLD₃ | Sorbed-phase SLD |
| ρ₃ | Sorbed-phase density, used when SLD₃ is blank |

When neither SLD₃ nor ρ₃ is given, the panel **Sorbed-phase density** is used, and when that is blank the gas default from the table above is used. The model is fitted globally to all selected datasets at once: $t_{\max}$, $P_L$, $R_m$, $\phi_p$, $A_m$ and $B$ are shared across the pressure series, while each dataset has its own $P$, $T$ and gas properties. The pore CV and $\xi_m$ are held at their entered values.

The result reports, per state, the gas density and its source, the free-gas and sorbed SLDs, the layer thickness $t$, the sorbed-phase volume fraction and the free-gas fraction,

$$
\phi_a = \phi_p\,\frac{\left\langle V_o - V_c\right\rangle_R}{\left\langle V_o\right\rangle_R}, \qquad \phi_{g} = \phi_p - \phi_a ,
$$

and the excess sorbed mass per unit sample volume, $m_{\mathrm{ex}} = \phi_a(\rho_{a,\mathrm{mass}} - \rho_{g,\mathrm{mass}})$ in g cm⁻³. Series diagnostics state whether the sorbed amount rises monotonically with pressure, count the reversals of the pressure path, and flag hysteresis when the path reverses and the response is not monotonic. These per-state values are listed on the **Report** page and written to the exported results; fit statistics can be plotted against pressure, temperature, phase densities or SLDs in the **Results** tab.

A legacy gas-density entry stored in projects saved before per-state Properties densities existed is still read (blank, one value, or `pressure:density` pairs such as `8:0.42, 10:0.63`).

---

## 27. P-T Exsolution/Dissolution Systems

The **Free-Gas Exsolution/Dissolution Population** model describes gas bubbles that come out of solution in a pore liquid when the pressure falls below an onset pressure, and redissolve when it rises again. The gas options and the free-gas property chain are the same as in Section 26.1.

### 27.1 Bubble population

Below the onset pressure the driving force is $\Delta P = \max(P_{\mathrm{on}} - P,\ 0)$. The free-gas volume fraction and the median bubble radius grow linearly with it:

$$
\phi_g(P) = \min\left(s_\phi\,\Delta P,\ 0.45\right), \qquad R_b(P) = \max\left(R_{\mathrm{on}} + s_R\,\Delta P,\ 0.05\ \mathrm{nm}\right).
$$

Bubble radii follow a lognormal distribution with median $R_b$ and coefficient of variation $\mathrm{CV}_b$ (28 nodes). The intensity is

$$
I(q; P, T) = \phi_g\,(\rho_g - \rho_\ell)^2\,\frac{\left\langle V^2\,\Phi^2(qR)\right\rangle_R}{\left\langle V\right\rangle_R}\cdot 10^{8} + \frac{A_m}{\left(1 + q^2\xi_m^2\right)^2} + B .
$$

Above the onset pressure $\phi_g = 0$ and only the matrix term and background remain.

| Symbol | Meaning | Unit |
|---|---|---|
| P_on | Onset (bubble-point) pressure | MPa |
| s_φ | Gas-fraction slope, 0 to 0.5 | MPa⁻¹ |
| R_on | Median bubble radius at onset | nm |
| s_R | Bubble growth rate | nm MPa⁻¹ |
| CV_b | Bubble-radius coefficient of variation, 0 to 0.6 | dimensionless |
| φ_g | Free-gas volume fraction, at most 0.45 | dimensionless |
| R_b | Median bubble radius at P | nm |
| ρ_g | Free-gas SLD | 10⁻⁶ Å⁻² |
| ρ_ℓ | Pore-liquid SLD | 10⁻⁶ Å⁻² |
| V | Bubble volume, 4πR³/3 | Å³ |
| A_m, ξ_m, B | Matrix amplitude, matrix correlation length, background | cm⁻¹, nm, cm⁻¹ |

### 27.2 Properties mapping and fitting

| Properties column | Role in the exsolution model |
|---|---|
| P (MPa), T (°C) | State of each dataset; required for every dataset |
| SLD₁ | Matrix SLD |
| SLD₂ | Pore-liquid SLD (replaces the panel value) |
| SLD₃ | Free-gas SLD |
| ρ₃ | Free-gas density, used when SLD₃ is blank |

When neither SLD₃ nor ρ₃ is given, the Peng–Robinson density of the selected gas is used. The model is fitted globally to all selected datasets: $P_{\mathrm{on}}$ (bounded between the lowest measured pressure minus 1 MPa and the highest plus 5 MPa), $s_\phi$, $R_{\mathrm{on}}$, $s_R$, $A_m$ and $B$ are shared. $\mathrm{CV}_b$ and $\xi_m$ are held at their entered values. The result reports, per state, $\phi_g$, $R_b$, whether exsolution is active, the gas density and SLD with their source, and the three-phase contrast matrix. Series diagnostics state whether the gas fraction falls monotonically as pressure rises, count path reversals and flag hysteresis.

---

## 28. Composite and Multicontinuum Media

The **Bounded Composite Builder** adds up to five typed components and one global background:

$$
I(q) = \sum_{k=1}^{K} s_k\,I_k(q) + B, \qquad K \leq 5 .
$$

Each component curve $I_k$ is evaluated with fixed shape parameters, so the fit is linear in the scales. The scales are fitted by bounded linear least squares with $s_k \geq 0$; the background is unbounded.

| Component kind | Unit curve I_k(q) | Default shape parameters | Meaning of s_k |
|---|---|---|---|
| sphere_pore | Sphere form factor Φ²(qR), equal to 1 at q = 0 | R = 2, 15 or 80 nm (1st, 2nd, 3rd sphere) | Forward intensity, cm⁻¹ |
| random_dab | 1/(1 + q²ξ²)² (Section 19.1, relative mode) | ξ = 45 nm | Forward intensity, cm⁻¹ |
| mass_fractal | Mass-fractal curve with unit amplitude (Section 20.3) | D_m = 2.2, r₀ = 2 nm, ξ = 55 nm | Amplitude, cm⁻¹ |
| lamellar_fracture | Single lamella with s = 1 (Section 23.1) | t = 3 nm, Δρ = 2 × 10⁻⁶ Å⁻² | Sheet volume fraction |
| interaction_sphere | Hard-sphere P(q)S(q) with unit scale (Section 24) | R = 10 nm, φ = 0.12 | Forward intensity, cm⁻¹ |
| free_gas | Lognormal sphere population, absolute (Section 27.1) | R = 12 nm, CV = 0.18, φ = 0.04, Δρ = −5 × 10⁻⁶ Å⁻² | Multiplier of the declared fraction |
| sorbed_layer | Lognormal shell population, absolute | R_wall = 30 nm, t = 1.5 nm, CV = 0.15, φ = 0.02, ρ_shell = 3, ρ_matrix = 4.17 × 10⁻⁶ Å⁻² | Multiplier of the declared fraction |

Four templates are provided:

| Template | Components |
|---|---|
| Matrix + fracture | random_dab + lamellar_fracture |
| Micropore + mesopore + macropore | three sphere_pore components (2, 15 and 80 nm) |
| Pore + mineral aggregate | sphere_pore + mass_fractal |
| Free gas + sorbed layer + matrix | free_gas + sorbed_layer + random_dab |

The declared fractions of all components must not add up to more than 1. The result reports each component's curve and fitted scale, the covariance of the scales, the 95 % prediction band, AICc and BIC, the $\chi^2$ of the nested fits with 1, 2, …, K components (simple-to-complex progression), the increase of $\chi^2$ when each component is removed, and a $\chi^2$ profile of each scale. Warnings are issued when a component's removal increases $\chi^2$ by less than 2 (weakly supported), when two components of the same kind have characteristic sizes within 8 % (label switching), when two components are identical, when the scale covariance is ill-conditioned (condition number above 10¹⁰), and whenever four or more components are used.

---

## 29. Real-Space Porous-Media Analysis

These two analyses transform the measured intensity into real space instead of fitting a structural model.

### 29.1 Regularized Finite-Object p(r)

For a dilute system of finite objects of maximum dimension $D_{\max}$, the intensity is related to the pair-distance distribution $p(r)$ by

$$
I(q) = 4\pi\int_0^{D_{\max}} p(r)\,\frac{\sin(qr)}{qr}\,dr .
$$

$p(r)$ is represented on $N_r$ equally spaced points between 0 and $D_{\max}$ (**bins**, 32 to 320), with $p(0) = p(D_{\max}) = 0$. The interior values are found by Tikhonov-regularised weighted least squares,

$$
\hat{\mathbf{p}} = \arg\min_{\mathbf{p}}\left\|\frac{K\mathbf{p} - \mathbf{I}}{\mathbf{\sigma}}\right\|^2 + \lambda\,c\,\left\|L\mathbf{p}\right\|^2 ,
$$

where $K$ is the trapezoid-weighted transform kernel, $L$ is the second-difference operator, and $c = \mathrm{tr}(K_w^{\mathrm{T}}K_w)/\mathrm{tr}(L^{\mathrm{T}}L)$ makes $\lambda$ dimensionless. With **Positivity** on, the problem is solved with $p \geq 0$ (bounded least squares, with an active-set fallback when the iterative solver does not converge). When **Regularization** is blank, 17 values of $\lambda$ from $10^{-8}$ to $10^{2}$ are tried and the one with the lowest generalised cross-validation score

$$
\mathrm{GCV}(\lambda) = \frac{\mathrm{RSS}}{\left(n - \mathrm{tr}\,H\right)^2}
$$

is kept, where $H$ is the influence (hat) matrix and $\mathrm{tr}\,H$ the effective number of degrees of freedom. **Scan Dmax** repeats the inversion for a range of $D_{\max}$ values (min, max, count) and keeps the lowest GCV.

The forward intensity and radius of gyration follow from $p(r)$:

$$
I(0) = 4\pi\int_0^{D_{\max}} p(r)\,dr, \qquad R_g^2 = \frac{\int r^2 p(r)\,dr}{2\int p(r)\,dr} .
$$

| Symbol | Meaning | Unit |
|---|---|---|
| r | Distance between two points in the object | nm |
| p(r) | Pair-distance distribution | cm⁻¹ nm⁻¹ |
| D_max | Maximum dimension | nm |
| N_r | Number of real-space points | integer |
| λ | Regularisation strength (relative) | dimensionless |
| I(0) | Forward intensity | cm⁻¹ |
| R_g | Radius of gyration | nm |

$p(r)$ uncertainties come from the regularised covariance scaled by the reduced $\chi^2$. A very large $D_{\max}$ gives an unreliable $R_g$; use **Scan Dmax** and check that $p(r)$ falls smoothly to zero.

### 29.2 Isotropic Two-Point Correlation

For an isotropic two-phase medium the normalised correlation function is

$$
\gamma(r) = \frac{\int_0^{\infty} q^2 I(q)\,\frac{\sin(qr)}{qr}\,dq}{\int_0^{\infty} q^2 I(q)\,dq} .
$$

MATSAS evaluates both integrals over the measured q range with trapezoid weights, on $N_r$ points from 0 to **Maximum r** (48 to 400). To reduce truncation ripples, the last $\max(6, n/8)$ points are multiplied by a cosine taper that falls from 1 to 0. At least 24 points are required. The uncertainty of $\gamma(r)$ is propagated from the effective uncertainty (Section 17.3).

The result reports the correlation length $\ell_c = \int \gamma(r)\,dr$ over the region where $\gamma > 0$. When an optional **volume fraction** $\phi$ is given, the specific surface follows from the slope at the origin (Debye relation),

$$
\frac{S}{V} = -4\phi(1-\phi)\,\gamma'(0),
$$

with $\gamma'(0)$ from a straight-line fit to the first seven points; $S/V$ is reported in nm⁻¹ (multiply by 10³ for m² cm⁻³). Because the transform uses only the measured window, $\gamma(r)$ at distances larger than about $\pi/q_{\min}$ is not reliable.

---

## 30. Contrast-source precedence

Every model family that needs phase SLDs or densities takes them, for each dataset, from the Properties table when the value is present, and otherwise from the panel. The table summarises the mapping.

| Family | SLD₁ | SLD₂ | SLD₃ | ρ₁, ρ₂, ρ₃ | Panel fallback |
|---|---|---|---|---|---|
| Two-phase Invariant | Phase 1 (solid) | Phase 2 (pore fluid) | – | Optional; recorded and available as Results X | None: SLD₁ and SLD₂ required |
| Three-phase Invariant | Phase 1 | Phase 2 | Phase 3 | Optional; recorded and available as Results X | None: all three required |
| Pores and Particles | Matrix | Pore | – | ρ₁ (grain) and ρ₂ (pore fluid) required for bulk density and per-gram outputs | None |
| Random media (absolute mode) | Phase 1 | Phase 2 | – | – | SLD contrast field |
| Core-shell | Matrix | Core | – | – | Matrix SLD, Core SLD fields |
| Layered | Layer | Pore fluid | – | – | Layer SLD, Pore-fluid SLD fields |
| Interactions | – | – | – | – | Temperature from Properties T, else panel |
| Multiphase / contrast | Component 1 | Component 2 | Component 3 | – | None: all three required |
| P-T Sorption | Matrix | Free gas | Sorbed phase | ρ₂ free gas, ρ₃ sorbed phase | Matrix SLD field; Peng–Robinson; sorbed density field or gas default |
| P-T Exsolution | Matrix | Pore liquid | Free gas | ρ₃ free gas | Matrix and pore-liquid SLD fields; Peng–Robinson |

Every result records the source actually used for each SLD and density (`sld_source`, `property_state.source`).

---

## 31. Profile merging

**Merge profiles** joins two measurements of the same sample taken over different q ranges (for example two detector distances, or SAXS and USAXS) into one profile. The two profiles must be of the same technique; each is labelled with an instrument mode (SANS, VSANS or USANS; SAXS, WSAXS or USAXS), and the two modes must differ. Profiles whose pressure or temperature metadata differ are refused, because they are not the same sample state.

### 31.1 Scaling

The overlap is the q interval covered by both profiles. Three **Scaling** methods are available:

| Scaling | Effect |
|---|---|
| Keep current scales | Both profiles are used as imported |
| Fit multiplicative factor | The non-reference profile is multiplied by a fitted factor s |
| Manual factor | The non-reference profile is multiplied by an entered factor s > 0 |

**Reference scale** (Profile A or Profile B) chooses which profile is held fixed. For a fitted factor, both profiles and their uncertainties are interpolated in log–log space onto a logarithmic grid of 12 to 200 points spanning the overlap, and $s$ minimises the mean variance-weighted squared difference

$$
\chi^2_{\mathrm{merge}}(s) = \frac{1}{n}\sum_{j=1}^{n} \frac{\left(I_{\mathrm{ref}}(q_j) - s\,I_{\mathrm{mov}}(q_j)\right)^2}{\sigma_{\mathrm{ref}}^2(q_j) + s^2\sigma_{\mathrm{mov}}^2(q_j)}
$$

within a factor of 100 of the median intensity ratio. At least three overlap points are required. The scaled profile's uncertainties are multiplied by $|s|$. The RMS relative mismatch in the overlap is reported.

### 31.2 Combining the overlap

Below the overlap the lower-q profile is used and above it the higher-q profile. Inside the overlap, the **Overlap handling** option decides:

| Overlap handling | Points used inside the overlap |
|---|---|
| Uncertainty-weighted blend | Both profiles, interpolated onto the union of their q points and combined by inverse-variance weighting |
| Prefer lower-q profile | The lower-q profile only |
| Prefer higher-q profile | The higher-q profile only |
| Cut at midpoint | Lower-q profile up to q = √(q_min q_max) of the overlap, higher-q profile above it |
| Manual transition q | As Cut at midpoint, at an entered q inside the overlap |

The blend uses

$$
I = \frac{I_1/\sigma_1^2 + I_2/\sigma_2^2}{1/\sigma_1^2 + 1/\sigma_2^2}, \qquad \sigma = \left(\frac{1}{\sigma_1^2} + \frac{1}{\sigma_2^2}\right)^{-1/2},
$$

where $I_2$ and $\sigma_2$ already include the scale factor. dQ in the overlap is the mean of the two profiles' values. The merged profile is absolute only when the profiles it is scaled to are absolute. The merge records both source profiles, the modes, the scaling and overlap methods, the factor, the overlap range and the mismatch. MATSAS does not desmear, so merging profiles with very different resolution should be checked in the preview.

---

## 32. Projects, reports and exports

### 32.1 Project file

A `.matsas` project is a ZIP archive with two members:

- `manifest.json`: the format name and MATSAS version, the SANS/SAXS context, and for each workspace the profile metadata, Properties values, row order, display and selection state, analysis settings, graph state, and the completed Scattering Models fits;
- `profiles.npz`: all numerical arrays (compressed NumPy archive).

The project is written to a temporary file that then replaces the target, so an interrupted save does not corrupt an existing project. After the first save, the project is saved automatically every 60 seconds. The format does not use Python pickle, so opening a project cannot execute code.

### 32.2 Per-profile reports

**Export results** writes, for each analysed profile, a text report (`<sample>_analysis.txt`) and a CSV file (`<sample>_analysis.csv`). The CSV starts with a summary section (name, value, unit) followed by the numerical data section, whose header sits immediately above the first data row. A batch summary with one row per profile can also be written. Reports contain calculated values, statistics, uncertainties, warnings and provenance; they do not repeat the raw imported columns.

### 32.3 Graph-data exports

Graph exports contain exactly what the current view shows:

| View | Exported columns |
|---|---|
| Measured | q, measured I, dI, dQ |
| Analysed | q, background-corrected I, final analysed I, analysed uncertainty, and every fit series that is switched on |
| Compare | Measured, background-corrected and analysed columns, and the enabled fit series |
| Results | The selected X and Y quantities for every profile in the graph |

Fit-series values are written only over their fitted intervals; other points are `NaN`. Scattering Models exports use one long-form (tidy) table for all models. The Data-table clipboard is tab-delimited with a header row; pasted rows are matched to samples by exact name, or by displayed order when names do not match and the row counts agree.

---

## 33. Help viewer and graph state

The Help viewer (**Help → User manual**, F1, and **Help → Technical details**) renders the bundled Markdown files directly, without an internet connection. It provides a document map, heading navigation, search (including table text), font scaling, bordered tables that wrap to the page width, nested lists, links, and equations rendered with Matplotlib mathtext. Display equations are centred and scaled down when wider than the page. The same files render on GitHub.

Graph presentation state (fit-curve visibility, fit-range labels, legend position, axis limits and scales, fonts, added text and images) is stored in the project and does not affect any calculation. Fit-range labels are drawn as translucent q spans with one annotation per fit type. Legend positions map to Matplotlib locations: Auto = `best`, Left top = `upper left`, Right top = `upper right`, Left bottom = `lower left`, Right bottom = `lower right`, Centre = `center`. Graphs accept Copy, Cut, Paste, Duplicate and Delete from the right-click menu; pasted text becomes an editable text object and pasted images become movable image objects.

---

## 34. Performance and packaging

**Start-up.** SciPy and pandas are imported on first use rather than at start-up (lazy loading, `gui/_lazy.py`), so the main window opens before the numerical libraries are loaded. The first analysis in a session therefore takes slightly longer than later ones.

**Typical fit times** on a desktop PC: invariant analysis well under a second per profile; Pores and Particles a few seconds (prism fits about 15 s because of the 96 × 144 orientation grid); core-shell cylinder up to about 40 s; layered stacks 10 to 30 s with layer-count fitting.

**Windows builds.** Two PyInstaller builds are provided:

| Build | Spec file | Output | Character |
|---|---|---|---|
| Single file | `MATSAS.spec` | `dist\MATSAS.exe` and `MATSAS_R2026.1_Windows.zip` | One file that is easy to share; unpacks itself to a temporary folder at every start, so it starts more slowly |
| Folder | `MATSAS_onedir.spec` | `dist\MATSAS_folder\MATSAS.exe` with an `_internal` folder | Starts faster because nothing is unpacked; the whole folder must be kept together |

`BUILD_EXE_FROM_ANACONDA.bat` creates the build environment, runs the qualification tests and builds the single-file executable. The folder build is made with `python -m PyInstaller --noconfirm --clean --workpath build\work_onedir MATSAS_onedir.spec` in the same environment. Both bundle `MANUAL.md`, `TECHNICAL_DETAILS.md` and `README.md` for the Help viewer.

---

## 35. Limitations

- **Resolution.** The q resolution is used only as an effective-variance weight in Scattering Models (Section 17.3). Models are not smeared and data are not desmeared. The invariant workflow does not use dQ.
- **Invariant assumptions.** The invariant inversion assumes statistically homogeneous phases with sharp interfaces over the represented length scales, and that all porosity is seen by the probe. Closed pores filled with a contrast-matched fluid are invisible.
- **Excluded uncertainties in the invariant workflow.** SLD uncertainty, covariance between the background estimate and the extrapolation fits, correlations introduced by denoising, dQ, model-form uncertainty and the choice of fit ranges are not included (Section 14).
- **Automatic fit ranges** are starting points that must be inspected.
- **Three-phase inversion** needs independently known SLDs for all three phases and a valid two-phase reference.
- **Model identifiability.** Many models have parameters that trade off against each other over a limited q window (shell thickness against width, charge against screening length, stack thickness against disorder). Read the warnings and the correlation matrix before interpreting a parameter.
- **Peng–Robinson** densities are about 10 % low for CO₂ in the dense supercritical region; use measured densities there.
- **Real-space transforms** see only the measured q window; results at distances beyond about $\pi/q_{\min}$ are not reliable.
- **Anomalous SAXS** near absorption edges is not modelled and is blocked when detected.

---

## 36. References

- Anderson, H. L., Brumberger, H. and Debye, P. (1957). Scattering by an inhomogeneous solid. II. The correlation function and its application. *J. Appl. Phys.* 28, 679–683.
- Baxter, R. J. (1968). Percus–Yevick equation for hard spheres with surface adhesion. *J. Chem. Phys.* 49, 2770–2774.
- Beaucage, G. (1995). Approximations leading to a unified exponential/power-law approach to small-angle scattering. *J. Appl. Cryst.* 28, 717–728.
- Caillé, A. (1972). Remarques sur la diffusion des rayons X dans les smectiques A. *C. R. Acad. Sci. Paris B* 274, 891–893.
- Glatter, O. (1977). A new method for the evaluation of small-angle scattering data. *J. Appl. Cryst.* 10, 415–421.
- Hayter, J. B. and Penfold, J. (1981). An analytic structure factor for macroion solutions. *Mol. Phys.* 42, 109–118.
- Hosemann, R. and Bagchi, S. N. (1962). *Direct Analysis of Diffraction by Matter*. North-Holland.
- Kinning, D. J. and Thomas, E. L. (1984). Hard-sphere interactions between spherical domains in diblock copolymers. *Macromolecules* 17, 1712–1718.
- Menon, S. V. G., Manohar, C. and Rao, K. S. (1991). A new interpretation of the sticky hard sphere model. *J. Chem. Phys.* 95, 9186–9190.
- Peng, D.-Y. and Robinson, D. B. (1976). A new two-constant equation of state. *Ind. Eng. Chem. Fundam.* 15, 59–64.
- Percus, J. K. and Yevick, G. J. (1958). Analysis of classical statistical mechanics by means of collective coordinates. *Phys. Rev.* 110, 1–13.
- Poling, B. E., Prausnitz, J. M. and O'Connell, J. P. (2001). *The Properties of Gases and Liquids*, 5th ed. McGraw-Hill.
- Porod, G. (1951). Die Röntgenkleinwinkelstreuung von dichtgepackten kolloiden Systemen. *Kolloid-Z.* 124, 83–114.
- Rezaeyan, A., Pipich, V. and Busch, A. (2021). *J. Appl. Cryst.*, DOI 10.1107/S1600576721000674. PDSP framework and structural-output definitions.
- Sharma, R. V. and Sharma, K. C. (1977). The structure factor and the transport properties of dense fluids having molecules with square well potential. *Physica A* 89, 213–218.
- Sinha, S. K., Sirota, E. B., Garoff, S. and Stanley, H. B. (1988). X-ray and neutron scattering from rough surfaces. *Phys. Rev. B* 38, 2297–2311.
- Teixeira, J. (1988). Small-angle scattering by fractal systems. *J. Appl. Cryst.* 21, 781–785.
- Teubner, M. and Strey, R. (1987). Origin of the scattering peak in microemulsions. *J. Chem. Phys.* 87, 3195–3200.
- SasView documentation, model library (polydispersity convention, lamellar and core-shell models), https://www.sasview.org.

---

## 37. Release notes

**R2026.1** (November 2026) is the first public release of MATSAS. It contains the two-phase and three-phase invariant workflows and the Scattering Models workspace with 33 models in 12 families described in this document. Changes made for the release:

- **Pressure–temperature models** are split into P-T Sorption Systems (free gas in the pore core, a Langmuir sorbed layer on the wall, no liquid) and P-T Exsolution/Dissolution Systems. Both accept CO₂, CH₄, CD₄, N₂, Ar, H₂, He, C₂H₆ or a custom gas, with Peng–Robinson densities and per-dataset Properties overrides (Sections 26 and 27).
- **Properties table** is the single source of per-dataset SLDs and densities; the contrast-series SLD and density fields were removed from the Analysis panel (Section 30). The screened-charge model takes T from Properties.
- **Results tab** X options include the density of each phase and the SLD and density of phase 3.
- **Scattering Models** review: prism orientation orders, core-shell normalisation and truncated size distribution, data-driven starting values for core-shell and stacks, fitted layer count, stable RA-PDSP bin kernel, pore classes by width, robust p(r) inversion.
- **Start-up** is faster (lazy loading), and a folder-style Windows build is provided next to the single-file executable (Section 34).
- **Documentation** rewritten: every model is defined with its equations, symbols and units, and the User Manual is a step-by-step guide.

The notes for the internal development builds R2026.2 to R2026.3.24 that led to this release are kept in `CHANGELOG.md`.

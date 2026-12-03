# R2026.1 First public release

R2026.1 is the first public release of MATSAS. Entries below it (R2026.2 to R2026.3.24) are internal development builds.

- **Prism models:** orientation averaging now uses validated default orders, warns when the order is coarse for the q·L range and blocks evaluation when it is too coarse.
- **Core-shell media:** number-weighted ⟨F²⟩/⟨V⟩ normalisation; truncated normal size distribution (17 or 33 nodes) with the truncated weight reported and a warning above 5 %; multi-start screening of radii, shell shares, shell SLDs and widths; real volume and surface-area cumulative arrays.
- **Layered stacks:** Bragg-peak seeded starting values, a refine grid over all layer counts and an optional **Fit layer count** checkbox (relaxed continuous count followed by an integer scan).
- **RA-PDSP:** analytical radius-bin kernel with a per-bin moment series for q·r₁ < 1, removing precision loss at low q (full derivation in Technical Details 18.7).
- **Pore classes:** micro/meso/macro classes use pore width (nm) rather than radius.
- **Properties:** SLD inputs available in all model families with a documented precedence rule; CO₂ density field; more robust p(r) inversion.
- **Documentation viewer:** tables, nested bullets, links, centred display equations and correctly sized inline mathematics; search covers table text. Manual rewritten as a step-by-step guide; Technical Details rewritten so every model is defined with its equations, symbols and units.
- **Pressure-temperature models:** split into **P-T Sorption Systems** (free gas in the pore core, Langmuir sorbed layer on the wall, no liquid) and **P-T Exsolution/Dissolution Systems**. Both accept CO2, CH4, CD4, N2, Ar, H2, He, C2H6 or a custom gas, with Peng-Robinson densities and per-dataset Properties overrides.
- **Properties and Results:** per-dataset SLDs and densities come from the Properties table (contrast-series SLD and density fields removed from the Analysis panel); the screened-charge model takes T from Properties; Results X options include each phase density and phase-3 SLD and density.
- **Start-up and packaging:** SciPy and pandas load on first use for a faster start; a folder-style build (`MATSAS_onedir.spec`) is provided next to the single-file executable.
- **Intensity scale:** new **Scale** column in Properties (and in the Three-phase reference properties) to mark each profile Absolute, Relative or Unknown/unverified without editing the file header.
- Package, executable and file versions are now `2026.1.0` / `R2026.1`; the Windows build produces `MATSAS_R2026.1_Windows.zip`.

# R2026.3.24 Merge-window balance refinement

- Moved the **Samples** title and help icon outside the Samples box, aligned left/right on the header above it.
- Moved the **Merge settings** title outside its plain-background bordered box.
- Increased Sample/Profile A/Profile B rectangular widths equally from 22 to 26 characters; Sample is explicitly white/editable while Profile A/B remain fixed read-only workbench-background displays.
- Renamed Reference scale choices from A/B to **Profile A / Profile B** without changing the merge kernel's internal A/B reference semantics.
- Reorganised all five merge settings into tight label/control groups across two rows and enabled full-width opened option lists for every settings combobox.
- Reduced the initial Merge Window width and preview nominal width for a more balanced layout with less unused right-side space.
- Scientific merge mathematics, batch semantics, Insert, Export, provenance, SANS/SAXS handling, and other MATSAS kernels are unchanged.

# R2026.3.23 Merge-window layout refinement

- Placed the **Samples** and **Merge settings** areas inside bounded boxes while preserving the plain workbench background.
- Replaced Profile A/B dropdown selectors with fixed read-only rectangular profile-name displays populated by the assigned/imported profile.
- Made Sample, Profile A, and Profile B rectangles identical and slightly longer at 22 characters.
- Compacted all five merge settings into two aligned rows and shortened Scaling/Overlap handling controls.
- Removed the visible advisory note below Merge settings and the visible diagnostic note below Preview.
- Standardised **Merge**, **Insert**, and **Export** to identical dimensions; Merge alone retains blue text.
- Scientific merge mathematics, batch behaviour, Save-As export, and all other MATSAS scientific kernels are unchanged.

# R2026.3.22 Merge-window interaction refinement

- Reduced the visible widths of the merge sample-name field and Profile A/Profile B selectors by approximately half and removed their horizontal expansion.
- Made the Samples viewport grow only as rows are actually added, capped it at the compact scrolling height, and added mouse-wheel/touchpad scrolling in addition to the scrollbar.
- Removed the modal Tk grab and application maximum-size cap so native minimise, maximise, restore, and close controls behave normally.
- Reserved the bottom action strip independently of the preview so **Merge**, **Insert**, and **Export** remain visible; Merge retains blue text and Insert/Export remain gated by a successful Merge.
- Removed **Export format** from Merge settings. Export now opens a standard Save As dialog for each selected merged profile, defaults to the writable source suffix, and offers TXT, DAT, ASCII, CSV, and XLSX formats in the dialog.
- Scientific merge mathematics, provenance, and all other MATSAS scientific kernels are unchanged.

# R2026.3.21 Batch merge-window workflow

- Rebuilt **Merge profiles** as a multi-sample workspace with dynamically addable sample rows; each row carries its own Profile A/B inputs and q-range mode selectors.
- Added bottom **Merge**, **Insert**, and **Export** actions. Merge uses blue text and processes every selected sample; Insert and Export are disabled until a successful Merge.
- Insert returns all selected merged profiles to the active Data table for the normal Data → Properties → Analysis workflow without modifying source profiles.
- Export supports original writable source format by default plus TXT, DAT, ASCII, CSV, and XLSX; batch export writes all selected merged results.
- Updated Preview to match Measured visualisation conventions: log–log Q (Å⁻¹) vs I (cm⁻¹), automatic limits, and standard grid/spine treatment.
- Removed the visible “Instrument mode” heading, kept the window compact with a scrollable sample area, used a plain workbench background outside the plot, and retained native minimize/maximize/close controls.
- Added the asset-backed merge help icon and expanded User Manual / Technical details for batch behaviour, export formats, provenance, and resolution cautions.
- Scientific merge mathematics and all invariant/scattering-model kernels remain unchanged.

# R2026.3.20 Calculator and merge-window refinement

- SLD calculator opens directly on Pure material / Mixture tabs with a plain-background tab area and plain Total indicator.
- Merge Profiles opens without preloaded Data profiles and imports Profile A / B directly inside the merge window; compatible Data profiles remain optional for iterative wider-q merging.
- User Manual and in-app Help expanded for mixture calculation and self-contained profile merging.

# R2026.3.19 Mixture SLD and profile merging

- Converted both probe-matched SLD calculator popups into **Pure material** and **Mixture** tabs while retaining the shared material/mineral/fluid/gas library.
- Added volume-fraction, volume-percent, mass-fraction, and mass-percent mixture input; mass composition is converted to volume composition using component densities before homogeneous SLD averaging.
- Removed the remaining white rectangular heading container in the SLD calculator so the heading sits directly on the dialog background.
- Added **Merge profiles** between **Insert profile** and **Apply** in the Data subtab shared by all three main workspaces.
- Added same-probe two-profile merging for USANS/VSANS/SANS and USAXS/WSAXS/SAXS with overlap detection, multiplicative scale fitting/manual scaling, uncertainty-weighted blending and transition alternatives, preview, export, Data reinsertion, and merge provenance.
- Original profiles remain unchanged; merged profiles can be merged again to extend q coverage progressively.
- Existing invariant and scattering-model equations are unchanged.

# R2026.3.18 Shared SLD gas-library and calculator polish

- Added selectable CO₂, CH₄, H₂, D₂, N₂, O₂, He, and Ar entries to the shared SLD library and User Manual.
- Gas library densities are editable ideal-gas reference values at 25 °C and 1 atm.
- Calculator field captions now render directly on the dialog background rather than as white label rectangles.
- Calculator result area now starts with a short default message that is replaced by the calculation result.

- Added a **Neutron SLD calculator** for SANS, matched to the existing X-ray SLD calculator workflow and using coherent neutron scattering lengths with explicit deuterium (`D`) support.
- Added one shared curated library of 83 minerals, fluids, gases, fluids and common materials. A library name or direct chemical formula can be used in either SLD calculator; reference densities remain editable.
- Updated the X-ray calculator to use the same shared library and to accept `D` in formulas.
- Removed the calculator instruction note and the redundant bottom-right Close button.
- Added the asset-backed calculator help icon with a short reference-material card and a pointer to the User Manual.
- Expanded the User Manual with formula-entry rules, neutron/X-ray calculator guidance, and the complete library with formula, reference density, category and chemical/material details.
- Scientific scattering models, invariant engines and fitting algorithms are unchanged.

# R2026.3.16 SANS/SAXS GUI and Help integration

- Moved the project scattering-technique selector from the status bar to a prominent project bar above the three unchanged workspaces.
- Added probe-aware Analysis indicators to Two-phase Invariant, Three-phase Invariant, and Scattering Models.
- Expanded Properties with visible neutron wavelength metadata for SANS and X-ray energy/wavelength/electron-density metadata plus a polished **Calculate X-ray SLD** control for SAXS.
- Rewrote the Scattering Models preprocessing/model/algorithm help cards to be technique-aware and to explain absolute/relative intensity implications.
- Expanded the in-application User Manual and Technical Details for SANS, SAXS, X-ray SLD calculation, contrast series, intensity-scale policy, shared SAS architecture, and the ASAXS limitation.
- Updated product/release metadata to R2026.3.16 / 3.16.0 and changed file-filter wording to **Supported SAS files**.
- Scientific model equations and numerical engines were not changed by this focused GUI/Help release.

# R2026.2.8 GUI 4 interaction correction

- Removed the resize-handle hover message; the 375 px default and 325–425 px bounded horizontal drag remain unchanged.
- Corrected compact combobox behavior by resizing the actual Tk pop-down window after it is posted, so complete long choice labels are visible while the closed selector retains its original width.
- Replaced the drawn/tooltip help control with the asset-backed `assets/inspector_help.png` icon. Help now opens as a floating white note card with black text, does not change box height, has no hover message, refreshes with the active preprocessing/model/algorithm choice, and closes when the icon is clicked again.
- Generalized Results, Compare, Measured, and Analysed clipboard editing. Right-click uses the plain terms Copy, Cut, Paste, Duplicate, and Delete; native MATSAS objects retain formatting, normal clipboard text is pasted as editable text, and clipboard images/image files are pasted as movable persistent image objects.
- Added explicit Pillow packaging support for cross-application clipboard image handling.
- Scientific kernels, preprocessing mathematics, fitting algorithms, uncertainty calculations, and registered model definitions are unchanged.

# R2026.2.7 GUI 4 interaction and inspector refinement

- Retained a 375 px default left inspector while adding a synchronized horizontal drag handle constrained to 325–425 px across all main analysis workspaces; double-click restores 375 px.
- Kept compact combobox controls unchanged while making every left-panel pop-down expand to display its complete choice labels.
- Removed the redundant Scattering Models pre-processing Apply button; checked pre-processing operations and their current inputs are now consumed directly by Analyse.
- Replaced persistent pre-processing, model, and algorithm notes with compact professional circled-help controls that reveal detailed context-sensitive guidance only when requested.
- Added annotation-aware right-click editing to Results, Compare, Measured, and Analysed graphs, including copy, cut, paste, duplicate, delete, layer ordering, plot-data copy, and clear actions, with keyboard shortcuts for the core edit operations.
- Scientific kernels and numerical model definitions are unchanged.

# R2026.2.5 inspector consistency and compact controls

- Standardized the left inspector width to 400 px in Two-phase Invariant, Three-phase Invariant, and Scattering Models.
- Replaced the resizable main-workspace pane split with a true fixed-width inspector frame plus a flexible visualization frame, so Data, Properties, Reference, Analysis, and dynamically generated model controls cannot shift the left/right boundary.
- Disabled inspector geometry propagation so child controls cannot enlarge the fixed inspector.
- Made Scattering Models Analysis controls compact: 12-character numeric fields, compact dropdowns with full-value popdowns, 24-character family/model selectors, wrapped labels, and vertical scrolling only.
- Reflowed pre-processing controls into a three-column layout so the Analysis page fits the common inspector width without horizontal scrolling.
- Corrected residual malformed scattering-model wording in user-facing messages.
- Scientific kernels, fitting algorithms, model definitions, persistence semantics, and numerical outputs are unchanged.

# MATSAS change log

## R2026.2 porous-media model-family release

- Added eleven registry-driven porous-media families while preserving the six sealed finite-geometry kernels.
- Added qualified random-correlation, fractal, hierarchical/bicontinuous, core-shell/coating, layered/clay, interaction, contrast-series, pressure-temperature, composite, and real-space workflows.
- Added versioned migration, deterministic benchmark inventory, final model inventory, and no-refit project restoration.
- Added regularized finite-object p(r) and statistically isotropic two-point correlation transforms with uncertainty and stability diagnostics.
- Updated the visible application release to R2026.2 and package version to 2.11.0.

## R2026.1 dual size-basis and fitting-control qualification

- Added qualified **Equivalent-volume radius** and **Equivalent-volume diameter** distribution bases, with radius retained as the default.
- Added dynamic `R_v,min`/`R_v,max` and `D_v,min`/`D_v,max` labels and exact basis conversion throughout bins, distributions, quantiles, graphs, reports, exports, and `.matsas` state.
- Preserved equivalent-volume radius internally and applied the exact diameter Jacobian to all linear differential distributions.
- Corrected automatic Q-to-size initialization by explicitly converting Å⁻¹ to nm⁻¹; blank limits are automatic and entered limits are expert overrides.
- Renamed the visible initialization parameter to **Initial distribution exponent (D₀)**, retained it in the main model box, and added qualified **Fractal-based** and **Automatic** modes.
- Added initialization multistart records and sensitivity warnings without constraining the recovered distribution to D₀.
- Made fitting controls algorithm-specific: robust loss appears only for Trust-region; draw labels change between **Uncertainty draws** and **Posterior draws**.
- Added automatic/manual size-range provenance, boundary-mass/mode warnings, Q-window consistency checks, and expanded-bound sensitivity diagnostics.
- Preserved geometry-specific dimensions in Results for every non-spherical model regardless of the selected distribution basis.
- Added scientific and GUI regression tests for exact radius/diameter equivalence, automatic unit conversion, initialization records, dynamic controls, graph axes, persistence, and export schemas.

## R2026.1 unified Scattering Models Analysis and visualisation closure

- Removed the generic geometry preset. Model selection now fixes the scattering geometry; only the selected model’s necessary size, ratio, orientation, and fitting controls are shown.
- Combined model selection and model settings into one scrollable **Model and settings** box, with **Rezaeyan Analytical Polydisperse Sphere — RA-PDSP** as the default.
- Standardised control widths and label colours; explanatory notes alone retain the muted note colour.
- Kept compact dropdown controls while expanding their pop-down lists to show complete item labels.
- Added vertical and horizontal scrolling so every Analysis box and control remains reachable in constrained windows.
- Removed Q-unit suffixes from the preprocessing Q min/Q max labels without changing internal units.
- Replaced the model-only graph layout with the established mother **Compare**, **Measured**, **Analysed**, **Results**, and **Report** workspace.
- Defined unified model-output records and exports for raw, processed, fitted, residual, scalar, Q-dependent, and pore-size-dependent results across all six models.
- Restricted **Measured** to experimental data; **Analysed** displays processed data after Apply and adds fitted curves after Analyse; **Compare** presents measured and analysed views together.
- Expanded the shared Results source to expose absolute structural quantities, relative quantities, distributions, fit statistics, and Q- or size-dependent arrays. Reports contain result fields and diagnostics rather than raw data columns.
- Added two dedicated GUI qualification tests for dynamic model controls, scrolling, sizing, mother-workspace routing, unified results, and report/export behavior.

## Scattering Models — original PDSP

- Added a new **Scattering Models** main workspace after **Three-phase Invariant**.
- Added Data, density-aware Properties and Analysis pages following the established execution chain.
- Added optional cut-off, default-enabled background subtraction and optional local-polynomial smoothing with an Apply preview step.
- Added original PDSP model selection and automatic/default model settings.
- Added trust-region least squares, Nelder–Mead and Bayesian MAP fitting with default dI+dQ effective-variance weighting.
- Added nonnegative radius-distribution inversion, uncertainty propagation, size-resolved area/volume/number outputs, IQ(0), porosity, pore volume, surface area and comprehensive fit statistics.
- Added Compare, Measured, Modelled, Distributions and Report views and detailed profile/batch exports.
- Added Scattering Models to the cross-workspace Results graph source selector.
- Added complete `.matsas` persistence for densities, model settings, fitted curves, distributions, uncertainties, statistics and reports.
- Preserved the existing invariant calculations and advanced annotation/visualisation workspaces.

## Advanced Results annotation workspace — 2026-08-02

- Removed the standalone source-selector label and introduced compact 12-character selectors with complete-value menus and slim selector arrows.
- Prioritised graph-toolbar commands over coordinate readout and restored live x/y coordinates as a temporary two-line overlay at the toolbar right edge.
- Rebuilt the Results annotation ribbon without an outline, using the same surface as the horizontal toolbar and a toolbar-matched width.
- Added icon palettes for five line variants, five arrow variants, seven filled shapes, seven unfilled shapes, and reference lines.
- Added direct-on-graph text and equation entry, font family/size/colour, text shading, Greek characters, superscript and subscript helpers.
- Added annotation fill/no-fill, outline colour, line style, line width, deletion, clearing, and four-level layer-order controls.
- Preserved all new annotation settings and layer order in `.matsas` projects while retaining complete analysed-state project persistence.
- Preserved the original compact visualisation-tab sizing and scientific calculations.

## Results workspace refinement — 2026-08-02

- Replaced wide Results selectors with compact five-character controls whose drop-down menus retain complete source, result and property names.
- Added responsive toolbar overflow so commands that do not fit remain available through a professional More tools menu.
- Added an Origin-style vertical annotation ribbon for text, lines, arrows, rectangles, ellipses, horizontal and vertical reference lines, selection, formatting, deletion and clearing.
- Added project persistence for Results annotations and their design settings.
- Restored larger graph-workspace tab headers and an expanded selected-tab presentation.
- Preserved the qualified invariant calculations, graph scaling, reporting and export behavior.

## Release 2026.3

This maintenance release preserves Release 2026.2 unchanged and makes two focused interface corrections without changing the scientific calculation core.

- The About window starts with:
  - **MATSAS**
  - **Release 2026.1**
  - **Aug 2026**
- Renamed **Box transparency %** to **Transparency %** in the Label popup.
- Removed the explanatory note below the transparency control.
- Reassigned transparency to the shaded fitting ranges; the Guinier, fractal and Porod title boxes remain legible and are no longer controlled by this setting.
- Added backward-compatible migration for projects containing the earlier range-opacity setting.

## Release 2026.2

This release preserves Release 2026.1 unchanged and extends the qualified user interface without altering the two-phase or three-phase invariant equations.

### Analysis workspace

- Restored the Cut-off note: **Only retained Q data are corrected, fitted and integrated.**
- Matched the Fit-ranges and Denoising heading colours to the Cut-off Q headings.
- Simplified the panel title to **Denoising**.
- Restored the panel note **Local polynomial smoothing.**
- Made Denoising Q min, Q max and Strength controls explicitly editable and keyboard-focusable.

### Visualisation popups

- Replaced detached top-level toolbar popups with embedded application panels.
- Fitting, Label, Legend, Axes, Titles and Style panels now appear directly below their icon and remain inside the MATSAS window.
- Clicking the same icon again or clicking elsewhere closes the active panel.
- Added fitting-label box transparency control from 0% opaque to 100% transparent.
- Increased the default fitting-label font size and retained one label per fit type when multiple profiles are displayed.

### Advanced Style editor

- Added four organised pages: **Text**, **Data & fits**, **Grid & canvas**, and **Legend & labels**.
- Added more than 20 common font choices and independent typeface, size and colour controls for axis labels, ticks, titles, legends and fitting labels.
- Added controls for data line style, width, opacity and colour.
- Added marker type, size, colour, edge colour and edge width controls.
- Added fit-line width, opacity, colour and independent Guinier, fractal and Porod line styles.
- Added major/minor grid colour, style and width controls.
- Added axes-border, axes-background and figure-background controls.
- Added legend-frame, frame opacity, frame colours and column controls.
- Added fitting-label box colours, edge width, transparency and range-shading controls.
- Added additional palettes: Tableau, Colorblind, Cividis, Magma and Inferno.
- Plot-display preferences are now stored in `.matsas` projects.

### Branding

- Integrated the official supplied MATSAS logo.
- Generated a high-resolution PNG and a multi-resolution Windows ICO for title-bar, taskbar, Explorer and executable use.
- Updated About and Windows version metadata to **Release 2026.2**.

## Release 2026.1

- Added interval-specific local-polynomial denoising.
- Added grouped graph-editing controls and fit-label display controls.
- Added results/help zoom controls and improved CSV layout.

## 2.9.0 — polydisperse form-factor family

- Retained the legacy spherical implementation as Polydisperse Sphere — PDSP.
- Added the Rezaeyan analytical radius-bin spherical PDSP kernel and independent quadrature oracle.
- Added deterministic randomly oriented spheroid, cylinder, and triaxial-ellipsoid kernels.
- Completed a prior-art audit and selected the established rectangular-prism model for finite shale pores without an eponymic novelty claim.
- Added equivalent-volume distributions, geometry-aware area/volume outputs, model provenance, metadata export, GUI presets, and non-spherical project restoration.
- Added model reduction, direct-reference, physical-limit, synthetic recovery, GUI, and persistence tests.


## R2026.1 five-shape canonical closure

- Renamed and reordered the Analysis model selector exactly as: Rezaeyan Analytical Polydisperse Sphere — RA-PDSP; Polydisperse Sphere — PDSP; Polydisperse Spheroid; Polydisperse Cylinder; Polydisperse Triaxial Ellipsoid; Polydisperse Rectangular Prism — Finite Shale Pore.
- Implemented production-qualified Sample-specific and Globally fitted aspect-ratio optimisation.
- Added full size–shape and global cross-sample covariance, propagated ratio/geometry/intensity/distribution intervals, profile-likelihood surveys, competing-basin diagnostics, and branch-aware physical bounds.
- Compactified the first Analysis box to four rows while preserving preprocessing order and Apply behavior.
- Added seven joint-aspect scientific tests and one joint-covariance GUI/project round-trip test.
## SANS + SAXS expansion — Work Package 02

- Generalised the fundamental profile to SASProfile with a backward-compatible SANSProfile alias, probe metadata, intensity-scale classification, schema versioning, and persistence/report round trips.
## SANS + SAXS expansion — Work Package 04

- Added production X-ray electron-density and scattering-length-density calculation from chemical formula and mass density, direct overrides, validated physical constants, mixture handling, and provenance while preserving SANS behavior.
## SANS + SAXS expansion — Work Package 05

- Separated thermophysical material density from probe physics; retained exact neutron CO2 SLD behavior and added pressure-temperature X-ray electron-density SLD with probe provenance and shared geometry.
## SANS + SAXS expansion — Work Package 06

- Generalised the two-component invariant to probe-aware SAS use with shared mathematics, contrast provenance, uncertainty retention, and strict absolute-intensity safeguards for quantitative volume fractions.
## SANS + SAXS expansion — Work Package 07

- Generalised the three-component invariant for SANS/SAXS with absolute-scale enforcement, constrained fraction closure, improved contrast-degeneracy handling, uncertainty propagation, and ill-conditioning diagnostics.
## SANS + SAXS expansion — Work Package 12

- Added probe-aware reduced 1-D data validation and provenance for thickness, transmission, upstream cell/solvent corrections and absolute calibration while keeping MATSAS preprocessing distinct from beamline reduction.
## SANS + SAXS expansion — Work Package 13

- Generalised multicontrast analysis into a probe-aware SANS/SAXS contrast-series framework with deterministic joint fitting, pressure/temperature and declared contrast axes, mixed-probe rejection, and fail-closed anomalous-SAXS edge safeguards while preserving the legacy single-dataset reference-assisted workflow.
## SANS + SAXS expansion — Work Package 14

- Generalised results, reports, complete exports and documentation to a probe-aware SAS schema for conventional SANS and SAXS, with technique-clean terminology, canonical technique-neutral invariant keys, relative-intensity unit safeguards, legacy summary-key migration, and explicit report provenance.
## SANS + SAXS expansion — Work Package 15

- Completed production-readiness closure for combined conventional SANS and SAXS, including legacy pre-SAXS migration qualification, installed-package smoke, clean-extraction regression, deterministic packaging, and final manifest/hash closure.


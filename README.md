# MATSAS

MATSAS is a desktop environment for reduced one-dimensional small-angle scattering analysis with qualified conventional **SANS and SAXS** workflows. It provides probe-aware two-component and three-component invariant analysis, quantitative scattering-model fitting, contrast-series analysis, and real-space tools while retaining one shared SAS scientific core. The visible product name remains **MATSAS**.

## Download

Builds of R2026.1 are on the [Releases page](https://github.com/matsas-software/matsas/releases/latest):

- **Windows:** `MATSAS_R2026.1_Windows.zip` contains the single-file `MATSAS.exe`. Unzip and double-click it. It is the simplest option but takes about 30 s to start.
- **Windows:** `MATSAS_R2026.1_Windows_folder.zip` contains the folder build. Unzip the whole folder and run `MATSAS.exe` inside it. It starts in about 15 s.
- **macOS (Apple silicon):** `MATSAS_R2026.1_macOS_arm64.zip` contains `MATSAS.app`. Unzip it and move `MATSAS.app` to Applications.
- **Linux (x86_64):** `MATSAS_R2026.1_Linux_x86_64.tar.gz` contains a `MATSAS` folder. Extract it and run `MATSAS/MATSAS`. Tk must be installed (for example `sudo apt install tk8.6` on Debian or Ubuntu).

The macOS app is not signed with an Apple Developer ID, so macOS blocks it the first time. Right-click (or Control-click) `MATSAS.app` and choose **Open**, then **Open** again. On recent macOS versions, open **System Settings → Privacy & Security** and click **Open Anyway** instead. If macOS reports that the app is damaged, run `xattr -dr com.apple.quarantine /Applications/MATSAS.app` in Terminal once. Windows SmartScreen may also warn because the Windows builds are not code-signed; choose **More info** and then **Run anyway**.

To run from source instead, install Python 3.11 or newer and the packages in `requirements.txt`, then run `python app.py` in this folder.

## R2026.1 First public release

MATSAS R2026.1 is the first public release. It builds on the internal R2026.3.24 development build with a reviewed and corrected two-phase Scattering Models workspace: validated prism orientation averaging, corrected core-shell normalisation with truncation reporting and data-driven starting values, Bragg-seeded layered-stack fits with optional layer-count fitting, a numerically stable RA-PDSP radius-bin kernel, and pore-width-based micro/meso/macro classes. The in-application Manual and Technical Details viewers now render tables, equations and links. The R2026.2 and R2026.3.x notes below describe internal development builds.

## R2026.3.24 Merge-window balance refinement

MATSAS R2026.3.24 refines only the qualified R2026.3.23 complementary-q merge-window presentation. Samples and Merge settings headings are now outside their bordered work areas; the Samples help icon shares the heading line at the right. Sample/Profile A/Profile B rectangles are equally increased to 26 characters, with Sample remaining white/editable and Profile A/B fixed on the plain workbench background. Reference scale displays **Profile A / Profile B**; setting labels and controls are tightly grouped over two rows, and compact dropdowns expand their opened lists to show all choices fully. The merge window starts at a narrower balanced width so Samples/Settings do not carry unnecessary empty space and Preview is not horizontally stretched. Scientific merge behaviour is unchanged.

## R2026.3.23 Merge-window layout refinement

MATSAS R2026.3.23 refines only the qualified batch complementary-q merge-window presentation from R2026.3.22. Samples and Merge settings are boxed on the plain workbench background; Sample, Profile A, and Profile B use matching slightly longer rectangles; Profile A/B are fixed read-only name displays rather than dropdown selectors; the five merge settings are compactly aligned in two rows; the advisory notes below Merge settings and Preview are removed; and Merge/Insert/Export use identical dimensions while Merge alone retains blue text. Merge mathematics, batch semantics, Save-As export, Data reinsertion, SANS/SAXS handling, and all other scientific kernels are unchanged.

The real-space workflow provides regularized finite-object `p(r)` analysis and statistically isotropic two-point correlation analysis with dI+dQ treatment, uncertainty propagation, stability diagnostics, and assumption-gated outputs. Chord-length and interface-distance inversion is intentionally omitted because it is not independently qualified in this release.

## SANS and SAXS reporting scope

Every new analysis report records the scattering technique, radiation, source profile, intensity-scale status, Q/intensity/SLD units, contrast definition, wavelength, X-ray energy when relevant, absolute-scale status, analysis identity, preprocessing provenance, uncertainty provenance, and MATSAS version. New exports use technique-neutral schema names such as `invariant_measured_A-4`; legacy SANS-specific summary keys remain supported by the migration layer. Relative or unverified intensity is never relabelled as cm⁻¹ in new complete-data exports.

**Support boundary:** conventional SANS and conventional SAXS are supported. Anomalous SAXS/ASAXS is not claimed as a production analysis mode; energy-series validation blocks ordinary scalar-SLD treatment when an absorption-edge risk is identified. MATSAS accepts reduced 1-D profiles and does not replace raw 2-D beamline reduction.

## Main capabilities

- Two-phase and three-phase invariant analysis.
- Six-model two-phase form-factor modelling with nonnegative size distributions, dI+dQ effective-variance fitting, uncertainty propagation, joint size–shape fitting, and size-resolved structural outputs.
- Batch import from numeric TXT, DAT, ASCII, CSV, XLSX and XLS files.
- Multiple selected samples displayed as editable rows in the **Properties** tab.
- Drag-and-drop sample ordering and compact fitted sample tables.
- Background correction, Q cut-off, optional interval-specific denoising, and Guinier, fractal and Porod fitting.
- Explicit fit-range validation, fit statistics, continuity diagnostics and uncertainty propagation.
- Measured, background-corrected, denoised/analysed, fitted and result-data export.
- Project save/open through `.matsas` files, including graph-display preferences.
- Professional plot controls for fitted curves, fitting-range labels, legend placement, axes, titles and advanced visual style.
- Formatted in-application Manual and Technical Details viewers.

## Release highlights

- A prominent **Scattering technique: SANS / SAXS** project control is shown above the three main workspaces.
- **Properties** uses probe-specific terminology and matched calculators: **Calculate Neutron SLD** for SANS and **Calculate X-ray SLD** for SAXS. Both use the same 83-entry material/mineral/fluid/gas library or a directly entered chemical formula, with editable density and explicit `D` support for deuterium.
- **Gas library:** CO₂, CH₄, H₂, D₂, N₂, O₂, He, and Ar are selectable in both calculators. Their bundled densities are editable 25 °C / 1 atm ideal-gas reference values; use experiment-specific density for real P-T conditions.
- Both SLD calculators now have **Pure material** and **Mixture** tabs. Mixtures accept volume or mass composition, convert mass input to volume fractions using component densities, and report the effective probe-matched SLD plus component contributions.
- Every Data subtab provides **Merge profiles** between **Insert profile** and **Apply**. The merge window supports any number of selected sample rows, direct A/B imports, batch Merge and Insert, plus Save-As export for every selected merged profile. Samples and Merge settings are boxed on the plain background; Sample/Profile A/Profile B rectangles are equal-width; Profile A/B are fixed read-only name displays; the Samples viewport grows with actual rows and scrolls by scrollbar, mouse wheel, or touchpad; the five settings are compactly aligned in two rows; the visible advisory notes are removed; the equal-sized bottom action strip remains visible; and native minimise/maximise/restore/close controls are unobstructed.
- Every Analysis inspector shows the active probe/contrast mode.
- Scattering Models help cards are technique-aware and explain absolute/relative-intensity implications.
- **Help → User Manual** and **Help → Technical Details** now document the SANS workflow, SAXS workflow, X-ray SLD calculation, contrast-series analysis, intensity-scale policy, shared SAS architecture, and the ASAXS limitation.
- File selectors use the technique-neutral label **Supported SAS files**.
- Existing projects and scientific engines are unchanged by this focused GUI/Help release.

## Scattering Models

The **Scattering Models** workspace follows the same Data → Properties → Analysis chain as the invariant workspaces and adds phase densities in g/cm³. Its default model is **Rezaeyan Analytical Polydisperse Sphere — RA-PDSP**. Model selection and settings share one scrollable box; selecting a model fixes its scattering geometry and reveals only the controls required by that model. The workflow uses absolute SLD contrast, nonnegative continuous size distributions, and selectable trust-region least-squares, Nelder–Mead, or Bayesian MAP fitting.

Model outputs include fitted and uncertainty-bounded intensity curves, effective dI+dQ residuals, number probability, number density, area- and volume-weighted size distributions, cumulative distributions, bin-resolved IQ(0), porosity/phase fractions, pore volume, specific surface area, interfacial area density, bulk density, size statistics, micro/meso/macro contributions, uncertainty intervals, and fit diagnostics. The qualified distribution coordinate can be **Equivalent-volume radius** (default) or **Equivalent-volume diameter**. The internal physical coordinate remains equivalent-volume radius, while every displayed/exported size axis and differential distribution is transformed with the exact Jacobian for the selected basis.

The model workflow feeds the established **Compare**, **Measured**, **Analysed**, **Results**, and **Report** views instead of creating a separate model graph layout. Measured data remain experimental-only; **Analyse** first evaluates the currently checked preprocessing settings and then adds the fitted model to Analysed; Compare presents measured and analysed states together; Results exposes unified scalar, Q-dependent, and size-dependent variables; Report contains calculated results and diagnostics rather than raw data columns. The inspector defaults to 375 px and is horizontally resizable from 325 to 425 px without a hover message. Compact selectors keep their closed control width while the actual opened pop-down expands to show complete labels. Asset-backed help icons open floating white note cards with black text, so guidance never changes the height of the preprocessing/model/algorithm boxes and no help tooltip appears on hover. The visualisation canvases use plain Copy/Cut/Paste/Duplicate/Delete wording and can paste MATSAS objects, normal clipboard text, and clipboard images.

Blank minimum/maximum size entries invoke automatic bounds from the processed Q window after explicit conversion from Å⁻¹ to nm⁻¹; entered limits are expert manual overrides in the selected distribution basis. The main model box also retains **Initial distribution exponent (D₀)** with **Fractal-based** and **Automatic** initialization modes. D₀ initializes the optimizer only and never constrains the final recovered distribution. Algorithm-specific fitting controls show robust loss only for Trust-region least squares and label the draw count as **Uncertainty draws** or **Posterior draws** as applicable.

The structural-output definitions and analytical spherical implementation follow A. Rezaeyan et al., *Journal of Applied Crystallography* (2021), DOI: 10.1107/S1600576721000674. Established non-spherical kernels retain descriptive names and attribution.

## Run from the extracted canonical folder

On Windows, use the bundled launcher so the extracted canonical source is forced ahead of any older installed copy:

```bat
run_app.bat
```

Direct Python launch remains available from the extracted folder:

```bat
python app.py
```

## Build a standalone Windows executable

Open Anaconda Prompt in this folder and run:

```bat
BUILD_EXE_FROM_ANACONDA.bat
```

The executable is created as `dist\MATSAS.exe`. The Windows build uses the bundled multi-resolution ICO and an explicit Windows application identity so the MATSAS icon is shown on the taskbar while the program is open.

## Branding

Release R2026.1 contains the official supplied MATSAS artwork:

- `assets\matsas_logo.png`
- `assets\matsas_icon.png`
- `assets\matsas_icon.ico`

Developer: **Amirsaman Rezaeyan**

## Polydisperse form-factor family canonical release

The Scattering Models workflow now lists Rezaeyan Analytical Polydisperse Sphere — RA-PDSP, Polydisperse Sphere — PDSP, Polydisperse Spheroid, Polydisperse Cylinder, Polydisperse Triaxial Ellipsoid, and Polydisperse Rectangular Prism — Finite Shale Pore. Fixed ratios remain available; Sample-specific mode jointly estimates each sample’s size distribution and shape ratio(s), while Globally fitted mode estimates one shared ratio set across all selected samples. Full size–shape covariance, correlations, confidence intervals, profile-likelihood diagnostics, and propagated derived-property uncertainty are saved in `.matsas` projects.

See `MODEL_INVENTORY.md` for equations, conventions and attribution.

### Reduced 1-D SAS provenance
MATSAS analyses reduced one-dimensional SANS and conventional SAXS profiles. For SAXS, imported metadata can record sample thickness, transmission, empty-cell/capillary subtraction, solvent/background subtraction, absolute calibration, and upstream reduction provenance. MATSAS validates these declarations before analysis and distinguishes upstream corrections from cut-off selection, background subtraction, and optional smoothing performed inside MATSAS. Raw detector-image reduction remains outside the MATSAS workflow.

## Previous MATLAB releases (R2020.1 to R2025.1)

Before R2026.1, MATSAS was distributed as a MATLAB toolbox. Those releases remain available in this repository and on the [Releases page](https://github.com/matsas-software/matsas/releases):

- [MATSAS R2020.1](MATSAS%20R2020.1.zip), [R2020.2](MATSAS%20R2020.2.zip), [R2020.3](MATSAS%20R2020.3.zip), [R2023.1](MATSAS%20R2023.1.zip), [R2024.1](MATSAS%20R2024.1.zip) and [R2025.1](MATSAS_R2025.1.zip)
- [MATSAS Paper](MATSAS%20Paper.pdf) and the [MATSAS manuscript preprint](MATSAS_manuscript_preprint.pdf)

### About the MATLAB versions

MATSAS (MATLAB for Small-Angle Scattering) is an open-source package for analysing small-angle scattering (SAS) data from neutron and X-ray experiments on porous systems and other complex materials.

Originally developed for sedimentary rocks, MATSAS is now a versatile analysis suite applicable to biological macromolecules, composite nanomaterials, polymers, and engineered porous media.

MATSAS enables users to:
- Run VSAS, SAS, or combined analyses.
- Perform background calculation and subtraction.
- Fit scattering data using the PDSP (Polydisperse Spherical Particle) model, featuring an analytical formula for the scattering volume distribution. The fitting procedure uses optimization algorithms that account for instrumental errors, ensuring robust and accurate results.
- Generate a comprehensive suite of pore characterisation parameters, including specific surface area (SSA), pore volume, porosity, pore size distribution (PSD), and fractal dimensions.
- Calculate Porod invariants, specific surface area, and porosity using Porod-law and Guinier analysis routines.

MATSAS is a script-based MATLAB® toolbox that interfaces with Excel or CSV data, allowing easy manipulation, model customisation, and batch processing.

We welcome contributions, comments, and source code improvements from the SAS community via GitHub’s forums or the MATSAS Development Team. The latest release is MATSAS R2025.1; See "Releases".

## Citation

Rezaeyan, A., V. Pipich, and A. Busch (2021), MATSAS: a small-angle scattering computing tool for porous systems, *Journal of Applied Crystallography*, 54(2), 697-706. https://doi.org/10.1107/S1600576721000674

## License

MATSAS is released under the [MIT License](LICENSE).

## Contact

Amirsaman Rezaeyan, MATSAS Development Team, matsas.software@gmail.com

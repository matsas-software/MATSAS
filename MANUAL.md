# MATSAS User Manual

**Release R2026.1** · A step-by-step guide to analysing small-angle neutron and X-ray scattering data with MATSAS.

This manual explains how to use MATSAS, from installing it to exporting results. Each analysis is described as a sequence of numbered steps, followed by a reference of the settings and advice on reading the results. The equations, symbols and algorithms behind every analysis are defined in the companion **Technical Details** (`TECHNICAL_DETAILS.md`, also under **Help → Technical details**). Section numbers of the form "Technical Details 26" refer to that document.

## Contents

- [1. What MATSAS does](#1-what-matsas-does)
- [2. Installing and starting MATSAS](#2-installing-and-starting-matsas)
- [3. A tour of the main window](#3-a-tour-of-the-main-window)
- [4. Preparing your data](#4-preparing-your-data)
- [5. Choosing SANS or SAXS](#5-choosing-sans-or-saxs)
- [6. Importing and managing profiles (Data tab)](#6-importing-and-managing-profiles-data-tab)
- [7. Merging profiles from two q ranges](#7-merging-profiles-from-two-q-ranges)
- [8. Entering sample properties (Properties tab)](#8-entering-sample-properties-properties-tab)
- [9. Calculating scattering-length densities](#9-calculating-scattering-length-densities)
- [10. Two-phase invariant analysis](#10-two-phase-invariant-analysis)
- [11. Three-phase invariant analysis](#11-three-phase-invariant-analysis)
- [12. Reading the invariant results](#12-reading-the-invariant-results)
- [13. Scattering Models: general workflow](#13-scattering-models-general-workflow)
- [14. Choosing a model](#14-choosing-a-model)
- [15. Model families: settings and advice](#15-model-families-settings-and-advice)
- [16. The Results page](#16-the-results-page)
- [17. Working with graphs](#17-working-with-graphs)
- [18. Exporting results](#18-exporting-results)
- [19. Saving and opening projects](#19-saving-and-opening-projects)
- [20. The Help viewer](#20-the-help-viewer)
- [21. Troubleshooting](#21-troubleshooting)
- [22. Units and conventions](#22-units-and-conventions)
- [23. Interpretation limits](#23-interpretation-limits)

---

## 1. What MATSAS does

MATSAS (Multiscale Analysis Tool for Small-Angle Scattering) analyses reduced one-dimensional small-angle scattering profiles, I(q), measured with neutrons (SANS) or X-rays (SAXS). It is designed for porous and heterogeneous materials such as rocks, shales, coals, cements, catalysts and soils, but the models are general.

MATSAS has three workspaces, each opened from a tab in the main window:

| Workspace | What it does | Typical use |
|---|---|---|
| Two-phase Invariant | Integrates q²I(q) over all q (with Guinier and Porod extrapolations) and converts the invariant into the volume fractions of two phases | Total porosity accessible to the probe |
| Three-phase Invariant | Uses a two-phase reference and the invariant of each sample to resolve three phases | Pore saturation by a second fluid, partially filled pores |
| Scattering Models | Fits 33 structural models in 12 families to the data | Pore-size distributions, surface area, fractal, layered, core-shell, interacting, multiphase, pressure–temperature and real-space analyses |

All three workspaces use the same three-step input chain, shown as tabs in the left-hand inspector:

1. **Data**: import and select profiles.
2. **Properties**: enter the sample metadata (pressure, temperature, SLDs, densities) for the selected profiles.
3. **Analysis**: choose the settings and press **Analyse**.

The right-hand side shows the graphs: **Compare**, **Measured**, **Analysed**, **Results** and, in Scattering Models, **Report**.

---

## 2. Installing and starting MATSAS

### 2.1 Windows executable

MATSAS R2026.1 is distributed for Windows in two forms. Neither needs Python or an internet connection.

| Form | How to start | Notes |
|---|---|---|
| Single file | Unzip `MATSAS_R2026.1_Windows.zip` and double-click `MATSAS.exe` | Easiest to share. Each start unpacks the program to a temporary folder, so the first window takes a little longer to appear. |
| Folder | Open the `MATSAS_folder` folder and double-click `MATSAS.exe` | Starts faster. Keep the whole folder together, including `_internal`. |

Windows may show a SmartScreen warning the first time because the executable is not code-signed. Choose **More info → Run anyway** if you trust the source.

### 2.2 Running from source

MATSAS needs Python 3.11 or later (3.12 is used for testing) with the packages in `requirements.txt` (NumPy, SciPy, pandas, Matplotlib, Pillow, openpyxl and xlrd).

1. Open a terminal (on Windows, Anaconda Prompt) in the MATSAS folder.
2. Install the packages once: `pip install -r requirements.txt`.
3. Start MATSAS with `run_app.bat` (Windows) or `python app.py`.

`run_app.bat` makes sure the code in this folder is used even if an older copy of MATSAS is installed elsewhere.

### 2.3 Building the executables yourself

Open Anaconda Prompt in the MATSAS folder and run `BUILD_EXE_FROM_ANACONDA.bat`. It creates a dedicated build environment, runs the qualification tests and builds `dist\MATSAS.exe` and `MATSAS_R2026.1_Windows.zip`. To build the folder version, run the following in the same environment:

```bat
python -m PyInstaller --noconfirm --clean --workpath build\work_onedir MATSAS_onedir.spec
```

The result is `dist\MATSAS_folder\MATSAS.exe`. See `BUILD_EXE.md` for details.

### 2.4 First start

The main window opens on the **Two-phase Invariant** workspace with an empty project. SciPy and pandas are loaded the first time they are needed, so the first analysis of a session takes a moment longer than later ones.

---

## 3. A tour of the main window

### 3.1 Menus

| Menu | Commands |
|---|---|
| File | New, Open…, Save, Save As…, Exit |
| Edit | Undo, Redo, Cut, Copy, Paste, Select All |
| Workspace | Two-phase Invariant, Three-phase Invariant, Scattering Models, Reset graphics view, Maximize, Restore, Full screen, Status bar |
| Help | User manual (F1), Technical details, About |

### 3.2 Scattering technique bar

The bar above the workspaces holds the **Scattering technique** selector (**SANS** or **SAXS**) and a summary of the active contrast, for example "SANS · neutron coherent contrast". The technique applies to the whole project. It decides which SLD the Properties table asks for, which SLD calculator opens, and which instrument columns appear (Section 5).

### 3.3 Inspector and graphs

Each workspace is split into the **inspector** on the left (Data, Properties and Analysis tabs, plus a Reference tab in Three-phase Invariant) and the **graph area** on the right. Drag the divider to resize the inspector (325 to 425 pixels); double-click it to restore the default width.

The graph pages are:

| Page | Shows |
|---|---|
| Compare | Measured and analysed data together, with fits |
| Measured | The imported data only |
| Analysed | The data after cut-off, background subtraction and smoothing, with the fitted curves and their 95 % bands |
| Results | Any result plotted against any sample property, or a q- or size-dependent result |
| Report | (Scattering Models) The calculated results, statistics, uncertainties, warnings and provenance as text |

### 3.4 Help icons and the status bar

Boxes in the Analysis tab have a small help icon in their header. Click it to open a note card that explains the current settings; click it again to close the card. The status bar at the bottom shows the technique and the units in use, for example "SANS · Q: Å⁻¹ · I: cm⁻¹ · Neutron SLD: 10⁻⁶ Å⁻²", and the cursor coordinates when the mouse is over a graph. **Workspace → Status bar** hides or shows it.

---

## 4. Preparing your data

### 4.1 File formats

MATSAS reads reduced one-dimensional profiles from text files (`.txt`, `.dat`, `.asc`, `.ascii`, `.csv`) and spreadsheets (`.xlsx`, `.xls`). It does not reduce raw two-dimensional detector images; reduce and correct your data with the facility software first.

The numerical columns are read in this order:

| Column | Quantity | Unit | Required |
|---|---|---|---|
| 1 | q, scattering vector magnitude | Å⁻¹ | Yes |
| 2 | I, intensity | cm⁻¹ | Yes |
| 3 | dI, one-standard-deviation intensity uncertainty | cm⁻¹ | No, but strongly recommended |
| 4 | dQ, one-standard-deviation q resolution | Å⁻¹ | No |

Header lines and text are skipped. Rows with non-positive q are dropped, rows are sorted by q, and repeated q values are averaged. At least three valid rows are needed. If your q is in nm⁻¹, divide it by 10 before importing.

### 4.2 Optional header metadata

A text file can carry metadata in comment lines of the form `# key: value` (or `! key = value`, `// key: value`) at the top. MATSAS recognises these keys:

| Key | Meaning |
|---|---|
| `intensity_scale` | `Absolute`, `Relative` or `Unknown`. Sets the starting value of the Scale column (Section 4.3). |
| `technique` | `SANS` or `SAXS`. The import is refused if it does not match the project technique. |
| `wavelength_a` | Wavelength in Å |
| `xray_energy_kev` | X-ray energy in keV (SAXS only) |
| `sample_thickness_mm`, `transmission` | Sample thickness and transmission, checked for plausibility |
| `empty_cell_subtraction`, `solvent_background_subtraction`, `absolute_calibration` | Declarations of the upstream reduction steps |
| `instrument`, `beamline`, `source`, `reduction_provenance`, `calibration_provenance` | Free text written to the report |

For example:

```text
# technique: SANS
# intensity_scale: Absolute
# wavelength_a: 6.0
# absolute_calibration: yes
0.0012  1523.4  41.2  0.0002
0.0014  1280.9  33.7  0.0002
```

### 4.3 Absolute and relative intensity

Every profile carries an intensity-scale status: **Absolute**, **Relative** or **Unknown/unverified**. Imported profiles start as **Unknown/unverified**, or as the value declared by an `# intensity_scale:` line in the file header. Set the status in the **Scale** column of the Properties table (Section 8.1). MATSAS never infers absolute calibration from the units alone.

The status matters because some results only make sense on an absolute scale:

| Needs absolute intensity | Works on any scale |
|---|---|
| Invariant-derived volume fractions, porosity and saturations | Guinier radius, power-law and Porod exponents |
| Absolute number densities, specific surface areas and pore volumes | Size distributions and shapes (relative amplitude) |
| Absolute contrast mode of the random-media models | Correlation lengths, peak positions, fractal dimensions |

For data that are not absolute, MATSAS still performs the analysis but withholds the absolute quantities and says so in the warnings. If your data are on an absolute scale, set **Scale** to **Absolute** in the Properties table and click **Apply**.

---

## 5. Choosing SANS or SAXS

Choose the technique **before** importing data, in the **Scattering technique** bar. All workspaces then use matching terms:

| | SANS | SAXS |
|---|---|---|
| Contrast | Neutron coherent SLD | X-ray SLD (from electron density) |
| Extra Properties columns | λₙ (Å), neutron wavelength | Eₓ (keV), X-ray energy; λₓ (Å), wavelength; ρₑ (e Å⁻³), electron density |
| Calculator | Calculate Neutron SLD | Calculate X-ray SLD |
| Instrument modes for merging | SANS, VSANS, USANS | SAXS, WSAXS, USAXS |

Never enter a neutron SLD in a SAXS project or the other way round. A series that mixes SANS and SAXS data is refused. Anomalous SAXS near an absorption edge is not supported: when a SAXS energy series contains energies near an edge of an element in the declared composition, MATSAS blocks the analysis.

---

## 6. Importing and managing profiles (Data tab)

### 6.1 Importing

1. Open the **Data** tab of the workspace.
2. Click **Import files** and select one or more files. Each file becomes one profile, named after the file.
3. Alternatively, click **Insert profile**, give the profile a name and paste columns of numbers copied from a spreadsheet.

### 6.2 Selecting and displaying

The first column of the Data table contains square indicators.

- **Row square (□ / ■)**: shows or hides that profile on the graphs.
- **Header square**: click once to select every profile and display them all; click again to deselect and hide them all.
- **Ctrl-click** and **Shift-click** on rows select several profiles for the next action.
- **Drag** a row by its Sample or Points column to change the order. The order is kept in the project and used in batch results.

### 6.3 Data-tab buttons

| Button | Action |
|---|---|
| Import files | Read profiles from files |
| Insert profile | Paste a profile from the clipboard |
| Merge profiles | Join two q ranges of the same sample (Section 7) |
| Apply | Send the selected rows to the Properties tab |
| Remove | Delete the selected profiles from the project |
| Clear | Remove the selected rows from the current display and Properties selection without deleting them |

Only profiles sent with **Apply** appear in Properties and can be analysed.

---

## 7. Merging profiles from two q ranges

Use **Merge profiles** when the same sample was measured in two configurations (for example SANS and VSANS, or SAXS and USAXS) and you want one continuous profile.

1. In the **Data** tab click **Merge profiles**. The merge window opens.
2. Click **Add sample** to add a row. Each row is one sample and has a **Sample** name field (editable), **Profile A** and **Profile B** name displays, **Mode A** and **Mode B** selectors and **Import profile** buttons.
3. Click **Import profile** for A and for B and choose the two files. If compatible profiles are already in the Data table, the first row may be filled from them.
4. Set **Mode A** and **Mode B** to the instrument configurations (for example USANS and SANS). The two modes must differ.
5. Add more rows for more samples if needed, and tick the rows to process.
6. Choose the **Merge settings** (below), which apply to every ticked row.
7. Click **Merge**. The preview shows the scaled profiles, the overlap and the merged result on log–log axes. If any ticked row fails, nothing is committed and the row status explains why.
8. Click **Insert** to add the merged profiles to the Data table, or **Export** to save each merged profile to a file (TXT, DAT, ASCII, CSV or XLSX).

| Setting | Choices | Advice |
|---|---|---|
| Reference scale | Profile A, Profile B | Hold fixed the profile whose absolute scale you trust most |
| Scaling | Keep current scales, Fit multiplicative factor, Manual factor | Fit multiplicative factor is usual; an additive offset is deliberately not offered because it is a background correction |
| Manual factor | Positive number | Used only with Manual factor |
| Overlap handling | Uncertainty-weighted blend, Prefer lower-q profile, Prefer higher-q profile, Cut at midpoint, Manual transition q | The weighted blend is recommended when both profiles have good dI in the overlap |
| Transition q | q inside the overlap (Å⁻¹) | Used only with Manual transition q |

The two profiles must overlap in q and must not have different pressure or temperature. Source profiles are never changed. To merge three ranges, insert the first merged profile into Data and merge it with the third. MATSAS does not desmear, so check that profiles with very different resolution agree in the overlap. The scale factor and mismatch are recorded with the merged profile (Technical Details 31).

---

## 8. Entering sample properties (Properties tab)

### 8.1 Columns

After **Apply** in the Data tab, the selected profiles appear as rows in the **Properties** table. The columns depend on the technique and workspace:

| Column | Meaning | Unit | Needed for |
|---|---|---|---|
| Name | Sample name (editable) | – | Always |
| P | Pressure | MPa | P-T models (required); Results axis |
| T | Temperature | °C | P-T models (required); screened-charge model; Results axis |
| Scale | Intensity scale: Absolute, Relative or Unknown/unverified (dropdown) | – | Absolute is required for volume fractions, porosity and other absolute outputs (Section 4.3) |
| λₙ | Neutron wavelength (SANS) | Å | Report |
| Eₓ, λₓ, ρₑ | X-ray energy, wavelength and electron density (SAXS) | keV, Å, e Å⁻³ | Report; anomalous-scattering check |
| SLD₁ | SLD of phase 1 (solid, matrix or layer) | 10⁻⁶ Å⁻² | Invariants; most models |
| SLD₂ | SLD of phase 2 (pore fluid, pore, core, free gas or pore liquid) | 10⁻⁶ Å⁻² | Invariants; most models |
| SLD₃ | SLD of phase 3 | 10⁻⁶ Å⁻² | Three-phase Invariant (required); multiphase and P-T models |
| ρ₁ | Mass density of phase 1 | g cm⁻³ | Pores and Particles (per-gram outputs) |
| ρ₂ | Mass density of phase 2 | g cm⁻³ | Pores and Particles; P-T Sorption (free gas) |
| ρ₃ | Mass density of phase 3 | g cm⁻³ | P-T models (sorbed phase or free gas) |

Which phase is "1", "2" and "3" in each model is listed in Section 15 and in Technical Details 30. Blank optional cells are allowed.

### 8.2 Entering values

1. Click a cell and type the value, or use **Insert properties** to open a larger entry window.
2. To fill many rows at once, prepare the table in a spreadsheet (with a header row), copy it and click **Paste**. Rows are matched by sample name; when names do not match but the number of rows equals the number of selected samples, rows are filled in their displayed order.
3. **Copy** copies the selected rows with their header; **Save** writes them to a text file.
4. Click **Apply** in the Properties tab. Values are committed only when every row passes validation; otherwise the faulty cell is reported.

### 8.3 Calculating SLDs

Click **Calculate Neutron SLD** (SANS) or **Calculate X-ray SLD** (SAXS) to open the calculator (Section 9). Copy the result into the SLD cells.

---

## 9. Calculating scattering-length densities

### 9.1 A pure material

1. Open the calculator from the Properties tab. It opens on the **Pure material** tab.
2. In **Material name or formula**, choose a library entry (for example `Quartz`, `Calcite`, `Kaolinite`, `Water`, `Heavy water`, `Carbon dioxide`) or type a chemical formula.
3. Check the **density** (g cm⁻³). Library densities are reference values; replace them with the actual density of your material.
4. Click **Calculate**. The neutron calculator reports the coherent SLD and the scattering length per formula unit; the X-ray calculator reports the electron density (e Å⁻³) and the X-ray SLD. SLDs are in 10⁻⁶ Å⁻².

Formulas use ordinary element symbols with numbers, for example `SiO2`, `CaCO3`, `Al2Si2O5(OH)4` or `CaMg(CO3)2`. Parentheses and fractional subscripts are accepted. Write hydrates with a middle dot (`CuSO4·5H2O`) and deuterium as `D` (`D2O`). The parser does not know about crystal structure, bound water, porosity, or pressure and temperature, so the density you enter decides the result.

### 9.2 A mixture

Use the **Mixture** tab when one phase is a homogeneous mixture, for example an H₂O/D₂O pore fluid or a fine-grained mixed matrix.

1. Add each component from the library or as a formula, with its density.
2. Choose the composition basis: **Volume fraction**, **Volume %**, **Mass fraction** or **Mass %**. The **Total** must reach 1 or 100 %.
3. Click **Calculate**. The mixture SLD is the volume-weighted mean of the component SLDs; mass fractions are first converted to volume fractions with the component densities (Technical Details 3.2).

Do not average SLDs of phases that form separate scattering domains (for example separate quartz and calcite grains next to pores); those are separate phases in the analysis.

### 9.3 The material library

Both calculators share the library below. Densities are nominal reference values and can be edited. Gas entries are ideal-gas densities at 25 °C and 1 atm; for gases at real pressure and temperature use the P-T models (Section 15.9), which compute the density with an equation of state.

| Name | Category | Formula | Reference density (g/cm³) | Chemical / material details |
|---|---|---|---:|---|
| Quartz | Mineral | `SiO2` | 2.65 | Crystalline silica (alpha-quartz). |
| Amorphous silica | Material | `SiO2` | 2.2 | Fused/amorphous silica reference density. |
| Albite | Mineral | `NaAlSi3O8` | 2.62 | Sodium feldspar end member. |
| Orthoclase | Mineral | `KAlSi3O8` | 2.56 | Potassium feldspar end member. |
| Anorthite | Mineral | `CaAl2Si2O8` | 2.76 | Calcium plagioclase end member. |
| Muscovite | Mineral | `KAl2(AlSi3O10)(OH)2` | 2.83 | Dioctahedral mica. |
| Biotite | Mineral | `K(Mg3)(AlSi3O10)(OH)2` | 3.09 | Mg-rich reference composition for biotite mica. |
| Kaolinite | Mineral | `Al2Si2O5(OH)4` | 2.6 | 1:1 dioctahedral clay mineral. |
| Illite | Mineral | `K0.65Al2(Al0.65Si3.35)O10(OH)2` | 2.75 | Representative illite composition; natural illite is compositionally variable. |
| Montmorillonite | Mineral | `Na0.33(Al1.67Mg0.33)Si4O10(OH)2` | 2.35 | Representative Na-montmorillonite layer composition; interlayer water is not included. |
| Chlorite | Mineral | `Mg5Al(AlSi3)O10(OH)8` | 2.75 | Mg-rich chlorite reference composition. |
| Forsterite | Mineral | `Mg2SiO4` | 3.27 | Magnesium olivine end member. |
| Fayalite | Mineral | `Fe2SiO4` | 4.39 | Iron olivine end member. |
| Enstatite | Mineral | `Mg2Si2O6` | 3.2 | Mg orthopyroxene end member. |
| Diopside | Mineral | `CaMgSi2O6` | 3.28 | Ca-Mg clinopyroxene. |
| Wollastonite | Mineral | `CaSiO3` | 2.86 | Calcium silicate. |
| Zircon | Mineral | `ZrSiO4` | 4.65 | Zirconium silicate. |
| Calcite | Mineral | `CaCO3` | 2.71 | Trigonal calcium carbonate. |
| Aragonite | Mineral | `CaCO3` | 2.93 | Orthorhombic calcium carbonate polymorph. |
| Dolomite | Mineral | `CaMg(CO3)2` | 2.85 | Calcium-magnesium carbonate. |
| Magnesite | Mineral | `MgCO3` | 3 | Magnesium carbonate. |
| Siderite | Mineral | `FeCO3` | 3.96 | Iron carbonate. |
| Rhodochrosite | Mineral | `MnCO3` | 3.69 | Manganese carbonate. |
| Ankerite | Mineral | `CaFe0.5Mg0.5(CO3)2` | 3.05 | Representative Fe-Mg ankerite composition; natural compositions vary. |
| Gypsum | Mineral | `CaSO4(H2O)2` | 2.32 | Hydrated calcium sulfate (CaSO4·2H2O). |
| Anhydrite | Mineral | `CaSO4` | 2.98 | Anhydrous calcium sulfate. |
| Barite | Mineral | `BaSO4` | 4.48 | Barium sulfate. |
| Celestite | Mineral | `SrSO4` | 3.96 | Strontium sulfate. |
| Halite | Mineral | `NaCl` | 2.17 | Sodium chloride. |
| Sylvite | Mineral | `KCl` | 1.99 | Potassium chloride. |
| Fluorite | Mineral | `CaF2` | 3.18 | Calcium fluoride. |
| Hydroxyapatite | Mineral | `Ca5(PO4)3(OH)` | 3.16 | Hydroxyl apatite end member. |
| Hematite | Mineral | `Fe2O3` | 5.26 | Iron(III) oxide. |
| Magnetite | Mineral | `Fe3O4` | 5.18 | Mixed-valence iron oxide. |
| Goethite | Mineral | `FeO(OH)` | 4.28 | Iron oxyhydroxide. |
| Rutile | Mineral | `TiO2` | 4.25 | Rutile polymorph of titanium dioxide. |
| Anatase | Mineral | `TiO2` | 3.89 | Anatase polymorph of titanium dioxide. |
| Corundum | Mineral | `Al2O3` | 3.99 | Crystalline aluminum oxide. |
| Periclase | Mineral | `MgO` | 3.58 | Magnesium oxide. |
| Brucite | Mineral | `Mg(OH)2` | 2.39 | Magnesium hydroxide. |
| Gibbsite | Mineral | `Al(OH)3` | 2.42 | Aluminum hydroxide polymorph. |
| Boehmite | Mineral | `AlO(OH)` | 3.01 | Aluminum oxyhydroxide. |
| Pyrite | Mineral | `FeS2` | 5.01 | Cubic iron disulfide. |
| Marcasite | Mineral | `FeS2` | 4.89 | Orthorhombic iron disulfide. |
| Chalcopyrite | Mineral | `CuFeS2` | 4.19 | Copper iron sulfide. |
| Sphalerite | Mineral | `ZnS` | 4.09 | Zinc sulfide. |
| Water | Fluid | `H2O` | 0.997 | Liquid H2O reference near room temperature. |
| Heavy water | Fluid | `D2O` | 1.106 | Liquid D2O reference near room temperature; D denotes deuterium. |
| Glycerol | Fluid | `C3H8O3` | 1.261 | Liquid glycerol reference near room temperature. |
| Propylene glycol | Fluid | `C3H8O2` | 1.036 | Liquid propylene glycol reference near room temperature. |
| Carbon dioxide | Gas | `CO2` | 0.00179885 | CO2 gas; editable ideal-gas reference density at 25 °C and 1 atm. Use the pressure-temperature property workflow when experimental P-T conditions are available. |
| Methane | Gas | `CH4` | 0.00065572 | CH4 gas; editable ideal-gas reference density at 25 °C and 1 atm. |
| Hydrogen | Gas | `H2` | 8.23972e-05 | H2 gas; editable ideal-gas reference density at 25 °C and 1 atm. H denotes protium/natural hydrogen in the calculator. |
| Deuterium | Gas | `D2` | 0.000164649 | D2 gas; editable ideal-gas reference density at 25 °C and 1 atm. D is explicit deuterium (²H) for neutron contrast calculations. |
| Nitrogen | Gas | `N2` | 0.00114502 | N2 gas; editable ideal-gas reference density at 25 °C and 1 atm. |
| Oxygen | Gas | `O2` | 0.00130792 | O2 gas; editable ideal-gas reference density at 25 °C and 1 atm. |
| Helium | Gas | `He` | 0.000163603 | He gas; editable ideal-gas reference density at 25 °C and 1 atm; natural-isotopic-composition neutron scattering length is used. |
| Argon | Gas | `Ar` | 0.00163284 | Ar gas; editable ideal-gas reference density at 25 °C and 1 atm. |
| Nahcolite | Mineral | `NaHCO3` | 2.21 | Sodium bicarbonate mineral. |
| Natron | Mineral | `Na2CO3(H2O)10` | 1.46 | Hydrated sodium carbonate mineral. |
| Trona | Mineral | `Na3H(CO3)2(H2O)2` | 2.14 | Hydrated sodium bicarbonate-carbonate mineral. |
| Thenardite | Mineral | `Na2SO4` | 2.66 | Anhydrous sodium sulfate. |
| Mirabilite | Mineral | `Na2SO4(H2O)10` | 1.46 | Hydrated sodium sulfate. |
| Epsomite | Mineral | `MgSO4(H2O)7` | 1.68 | Hydrated magnesium sulfate. |
| Kieserite | Mineral | `MgSO4(H2O)` | 2.57 | Monohydrated magnesium sulfate. |
| Carnallite | Mineral | `KMgCl3(H2O)6` | 1.6 | Hydrated potassium-magnesium chloride. |
| Portlandite | Mineral | `Ca(OH)2` | 2.24 | Crystalline calcium hydroxide. |
| Lime | Material | `CaO` | 3.34 | Calcium oxide reference. |
| Ice Ih | Material | `H2O` | 0.917 | Hexagonal ice reference density near 0 °C. |
| Graphite | Material | `C` | 2.26 | Crystalline graphite reference density. |
| Diamond | Material | `C` | 3.51 | Crystalline diamond reference density. |
| Silicon | Material | `Si` | 2.33 | Elemental crystalline silicon. |
| Silicon carbide | Material | `SiC` | 3.21 | Representative dense SiC. |
| Aluminum | Material | `Al` | 2.7 | Elemental aluminum. |
| Iron | Material | `Fe` | 7.87 | Elemental iron reference. |
| Nickel | Material | `Ni` | 8.9 | Elemental nickel. |
| Copper | Material | `Cu` | 8.96 | Elemental copper. |
| Zinc | Material | `Zn` | 7.14 | Elemental zinc. |
| Polyethylene | Material | `C2H4` | 0.94 | Representative polyethylene repeat-unit composition. |
| Polystyrene | Material | `C8H8` | 1.05 | Representative polystyrene repeat-unit composition. |
| PMMA | Material | `C5H8O2` | 1.18 | Poly(methyl methacrylate) repeat-unit composition. |
| PTFE | Material | `C2F4` | 2.2 | Polytetrafluoroethylene repeat-unit composition. |
| PVC | Material | `C2H3Cl` | 1.38 | Poly(vinyl chloride) repeat-unit composition. |

The library is a curated starting point, not a mineralogical database. When the composition, hydration, substitution, porosity, pressure or temperature of your material differs from the entry, edit the formula or density before calculating.

---

## 10. Two-phase invariant analysis

The two-phase invariant gives the volume fractions of two phases (usually solid and pore space) from the total scattering, independently of the pore shape. It needs absolute intensity and the SLDs of both phases (Technical Details 11 and 15).

### 10.1 Step by step

1. Select **SANS** or **SAXS** in the technique bar.
2. Open the **Two-phase Invariant** workspace and its **Data** tab.
3. Import the profiles (Section 6) and check them on the **Measured** page. The curves should be smooth over the whole q range, without steps between detector configurations.
4. Select the profiles to analyse and click **Apply**.
5. In **Properties**, set **Scale** to **Absolute** for calibrated data, enter SLD₁ (solid) and SLD₂ (pore fluid; for empty pores, the SLD of the gas or 0 for vacuum) for every row, and click **Apply**.
6. Open the **Analysis** tab. Leave every range blank for the first run; MATSAS chooses automatic ranges (Section 10.2).
7. Select the profiles and click **Analyse**.
8. Open the **Analysed** page and check the fits: the background, Guinier, fractal and Porod fits are drawn over their ranges as shaded bands. Each fit should follow the data over its band.
9. Adjust the ranges where a fit is poor and click **Analyse** again.
10. Read the results (Section 12) on the **Results** page and in the warnings, then click **Export results**.

### 10.2 Analysis settings

| Box | Setting | Meaning |
|---|---|---|
| Cut-off | Q min, Q max (Å⁻¹) | Only data in this interval are corrected, fitted and integrated. Blank keeps all data. |
| Correction model | Background | How the flat incoherent background is found: `porod_plus_constant` (fit I = K q⁻⁴ + B at high q), `high_q_mean` (mean of the highest-q points), `manual`, or `none` |
| Correction model | Manual I (cm⁻¹) | The background when Background is `manual` |
| Correction model | Porod tail | `fixed_4` uses the Porod exponent 4 for the high-q extrapolation; `fit_exponent` fits the exponent |
| Fit ranges | Background, Guinier, Fractal, Porod: Q min and Q max | The q interval of each fit. Blank uses the automatic range. All ranges must lie inside the cut-off. |
| Denoising | Apply local polynomial smoothing; Q min, Q max; Strength % | Optional smoothing of the background-corrected data over an interval (0 to 100 %) |
| Numerical options | Clip negative analysed intensity only during invariant integration | Treats negative points (after background subtraction) as zero in the integral only |
| Numerical options | Use the phase-2 root below 0.5 in the two-phase inversion | The invariant gives φ₂(1 − φ₂), which has two roots; ticked (default) chooses φ₂ < 0.5 |

The automatic ranges are fixed fractions of the retained q interval on a logarithmic scale: background the top 30 % (or 15 % for `high_q_mean`), Guinier the lowest 20 %, fractal 25 % to 70 %, Porod the top 20 %. They are starting points; always check them on the Analysed page.

### 10.3 Choosing ranges well

- **Guinier range.** Use the lowest q points where log I against q² is straight. MATSAS warns when q_max·Rg exceeds 1.3, which means the range extends beyond the Guinier regime.
- **Porod range.** Use the highest q points where I q⁴ is flat after background subtraction. If the slope there is clearly not −4, select `fit_exponent`.
- **Background range.** Use the flat top of the curve. Too low a background leaves a rising I q⁴ at high q; too high a background makes the data fall steeply or go negative.
- **Denoising** changes the data used for fitting and integration, not just the picture. Use the lowest strength that removes point-to-point noise, and compare the measured and analysed curves.

---

## 11. Three-phase invariant analysis

The three-phase analysis resolves three phases, for example solid, water-filled pores and gas-filled pores, from the invariant of each sample and the porosity of a two-phase reference (Technical Details 16). Typical uses are contrast-matching and saturation experiments.

### 11.1 Step by step

1. Open the **Three-phase Invariant** workspace and its **Reference** tab.
2. Click **Import reference** (or **Insert reference**) and load the two-phase reference profile, for example the dry sample.
3. Under **Reference properties**, enter the reference Name, P, T, Scale (Absolute), SLD₁ and SLD₂, and click **Apply**. **Plot reference** shows it on the graphs.
4. Open the **Data** tab and import the sample profiles, for example the same sample at several fluid saturations.
5. Select them and click **Apply**.
6. In **Properties**, set **Scale** to **Absolute**, enter SLD₁, SLD₂ and SLD₃ for every row and click **Apply**. SLD₂ and SLD₃ must differ.
7. Set the Analysis options as in Section 10.2. They apply to the reference and to the samples.
8. Select the samples and click **Analyse**. MATSAS analyses the reference once, takes its porosity and uncertainty, and then solves each sample.
9. Read the phase fractions, the saturations of phases 2 and 3, the change of the invariant from the reference, and the warnings on the **Results** page.

### 11.2 When the inversion fails

A negative discriminant or a fraction outside its physical range means that the invariant of the sample and the reference porosity cannot both be right for the SLDs entered. Check the SLDs and their units, the absolute scaling of both profiles, the background and the extrapolations, and whether the reference really is two-phase.

---

## 12. Reading the invariant results

The **Results** page lists, for each profile, the invariant and its parts, the fits, the phase fractions and their uncertainties, and the warnings.

| Result | Meaning |
|---|---|
| Total invariant (Å⁻⁴) | Q = Q_Guinier + Q_measured + Q_Porod |
| Guinier, measured and Porod invariants | The low-q extrapolation, the integral over the measured data, and the high-q extrapolation. A large extrapolated share means the q range does not capture the structure well. |
| Normalized invariant | Y = Q/(2π²Δρ²), which must lie between 0 and 0.25 |
| Phase volume fractions | φ₁ and φ₂ (and φ₃), with one-standard-deviation uncertainties |
| Saturations | Fraction of the pore space occupied by phase 2 and by phase 3 (three-phase only) |
| Guinier radius Rg (Å), fractal exponent, Porod exponent | From the fits |
| Background (cm⁻¹) | The subtracted background |
| Fit statistics | n, degrees of freedom, R², adjusted R², RMSE, MAE, residual sum of squares and reduced χ² |

**Diagnostics.** MATSAS compares each extrapolation with the data at the boundary of the measured range and warns when they differ by more than 20 %. It warns when q_max·Rg > 1.3. A **partial invariant** label means the Guinier or Porod extrapolation was not available; the result then covers only part of the scattering and any fraction derived from it is marked accordingly.

**Uncertainties** include the dI of the data, the background uncertainty and the covariance of the Guinier and Porod fits (and, for three-phase, the reference porosity). They do not include the SLD uncertainty, the q resolution, the effect of the chosen fit ranges or the correlations introduced by smoothing (Technical Details 14). Treat very small uncertainties with caution.

---

## 13. Scattering Models: general workflow

### 13.1 Step by step

1. Open the **Scattering Models** workspace. Import profiles in its **Data** tab and click **Apply**.
2. In **Properties**, set **Scale** (Absolute for calibrated data), enter the values that your model needs (Section 15 lists them per family) and click **Apply**.
3. Open the **Analysis** tab. In the first box, choose the preprocessing:
    - **Cut-off**: the q interval to keep (off by default);
    - **Background subtraction**: the methods of Section 10.2 (on by default);
    - **Local polynomial smoothing** (off by default).
4. In the **Model and settings** box choose the **family** and then the **model**. Only the settings that the model uses are shown.
5. Enter starting values or keep the defaults. Most families search for a good starting point themselves.
6. In the **Fitting** box choose the algorithm and options (Section 13.2).
7. Select the profiles and click **Analyse**. The preprocessing runs first, then the fit.
8. Check the fit on the **Analysed** page: the model curve with its 95 % band, and the weighted residuals. Residuals should scatter around zero without a pattern.
9. Read the **Report** page, especially the warnings, and plot results on the **Results** page.
10. Click **Export results**. Completed fits are saved with the project and reopen without refitting.

### 13.2 Fitting options

| Setting | Choices and default | Advice |
|---|---|---|
| Algorithm | Trust-region least squares (default), Nelder–Mead, Bayesian MAP | Trust-region is fast and gives a covariance. Nelder–Mead needs no derivatives. Bayesian MAP (Pores and Particles) adds a smoothness prior to the size distribution. |
| Maximum iterations | 2500 | Raise it if the fit stops without converging |
| Tolerance | 1 × 10⁻⁷ | Smaller is stricter and slower |
| Robust loss | linear, soft_l1 (default), huber, cauchy, arctan | Trust-region only. soft_l1 reduces the pull of outlying points; use linear for a classical least-squares fit |
| Uncertainty draws / Posterior draws | 400 | Number of random parameter draws used for the 95 % bands; the seed is fixed so results are reproducible |
| Use dI weighting | On | Weights each point by its uncertainty. Missing dI is replaced by 5 % of I (with a warning). |
| Use dQ weighting | On | Adds the q resolution to the uncertainty through the slope of the model. The model itself is not smeared. |

### 13.3 Where the phase SLDs come from

When the Properties table holds SLD₁, SLD₂ or SLD₃ for a dataset, every model uses them in place of the SLD fields of the Analysis panel. The panel values are only used when the Properties cells are blank. The report states which source was used. Section 15 gives the meaning of each column per family; Technical Details 30 gives the full table.

---

## 14. Choosing a model

| If your sample looks like… | Start with | Family |
|---|---|---|
| Pores or grains of a range of sizes in a matrix | RA-PDSP, or a spheroid, cylinder, triaxial or prism model for anisotropic pores | Pores and Particles |
| A disordered two-phase structure with one length scale | Random Two-Phase Correlation — DAB | Random Two-Phase Media |
| A power law over a wide q range | Finite-Domain Surface Fractal (slope between −3 and −4) or Mass Fractal (slope above −3) | Fractal Interfaces and Aggregates |
| Several Guinier knees and power laws | Multilevel Unified Scattering | Hierarchical and Bicontinuous Media |
| A broad peak | Teubner–Strey (bicontinuous) or Broad Correlation Peak | Hierarchical and Bicontinuous Media |
| Coated grains, lined pores, particles with a shell | Polydisperse Core-Shell Sphere, Spheroid or Cylinder | Core-Shell, Coatings, and Adsorbed Layers |
| Bragg peaks from clay or lamellar stacking, slit pores | Finite Lamellar / Slit-Pore Stack, Paracrystalline Stack or Caillé stack | Layered, Slit-Pore, and Clay Structures |
| A correlation peak from crowded pores or particles | Hard-Sphere, then Sticky, Square-Well or Screened-Charge | Pore Spatial Correlations and Interactions |
| A contrast-variation series (for example H₂O/D₂O) | Joint Contrast-Series Correlation | Multiphase and Contrast-Variation Media |
| Gas adsorbing in pores, measured at several pressures | Free-Gas plus Sorbed-Layer plus Matrix | P-T Sorption Systems |
| Gas coming out of a liquid as pressure falls | Free-Gas Exsolution/Dissolution Population | P-T Exsolution/Dissolution Systems |
| Two or more structural levels of different kinds | Bounded Composite Builder | Composite and Multicontinuum Media |
| A model-free check of size or correlation length | Regularized Finite-Object p(r) or Isotropic Two-Point Correlation | Real-Space Porous-Media Analysis |

Prefer the simplest model that fits the data without systematic residuals. Compare models by their reduced χ² and residuals, and read the identifiability warnings before interpreting a parameter.

---

## 15. Model families: settings and advice

Each subsection lists the panel settings, what the Properties columns mean for that family, what is fitted, and practical advice. The equations are in the Technical Details section given in brackets.

### 15.1 Pores and Particles (Technical Details 18)

**Models:** Rezaeyan Analytical Polydisperse Sphere — RA-PDSP; Polydisperse Sphere — PDSP; Polydisperse Spheroid; Polydisperse Cylinder; Polydisperse Triaxial Ellipsoid; Polydisperse Rectangular Prism — Finite Shale Pore.

These models recover a non-negative distribution of pore (or particle) sizes. The size coordinate is the equivalent-volume radius R_v (or diameter D_v), the radius of a sphere with the same volume as the pore.

**Properties:** SLD₁ = matrix, SLD₂ = pore content; ρ₁ = grain density and ρ₂ = pore-fluid density (both required for bulk density, pore volume and surface area per gram).

| Setting | Default | Meaning |
|---|---|---|
| Distribution basis | Equivalent-volume radius | Radius or diameter for all size inputs, plots and exports |
| R_v,min, R_v,max (or D_v,min, D_v,max) | Blank (automatic from the q range) | Size range of the distribution, nm |
| Distribution bins | 72 | Number of size bins |
| Basis functions | 12 | Number of smooth functions that build the distribution |
| Smoothness | 0.08 | Strength of the smoothing penalty on the distribution |
| Initialisation | Automatic | Automatic tries several starting exponents; Fractal-based starts from a power law with exponent D₀ |
| D₀ | 2.8 | Starting exponent for Fractal-based initialisation only |
| dQ iterations | 3 | Passes used to update the dQ weighting |
| Porosity warning | 0.60 | Warn if the recovered porosity exceeds this value |
| Shape ratio(s) | Model-dependent | Spheroid c/a (0.35); cylinder L/(2R) (5.0); triaxial b/a (0.65) and c/a (0.25); prism width/length b/a (0.40) and aperture/length c/a (0.08) |
| Ratio mode | Fixed | Fixed, Sample-specific (fitted per sample) or Globally fitted (one shared ratio for all selected samples) |
| Orientation order, Azimuth order | 32 × 48 (prism 96 × 144) | Quadrature for orientation averaging. Lower orders are faster but less accurate. |

**Advice.**
- Start with RA-PDSP. PDSP reproduces the original bin-centre method of the 2021 MATSAS publication.
- Leave the size range blank at first. If the report says that much of the distribution sits at a range limit, widen the range.
- For spheroids and cylinders, the starting ratio picks the branch: below 1 for flat (oblate or disc-like) pores, above 1 for elongated ones.
- Prism fits take about 15 s because of the fine orientation grid; do not lower it for final results.
- The classic outputs of the 2021 publication (Df, Ds, Dp, specific surface area and pore volume per gram, micro-, meso- and macropore splits, dV/dlog D, error sensitivity) are available on the Results page for any fit in this family.

### 15.2 Random Two-Phase Media (Technical Details 19)

**Models:** Random Two-Phase Correlation — DAB; Gaussian Random Correlation.

| Setting | Meaning |
|---|---|
| Normalization | **Relative amplitude**: fit an amplitude. **Absolute contrast**: compute the amplitude from the volume fraction and contrast (absolute data only). |
| Correlation length (nm) | Starting value of ξ |
| Volume fraction ± uncertainty, SLD contrast ± uncertainty | Absolute mode. Properties SLD₁ and SLD₂ replace the contrast when given. |
| Relative amplitude | Relative mode starting amplitude |
| Model background (cm⁻¹) | Starting background |

Use DAB for sharp, randomly shaped interfaces (I falls as q⁻⁴ at high q) and the Gaussian model for diffuse ones.

### 15.3 Fractal Interfaces and Aggregates (Technical Details 20)

**Models:** Finite-Domain Surface Fractal; Diffuse-Interface Porod; Mass Fractal; Combined Mass-Surface Fractal.

| Model | Settings |
|---|---|
| Finite-Domain Surface Fractal | Surface fractal dimension Ds (2 to 3), lower and upper cut-off lengths (nm) |
| Diffuse-Interface Porod | Domain scale (nm), interface width (nm) |
| Mass Fractal | Mass fractal dimension Dm (1 to 3), primary-unit size (nm), correlation length (nm) |
| Combined Mass-Surface Fractal | Dm, Ds, primary Rg (nm), aggregate Rg (nm) |
| All | Amplitude and background |

A surface fractal gives a slope between −3 and −4; a mass fractal a slope between −1 and −3. The cut-off lengths are only meaningful when the data show the bends at q ≈ 1/length.

### 15.4 Hierarchical and Bicontinuous Media (Technical Details 21)

**Models:** Multilevel Unified Scattering; Teubner-Strey; Broad Correlation Peak.

- **Unified:** **Add level** and **Remove level** set 1 to 3 levels. Enter the radii of gyration from the largest to the smallest, the power-law exponents, the Guinier scales, the power scales and the background. Each level should show its own knee in the data.
- **Teubner–Strey:** periodicity d (nm), correlation length ξ (nm), amplitude and background. Valid only for a peaked curve (2πξ > d).
- **Broad peak:** peak position q₀ (Å⁻¹), correlation length (nm), peak scale, q⁻⁴ tail scale and background.

### 15.5 Core-Shell, Coatings, and Adsorbed Layers (Technical Details 22)

**Models:** Polydisperse Core-Shell Sphere; Polydisperse Core-Shell Spheroid; Polydisperse Core-Shell Cylinder.

**Properties:** SLD₁ replaces the Matrix SLD; SLD₂ replaces the Core SLD. The shell SLD is fitted.

| Setting | Meaning |
|---|---|
| Distribution mode | **Total-size distribution, fixed shell thickness** or **Shell-thickness distribution, fixed core size** |
| Core radius (nm), Shell thickness (nm) | Starting sizes |
| Width (CV) | Relative width of the size distribution, 0 to 0.5 |
| Core, Shell, Matrix SLD (10⁻⁶ Å⁻²) | Contrasts |
| Outer volume fraction | Starting scale (the particle volume fraction) |
| Background (cm⁻¹) | Starting background |
| Core axial ratio, polar/equatorial shell ratio, orientation order | Spheroid only |
| Core L/(2R), orientation order | Cylinder only |

**Fitted:** core radius, shell thickness, shell SLD, width, scale and background. The fit first screens a grid of starting points, so the defaults rarely need tuning. Spheroid and cylinder fits take tens of seconds. If part of a broad total-size distribution would need a negative core, that part is cut off and reported; the fit is refused if more than 5 % would be cut.

### 15.6 Layered, Slit-Pore, and Clay Structures (Technical Details 23)

**Models:** Single Lamella; Finite Lamellar / Slit-Pore Stack; Paracrystalline Stack; Caille-Type Fluctuating Stack.

**Properties:** SLD₁ replaces the Layer SLD; SLD₂ replaces the Pore-fluid SLD.

| Setting | Meaning |
|---|---|
| Layer/wall thickness (nm) | Thickness t of one sheet |
| Aperture/gap (nm) | Space g between sheets (stacks) |
| Layer count | Number N of sheets per stack (stacks) |
| Fit layer count | On by default: N is fitted and the entered count is only a starting value |
| Spacing disorder (relative σ) | Spread of the spacing (finite and paracrystalline stacks) |
| Caillé parameter η | Strength of membrane undulations (Caillé stack) |
| Thickness CV | Spread of the thickness (single lamella) |
| Layer SLD, Pore-fluid SLD, Material volume fraction, Background | Contrast, scale and background |
| Globally link swelling series | Fit several samples together with one shared layer thickness and a separate gap for each |

**Advice.** The spacing d = t + g sets the first Bragg peak at q = 2π/d. At least two Bragg orders in the q range are needed to separate t, g and the disorder; a stack with no peak in the range cannot be identified. Choose the stack model by how the peaks broaden with order: little broadening (finite stack), steady broadening (paracrystal) or long tails (Caillé). Stack fits take 10 to 30 s.

### 15.7 Pore Spatial Correlations and Interactions (Technical Details 24)

**Models:** Hard-Sphere Structure Factor; Sticky-Hard-Sphere Structure Factor; Square-Well Structure Factor; Screened-Charge Reference-RPA.

| Setting | Meaning |
|---|---|
| Effective interaction radius (nm) | Half the closest centre-to-centre distance |
| Volume fraction | Fraction of the volume occupied by the spheres (below 0.6) |
| Stickiness, perturbation | Sticky model: smaller stickiness means stronger attraction; perturbation is the well width relative to the diameter (0.01 to 0.1) |
| Well depth (k_BT), width/diameter | Square-well model, valid only for volume fraction below 0.08, depth below 1.5 k_BT and width 1 to 1.5 |
| Charge (e), screening length (nm), relative dielectric constant | Screened-charge model |
| Temperature (K), used when Properties T is blank | Screened-charge model; normally T comes from Properties (°C) |
| Radius polydispersity (σ/R, Schulz) | 0 for equal spheres; fitted when greater than 0 |
| Model scale (cm⁻¹), background | Forward intensity and background |

Start with the hard-sphere model. Add attraction or charge only if the peak shape needs it; charge and screening length are often strongly correlated.

### 15.8 Multiphase and Contrast-Variation Media (Technical Details 25)

**Models:** Reference-Assisted Three-Component Correlation; Joint Contrast-Series Correlation.

**Properties:** SLD₁, SLD₂ and SLD₃ are required for every dataset; they are the SLDs of the solid, the second and the third component in that dataset's contrast state.

| Setting | Meaning |
|---|---|
| Solid fraction, third-component fraction | Fixed fractions φ₁ and φ₃ (φ₂ = 1 − φ₁ − φ₃) |
| Shared correlation length (nm) | Starting ξ, shared by all datasets |
| Calibration scale | Starting common scale factor |
| Common starting background (cm⁻¹) | Starting background of every dataset |
| SLD uncertainty | Propagated to an intensity band |
| Reference provenance | Free text recording where the fractions come from |

Select all datasets of the series together before **Analyse**. Use the reference-assisted model when the fractions come from the three-phase invariant or a porosity measurement, and the joint model for an H₂O/D₂O (or similar) contrast series of one sample.

### 15.9 P-T Sorption Systems (Technical Details 26)

**Model:** Free-Gas plus Sorbed-Layer plus Matrix. Pores contain free gas in their core and an adsorbed (sorbed) layer of denser gas on the wall; there is no liquid. The layer thickness follows a Langmuir isotherm in pressure.

**Step by step.**

1. Import the profiles of one sample measured at several pressures (and temperatures). Select them and click **Apply**.
2. In **Properties**, enter **P (MPa)** and **T (°C)** for every row; both are required. Enter **SLD₁** for the matrix if you know it.
3. Optionally enter the free-gas density **ρ₂** (g cm⁻³) or the free-gas SLD **SLD₂**, and the sorbed-phase density **ρ₃** or SLD **SLD₃**, for each state. Blank cells are computed (below).
4. In **Analysis**, choose the family **P-T Sorption Systems** and select the **Gas**: CO2, CH4, CD4, N2, Ar, H2, He, C2H6 or Custom.
5. Enter starting values for the pore median radius, pore CV, pore volume fraction, sorbed-layer capacity t_max, Langmuir pressure P_L, matrix SLD, matrix amplitude, matrix correlation length and background. Leave **Sorbed-phase density** blank to use the default for the gas.
6. Select all the pressure states together and click **Analyse**. The model is fitted to the whole series at once.

| Property column | Role |
|---|---|
| SLD₁ | Matrix SLD |
| SLD₂, or ρ₂ | Free gas (SLD, or density from which the SLD is computed) |
| SLD₃, or ρ₃ | Sorbed phase (SLD, or density) |

The free-gas SLD is taken from SLD₂ if given, otherwise from ρ₂, otherwise from the Peng–Robinson density of the selected gas at that P and T. The sorbed-phase SLD is taken from SLD₃, otherwise ρ₃, otherwise the panel **Sorbed-phase density**, otherwise the default density of the gas. A **Custom** gas has no equation of state, so its SLDs must be entered. **Gas property uncertainty** (relative, default 0.02) is propagated to the gas SLD.

**Fitted (shared by all states):** t_max, P_L, pore median radius, pore volume fraction, matrix amplitude and background. **Reported per state:** gas density and its source, free-gas and sorbed SLDs, layer thickness, sorbed and free-gas volume fractions, excess sorbed mass, and whether the sorbed amount rises steadily with pressure or shows hysteresis.

**Advice.** Peng–Robinson densities are about 10 % low for CO₂ in the dense supercritical region (near and above 7.4 MPa and 31 °C); enter measured densities in ρ₂ there. The default sorbed densities are rough starting values; replace them with literature or measured values for your system.

### 15.10 P-T Exsolution/Dissolution Systems (Technical Details 27)

**Model:** Free-Gas Exsolution/Dissolution Population. Gas bubbles appear in a pore liquid when the pressure falls below an onset pressure, and grow as it falls further.

**Step by step.** As for sorption (Section 15.9), with these differences:

| Property column | Role |
|---|---|
| SLD₁ | Matrix SLD |
| SLD₂ | Pore-liquid SLD (replaces the panel value) |
| SLD₃, or ρ₃ | Free gas (SLD, or density) |

| Setting | Meaning |
|---|---|
| Gas, gas property uncertainty | As for sorption |
| Onset (MPa) | Pressure below which gas comes out of solution |
| Gas-fraction slope (MPa⁻¹) | Increase of the gas volume fraction per MPa below onset |
| Bubble median at onset (nm), bubble growth (nm MPa⁻¹), bubble CV | Bubble size and its growth |
| Pore-liquid SLD | Contrast of the liquid around the bubbles |
| Matrix SLD, matrix amplitude, matrix correlation length, background | Matrix scattering and background |

**Fitted (shared by all states):** onset, gas-fraction slope, bubble median at onset, bubble growth, matrix amplitude and background. **Reported per state:** gas fraction, bubble size, whether exsolution is active, gas density and SLD, and path diagnostics (steady change with pressure, reversals, hysteresis).

### 15.11 Composite and Multicontinuum Media (Technical Details 28)

**Model:** Bounded Composite Builder. The intensity is a sum of up to five components plus one background.

1. Pick a **Template**: Matrix + fracture; Micropore + mesopore + macropore; Pore + mineral aggregate; or Free gas + sorbed layer + matrix.
2. Or build your own: choose an **Add component kind** (sphere_pore, random_dab, mass_fractal, lamellar_fracture, interaction_sphere, free_gas, sorbed_layer) and click **Add component**; **Remove last** removes the last one.
3. Enter the **Global background** and click **Analyse**.

Only the component scales and the background are fitted, so the fit is fast and unique. The report gives AICc and BIC, how much χ² rises when each component is removed, and warnings for weakly supported or duplicated components. Remove components that the data do not support.

### 15.12 Real-Space Porous-Media Analysis (Technical Details 29)

**Regularized Finite-Object p(r)** transforms the data into a pair-distance distribution for dilute finite objects.

| Setting | Meaning |
|---|---|
| Dmax (nm) | Largest dimension of the objects |
| Bins | Number of p(r) points (32 to 320) |
| Regularization | Blank chooses it automatically by generalised cross-validation |
| Positivity | Forces p(r) ≥ 0 |
| Scan Dmax: min, max, count | Repeats the transform over a range of Dmax and keeps the best |

Use **Scan Dmax**. A good p(r) falls smoothly to zero at Dmax; a Dmax much larger than the objects gives an unreliable Rg.

**Isotropic Two-Point Correlation** transforms the data into the correlation function γ(r).

| Setting | Meaning |
|---|---|
| Maximum r (nm), Bins (48 to 400) | Real-space range and resolution |
| Volume fraction (optional) | When given, the specific surface S/V is computed from the slope of γ(r) at r = 0 |

At least 24 data points are needed. Distances larger than about π/q_min are not reliable.

---

## 16. The Results page

The Results page plots any result against any sample property, for all analysed profiles at once. Three selectors sit in the toolbar:

1. **Source**: Two-phase Invariant, Three-phase Invariant or Scattering Models.
2. **Y**: the result to plot. The list depends on the source: phase fractions, saturations, invariants, background, Guinier radius, exponents, specific surface areas, pore volume, interfacial area density, mean and mode sizes, shape dimensions, number density, bulk density, fit statistics, and size- or q-dependent curves (distributions, cumulative fractions, fitted and processed intensity, residuals). For Pores and Particles fits, the classic outputs (Df, Ds, Dp, per-gram surface area and pore volume by pore class, dV/dlog D, dA/dlog D, f(r), error sensitivity) are also listed.
3. **X**: the property on the horizontal axis: Sample sequence, Pressure, Temperature, SLD phase 1, 2 or 3, Density phase 1, 2 or 3 (phase 3 only for Three-phase Invariant and Scattering Models), or, for curves, Equivalent-volume radius or diameter, or Q.

For example, to follow porosity through a pressure series, choose Source = Scattering Models, Y = Phase 2 volume fraction / porosity and X = Pressure. Points carry their uncertainty bars where available.

The Results page has its own drawing tools (lines, arrows, shapes, text and reference lines) for annotating the graph, and a zoom field (50 to 200 %). **Save data** writes the plotted X and Y values of every profile to a text file.

---

## 17. Working with graphs

### 17.1 The graph toolbar

The toolbar above the graphs has four groups:

1. **Fitted curves**, **Fitting-range labels** and **Legend**.
2. Reset, back, forward, pan, rectangle zoom, zoom in and zoom out.
3. **Axes** (labels, linear or log scales, limits), **Titles** and **Style**.
4. **Save data** and **Save figure**.

- **Fitted curves** shows or hides the Guinier, Porod and fractal fits separately. Hidden curves are also left out of the legend and of Save data.
- **Fitting-range labels** shows or hides the shaded fit ranges and sets their transparency.
- **Legend** turns the legend on or off and places it (Auto, Left top, Right top, Left bottom, Right bottom, Centre).
- **Style** has four pages (Text, Data & fits, Grid & canvas, Legend & labels) for fonts, colours, line and marker styles, grid, canvas and legend frame.

**Workspace → Reset graphics view** restores the default view.

### 17.2 Editing on the graph

Right-click a graph for **Copy**, **Cut**, **Paste**, **Duplicate** and **Delete**. Text copied from another program is pasted as an editable text box, and an image on the clipboard is pasted as a movable picture. With nothing selected, **Copy** copies the plotted data as text. These edits change only the picture, never the data or the results, and are saved with the project.

### 17.3 Saving

**Save figure** writes the graph as an image (PNG, SVG, PDF and other Matplotlib formats). **Save data** writes the data of the current page: Measured gives q, I, dI and dQ; Analysed gives the background-corrected and analysed intensities, the analysed uncertainty and the visible fits; Compare gives both. Fit values outside their fitted interval are written as NaN.

---

## 18. Exporting results

**Export results** in the Analysis tab writes, for every analysed profile:

- `<sample>_analysis.txt`, a readable report with the technique, intensity scale, contrast, settings, results with uncertainties, statistics, warnings and provenance;
- `<sample>_analysis.csv`, the same summary followed by the data columns, ready for a spreadsheet.

A batch summary with one row per profile is also written. Scattering Models exports add the fitted curve, size distributions, geometry, covariance and correlation matrices. Data that are not on an absolute scale are never labelled cm⁻¹ in these files.

---

## 19. Saving and opening projects

- **File → Save** (or **Save As…**) writes a `.matsas` project: all profiles, Properties, settings, completed analyses and fits, graph settings and annotations.
- After the first save, MATSAS saves the project automatically every minute.
- **File → Open…** restores everything, including completed fits, without re-analysing.
- **File → New** clears the workspace.

A project is a compressed archive of a JSON description and NumPy arrays (Technical Details 32). It contains no executable code, so it is safe to open projects from others.

---

## 20. The Help viewer

**Help → User manual** (F1) and **Help → Technical details** open this manual and the Technical Details in a formatted viewer with a contents tree, search (including tables), adjustable text size, tables and rendered equations. It works offline. The same files can be read on the MATSAS GitHub page.

---

## 21. Troubleshooting

| Problem | Likely cause | What to do |
|---|---|---|
| "Import failed" | Fewer than three rows with positive q, or text in the number columns | Check the file; remove units from the numbers; make sure q and I are the first two columns |
| Import refused for technique | The file header declares the other technique | Switch the technique bar, or correct the header |
| No volume fractions after Analyse | The profile is not marked as absolute | Set Scale to Absolute in Properties, click Apply and analyse again (Section 4.3) |
| Normalized invariant outside 0 to 0.25 | Wrong SLDs or units, wrong absolute scale, background too low, or a poor extrapolation | Check SLDs in 10⁻⁶ Å⁻², the calibration, the background range and the Guinier and Porod fits |
| Warning q_max·Rg > 1.3 | The Guinier range is too wide | Lower the Guinier Q max |
| Boundary mismatch above 20 % | An extrapolation does not meet the data | Adjust the Guinier or Porod range, or the background |
| Negative three-phase discriminant | Reference porosity, sample invariant and SLDs are inconsistent | Check the reference and the SLD₂ ≠ SLD₃ contrast |
| Distribution piled up at a size limit | The size range is too narrow | Widen R_v,min or R_v,max, or leave them blank |
| "Fewer than two repeat peaks" (layered) | The q range covers too few Bragg orders | Use a model with fewer parameters, fix the disorder, or measure a wider q range |
| P-T fit refused | A dataset has no P or T, or a Custom gas has no SLD | Fill P and T for every row; enter SLDs for a Custom gas |
| Equation of state out of range | Pressure outside 10⁻⁴ to 100 MPa | Enter the gas density or SLD directly in Properties |
| Fit very slow | Fine orientation grids or many datasets | Expected for prism, core-shell cylinder and stacks; do not lower the orientation order for final results |
| Merge refused | No q overlap, same instrument mode, or different P/T | Check the profiles and the mode selectors |

---

## 22. Units and conventions

| Quantity | Unit |
|---|---|
| q | Å⁻¹ (1 nm⁻¹ = 0.1 Å⁻¹) |
| I, dI, background | cm⁻¹ |
| dQ | Å⁻¹ |
| SLD | 10⁻⁶ Å⁻² (= 10¹⁰ cm⁻²) |
| Lengths in panels (radii, thicknesses, correlation lengths) | nm |
| Rg from the Guinier fit | Å |
| Mass density | g cm⁻³ |
| Pressure | MPa |
| Temperature | °C in Properties (K where a panel says so) |
| Specific surface area | m² g⁻¹ |
| Interfacial area density | m² cm⁻³ |
| Pore volume | cm³ g⁻¹ |
| Invariant | Å⁻⁴ |

Phase 1 is always the solid, matrix or layer; phase 2 the pore content, core or pore fluid; phase 3 the third phase. Uncertainties are one standard deviation; bands and intervals are 95 %.

---

## 23. Interpretation limits

- Volume fractions, porosity, number densities and absolute surface areas need verified absolute intensity.
- The invariant sees only the porosity that has contrast with the solid. Pores filled with a contrast-matched fluid, and features outside the measured q range that the extrapolations do not capture, are missed.
- Automatic fit ranges and default starting values are starting points, not proof of a physical regime.
- The q resolution is used as a weight, not to smear the models; data are not desmeared.
- Many models have parameters that trade off against each other over a limited q range. Read the warnings and the correlation matrix before interpreting a single parameter.
- Equation-of-state gas densities are approximations; use measured densities when accuracy matters.
- MATSAS supports conventional SANS and SAXS from reduced one-dimensional data. Anomalous SAXS near absorption edges is not supported.

For the scientific basis of the PDSP framework, cite Rezaeyan, Pipich and Busch (2021), *Journal of Applied Crystallography*, DOI 10.1107/S1600576721000674. Other models are cited in Technical Details 36.

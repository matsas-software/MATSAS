# MATSAS Polydisperse Form-Factor Model Inventory

## Naming policy

PDSP is reserved for spherical particles. Established non-spherical form factors use descriptive names and standard attribution.

## Selectable models

### Rezaeyan Analytical Polydisperse Sphere — RA-PDSP

Uniform-number-density analytical integration over explicit radius-bin edges. The production kernel analytically integrates `V(r)^2 P(q,r)` and divides by the corresponding bin volume moment so fitted bin amplitudes remain bin-integrated phase-2 volume fractions. A separate adaptive quadrature oracle is used only for verification.

### Polydisperse Sphere — PDSP

Legacy bin-centre spherical form factor retained for comparison and regression. Internal size coordinate: equivalent-volume radius; qualified presentation bases: equivalent-volume radius or equivalent-volume diameter. Production kernel evaluates the sphere form factor at the geometric bin centre.

### Polydisperse Spheroid

Randomly oriented oblate/prolate spheroid. Internal size coordinate: equivalent-volume radius; qualified presentation bases: equivalent-volume radius or equivalent-volume diameter. Primary ratio: `c/a`. Exact spheroid volume and oblate/prolate surface-area formulas are used.

### Polydisperse Cylinder

Randomly oriented closed right-circular cylinder. Internal size coordinate: equivalent-volume radius; qualified presentation bases: equivalent-volume radius or equivalent-volume diameter. Primary ratio: `L/(2R)`. The amplitude uses stable jinc and sinc functions.

### Polydisperse Triaxial Ellipsoid

Randomly oriented triaxial ellipsoid with ordered axes `a >= b >= c`. Internal size coordinate: equivalent-volume radius; qualified presentation bases: equivalent-volume radius or equivalent-volume diameter. Ratios: `b/a` and `c/a`. The orientation average is deterministic over two angles. Surface area uses the documented Knud Thomsen approximation.

### Polydisperse Rectangular Prism — Finite Shale Pore

Prior-art Path A model for a finite non-ellipsoidal pore. Side lengths are ordered and derived from equivalent-volume radius plus `b/a` and `c/a`. Volume and surface area are exact. The novelty audit explicitly rejects an eponymic claim.

## Shared distribution convention

`volume_fraction_bin` is the phase-2 volume fraction integrated over each explicit size bin. Number density is obtained by dividing each bin volume fraction by the particle volume. Number probability is then normalized across bins. The canonical physical coordinate is equivalent-volume radius. Users may display, fit-range-specify, graph, report, export, and persist either equivalent-volume radius or equivalent-volume diameter. Diameter is transformed exactly by `D_v = 2R_v`; differential densities use the Jacobian `d()/dD_v = 0.5 d()/dR_v`, while logarithmic distributions and integrated bin quantities remain invariant. Geometry-specific axes, lengths, widths, apertures, and diameters are retained separately.

## Shared fitting and uncertainty

All models use non-negative basis coefficients, smoothness regularization, Trust-region least squares, Nelder–Mead, or Bayesian MAP. Effective variance combines `dI` with the local model derivative multiplied by `dQ`. Covariance/posterior draws propagate intervals to fitted intensity, distributions, porosity, surface area, number density, and derived quantities.

## Scientific safeguard

One-dimensional SANS fits are not unique proof of pore morphology. Reports retain identifiability warnings and recommend comparison with 2D anisotropy and independent microscopy, adsorption, or tomography evidence.


## Joint size–shape fitting contract

All non-spherical models support Fixed, Sample-specific, and Globally fitted aspect-ratio modes. The production implementation uses deterministic multibasin profile-likelihood searches around the declared geometry branch, selected inner distribution optimizer, non-negative size coefficients, effective dI+dQ weighting, and a full joint Hessian. The covariance contains distribution–shape and, for global fits, cross-sample terms. Gaussian/Laplace draws propagate the covariance to ratio intervals, intensity envelopes, number/area/volume distributions, porosity, surface area, and geometry dimensions. Restricted-Q and competing-basin diagnostics prevent false precision.

## Core-Shell, Coatings, and Adsorbed Layers

- **Polydisperse Core-Shell Sphere** — concentric spherical core-shell amplitude; two bounded distribution modes; explicit core/shell/matrix SLDs; zero-shell and contrast-match reductions.
- **Polydisperse Core-Shell Spheroid** — random-orientation spheroidal core-shell amplitude with independent core axial ratio and polar/equatorial shell-thickness ratio.
- **Polydisperse Core-Shell Cylinder** — random-orientation cylinder with sleeve and end-cap shell; explicit core length/diameter ratio.

The porous-media interpretation may represent coatings, alteration rims, or adsorbed films, but it does not alter the scattering equations. Independent unrestricted size-thickness joint distributions remain outside the default qualified scope because of identifiability risk.

## Layered, Slit-Pore, and Clay Structures

- **Single Lamella** — randomly oriented infinite-sheet limit with deterministic thickness polydispersity.
- **Finite Lamellar / Slit-Pore Stack** — finite coherent stack with wall thickness, aperture, repeat spacing, count, and bounded disorder.
- **Paracrystalline Stack** — finite Gaussian-spacing paracrystal with accumulated spacing variance.
- **Caille-Type Fluctuating Stack** — finite Caille structure factor restricted to the qualified fluctuation domain.

A swelling-series mode shares wall thickness across datasets while fitting state-specific aperture/repeat spacing. Insufficient peak orders produce identifiability warnings.
## Conventional SANS/SAXS applicability

All 12 registered model families and all 33 registered models use the shared SAS mathematical core and are qualified for conventional SANS and conventional SAXS under matched contrast inputs. Probe-specific material contrast is supplied by the central contrast provider; model geometry, morphology, interaction and real-space kernels are not duplicated by technique. ASAXS is outside the current production scope.


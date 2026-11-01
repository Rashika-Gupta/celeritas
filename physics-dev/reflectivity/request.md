# Physics request: <short title>

<!-- Fill in what you know; leave the rest blank. The agent will ask about gaps. -->

## What I want (in my own words)
Would like to implement reflectivity when the refractive index is imaginary in the case of the dielectric-metal interface.

## Process and particles
- Process: optical physics
- Particles: optical photons
- Energy range: any energy range

## Reference
- Geant4 class(es) and version: G4OpboundaryProcess
- Physics constructor / list:
- Other references (paper, G4HepEm, Penelope, ...):

## In scope / out of scope
- In: reflectivity for dielectric-metal interfaces with imaginary refractive index
- Out: other types of interfaces, real refractive index cases

## Physical example
<!-- A concrete case with expected numbers and where the numbers come from. -->
- Setup (particle, energy, material): optical photon at normal incidence (cos(theta1)=1) on a dielectric(n=1, vacuum)-aluminum interface at ~550 nm (2.254 eV), with aluminum n=1.2, k=7.0 (typical visible-range literature value).
- Expected result: R = ((n-1)^2 + k^2) / ((n+1)^2 + k^2) = (0.2^2 + 7.0^2) / (2.2^2 + 7.0^2) = 49.04 / 53.84 ~= 0.9109. At normal incidence TE and TM reflectivity are equal, so this is a polarization-independent check.
- Source of expected result: standard normal-incidence Fresnel formula for a complex index (e.g. Fowles, *Introduction to Modern Optics*, consistent with the TE/TM formulas in G4OpBoundaryProcess::GetReflectivity()); n/k are representative literature values, not tied to a specific material database.

## Constraints
- Single precision needed? GPU from day one?
- Must match Geant4 sampling exactly, or statistically? Match the complex-Fresnel reflectivity formula exactly (deterministic calculation); the accept/reject sampling itself only needs to be statistically consistent with existing Celeritas conventions (BernoulliDistribution).

## Notes / code locations
<!-- Files or TODO(physics) comments you added. -->
should go somewhere in Fresnel Reflectivity and Dielectric interactor
---
<!-- Written by the agent after the interview; confirm or edit. -->
## Contract

Here is what I understand you want: implement physically-correct reflectivity at
dielectric-metal optical boundaries (`celeritas::optical::DielectricInterface::metal`
in [src/celeritas/optical/surface/model/DielectricInteractionData.hh](src/celeritas/optical/surface/model/DielectricInteractionData.hh))
by accounting for the metal's complex refractive index (real part n, imaginary
part/extinction coefficient k), replacing the current behavior where the
metal case reuses the same real-index `FresnelCalculator` as
dielectric-dielectric interfaces.

- **Process/particles**: optical photon transport, boundary (surface) physics only.
- **Energy range**: none (optical photon energies, same range as existing optical material grids).
- **Reference**: Geant4 `G4OpBoundaryProcess` (`DielectricMetal()`, `CalculateReflectivity()`,
  `GetReflectivity()`), specifically the single-shot (non-rough-facet-loop) complex-Fresnel
  reflectivity calculation with TE/TM polarization split.
- **Data model**: the metal's imaginary refractive index (k) is added as a new
  energy-dependent grid on the *bulk optical material* (paired with the existing
  real `refractive_index` grid in `celeritas::optical::MaterialData`), not as a
  per-surface override as Geant4 does. A material is "metal-like" if/when this
  k grid is populated.
- **Polarization**: full TE/TM split, matching the existing `FresnelCalculator`
  structure and Geant4's `GetReflectivity()`, rather than an unpolarized average.
- **In scope**: computing complex-Fresnel reflectivity for the dielectric-metal
  interface case in `DielectricInteractor`/`FresnelCalculator` (or a new
  calculator used only for metal interfaces), sampled once per interaction
  (no re-looping for ground/rough metal facets).
- **Out of scope**: dielectric-dielectric physics (unchanged), per-surface
  `REALRINDEX`/`IMAGINARYRINDEX` overrides, the rough-metal multi-bounce loop
  (`DielectricMetal()`'s `do`/`while` re-sampling for `ground`/`polishedXXX`
  finishes), LUT/DAVIS/dichroic/coated-surface models.
- **Success criterion**: a unit test reproduces the standard normal-incidence
  complex-Fresnel reflectivity formula `R = ((n-1)^2+k^2)/((n+1)^2+k^2)` for a
  representative metal (n=1.2, k=7.0, R~=0.9109), plus an oblique-incidence
  check against the TE/TM complex formulas from `G4OpBoundaryProcess::GetReflectivity()`.

## Open questions

Resolved (developer confirmed, following existing Celeritas conventions):
- **k data placement**: new `OpticalMaterialItems<NonuniformGridRecord> absorption_index`
  (or similarly named) grid added to `celeritas::optical::MaterialParamsData`
  ([src/celeritas/optical/MaterialData.hh:37](src/celeritas/optical/MaterialData.hh#L37)),
  paired with the existing `refractive_index` grid, since n and k are both
  intrinsic bulk-material properties in Celeritas's existing data model.
- **Metal flag**: `DielectricInterface::metal` stays an explicit per-surface flag
  on `inp::DielectricInteraction::is_metal`
  ([src/celeritas/inp/OpticalPhysics.hh:470](src/celeritas/inp/OpticalPhysics.hh#L470)),
  matching the current design where interface type is set explicitly rather than
  inferred from material properties. When a surface is flagged metal, the
  post-material's k-grid must be populated (validated at construction).
- **Physical example**: n=1.2, k=7.0, normal incidence, R~=0.9109 accepted as-is.

# Comparison: dielectric-metal reflectivity

## Candidates

- **Geant4** (`Geant4/geant4@master`, fetched from GitHub — no local checkout
  given; version should be confirmed against the developer's target release):
  `G4OpBoundaryProcess` in
  `source/processes/optical/{include,src}/G4OpBoundaryProcess.{hh,cc}`.
- **Closest existing Celeritas model**: `DielectricInteractionModel` /
  `DielectricInteractor` / `FresnelCalculator` in
  [src/celeritas/optical/surface/model](src/celeritas/optical/surface/model).
  This is already the template to extend — no new `SurfaceModel` is needed.

## Geant4: `G4OpBoundaryProcess`

| Aspect | Location | Notes |
|---|---|---|
| Interface dispatch | `PostStepDoIt`, `type == dielectric_metal` -> `DielectricMetal()` | Surface type set from `G4OpticalSurface::GetType()` |
| Reflectivity (metal) | `CalculateReflectivity()` + `GetReflectivity()` | Only called if surface has both `kREALRINDEX` and `kIMAGINARYRINDEX`; otherwise `fReflectivity` defaults to 1 (or `kREFLECTIVITY` constant) |
| n/k source | Surface's own `G4MaterialPropertiesTable` (`kREALRINDEX`/`kIMAGINARYRINDEX`), **not** the bulk material's `kRINDEX` | Surface-level override, independent of volume materials |
| Sampling loop | `DielectricMetal()` `do`/`while` | Re-enters `CalculateReflectivity()` on every bounce after the first (`n > 1`) for rough/ground finishes — **out of scope** per the confirmed contract |

Key excerpt (`GetReflectivity`, `source/processes/optical/src/G4OpBoundaryProcess.cc`):
```cpp
G4complex N1(fRindex1, 0.);
G4complex N2(realRindex, imaginaryRindex);
G4double sint = std::sin(incidentangle);
G4double cost = std::cos(incidentangle);
G4complex cosPhi = std::sqrt(1. - (sint*sint)*(N1*N1)/(N2*N2));

G4complex rTE = (N1*cost - N2*cosPhi) / (N1*cost + N2*cosPhi);
G4complex rTM = (N2*cost - N1*cosPhi) / (N2*cost + N1*cosPhi);

G4double E1_perp_sq = E1_perp*E1_perp, E1_parl_sq = E1_parl*E1_parl;
G4double E1_sq = E1_perp_sq + E1_parl_sq;
G4complex reflectivity_TE = (rTE*conj(rTE)) * E1_perp_sq / E1_sq;
G4complex reflectivity_TM = (rTM*conj(rTM)) * E1_parl_sq / E1_sq;
return real(reflectivity_TE + reflectivity_TM);
```
Notably `fRindex1` (the incident/pre material) stays **real** in all cases;
only the post-material (the metal) uses a complex index. `N1` *can* also be
overridden by the surface's own real/imaginary RINDEX if both are present
on `fMaterial1`'s MPT (rare case, ignored by this contract since Celeritas
only has one pre/post material per track step).

## Celeritas: `FresnelCalculator` / `DielectricInteractor`

| Aspect | Location |
|---|---|
| Reflectivity (all interfaces) | `FresnelCalculator::calc_reflectivity()` [FresnelCalculator.hh:187](src/celeritas/optical/surface/model/FresnelCalculator.hh#L187) |
| TE/TM split | `calc_reflectivity_te()`/`calc_reflectivity_tm()` [FresnelCalculator.hh:267-284](src/celeritas/optical/surface/model/FresnelCalculator.hh#L267-L284), real-valued, from Fowles eq. 2.54/2.55 |
| Metal dispatch | `DielectricInteractor::operator()` [DielectricInteractor.hh:150-161](src/celeritas/optical/surface/model/DielectricInteractor.hh#L150-L161): reflectivity sampled with the *same* real-index Fresnel calculator as dielectric-dielectric; if not reflected, `SurfaceInteraction::from_absorption()` |
| n source | Bulk `MaterialView::make_refractive_index_calculator()` [MaterialView.hh:128](src/celeritas/optical/MaterialView.hh#L128), real only |
| k source | **None currently** |

## Comparison table

| | Geant4 `G4OpBoundaryProcess` | Celeritas (current) | Celeritas (proposed) |
|---|---|---|---|
| Algorithm | Complex Fresnel (N2 complex) for metal, real Fresnel for dielectric | Real Fresnel for both metal and dielectric | Complex Fresnel for metal (new), real Fresnel unchanged for dielectric |
| n/k data | Surface-level MPT override | Material-level n only | Material-level n (existing) + new material-level k |
| Polarization | TE/TM split, complex coefficients | TE/TM split, real coefficients (reused for metal, incorrectly) | TE/TM split, complex coefficients for metal only |
| Rough-metal re-bounce | Yes (`do`/`while`, re-samples reflectivity each bounce) | No (single-shot `BernoulliDistribution`) | No (confirmed out of scope) |
| Refracted wave at metal | Energy deposited via absorption/efficiency | `SurfaceInteraction::from_absorption()` | Unchanged: absorption (only reflectivity calc changes) |
| GPU portability | N/A (CPU only) | Already on GPU (`CELER_FUNCTION`) | Needs a GPU-portable complex-number helper (no `std::complex` on device) |

**Known issue in current Celeritas code**: using the real-index
`FresnelCalculator` for `DielectricInterface::metal` silently computes the
wrong reflectivity for any surface backed by an absorptive (k != 0) material
— this is the bug motivating this request.

## Recommendation

Follow **Geant4's complex-Fresnel formula** (`GetReflectivity()`), but adapt
the data model to Celeritas's existing per-material convention (n and k both
live on the bulk optical material, confirmed in `request.md`) rather than
Geant4's per-surface MPT override. Implement with a GPU-compatible complex
scalar (two `real_type`s, manual complex arithmetic — no `std::complex`),
since `FresnelCalculator` and friends are `CELER_FUNCTION`.

What's lost by not following Geant4's surface-level override and rough-metal
re-bounce loop: surfaces can no longer give a metal a *different* complex
index than its bulk material property (not needed per the confirmed scope),
and reflectivity won't be re-sampled across multiple facet bounces within a
single step for rough/ground metal finishes (deferred; current Celeritas
metal handling is already single-shot, so this is consistent with existing
behavior, not a new regression).

## Licensing note

Implemented from the physics (standard complex-Fresnel formulas, e.g. Fowles
*Introduction to Modern Optics* and Geant4 Physics Reference Manual), citing
`G4OpBoundaryProcess::GetReflectivity()` in a `\note`, not copied verbatim.

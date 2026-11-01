# Breakdown: dielectric-metal complex-Fresnel reflectivity

Based on `request.md` (contract) and `comparison.md` (recommendation: follow
Geant4's complex-Fresnel TE/TM formula, Celeritas per-material data model).

## Pieces

| # | Piece | Path | New/Modified | Est. lines |
|---|---|---|---|---|
| 1 | Shared TE/TM polarization-axis geometry, extracted from `FresnelCalculator` so it isn't duplicated | [FresnelCalculator.hh](src/celeritas/optical/surface/model/FresnelCalculator.hh) | Modified (refactor) | ~30-50 |
| 2 | New complex-Fresnel calculator for dielectric-metal reflectivity (`n1` real, `n2 = n + ik` complex) | `src/celeritas/optical/surface/model/ComplexFresnelCalculator.hh` | New | ~120-150 |
| 3 | Unit tests for piece 2: normal-incidence and oblique-incidence checks (the confirmed physical example) | `test/celeritas/optical/ComplexFresnel.test.cc` (or extend `Fresnel.test.cc`) | New/modified | ~100-150 |
| 4 | Per-material imaginary-index (`imaginary_refractive_index`) data: `MaterialParamsData`, `MaterialParams::{Input,from_import,MaterialParams}`, `MaterialView` | [MaterialData.hh](src/celeritas/optical/MaterialData.hh), [MaterialParams.hh](src/celeritas/optical/MaterialParams.hh), [MaterialParams.cc](src/celeritas/optical/MaterialParams.cc), [MaterialView.hh](src/celeritas/optical/MaterialView.hh) | Modified | ~60-90 |
| 5 | Wire the complex calculator into `DielectricInteractor`/`DielectricInteractionModel` for `DielectricInterface::metal`, replacing the current real-`FresnelCalculator` reuse and `SurfaceInteraction::from_absorption()`-only reflectivity | [DielectricInteractor.hh](src/celeritas/optical/surface/model/DielectricInteractor.hh), [DielectricInteractionModel.{hh,cc}](src/celeritas/optical/surface/model/DielectricInteractionModel.hh) | Modified | ~40-60 |
| 6 | Geant4 import of the surface-level `IMAGINARYRINDEX` into the post-material's `imaginary_refractive_index` grid | [GeantSurfacePhysicsLoader.cc](src/celeritas/ext/detail/GeantSurfacePhysicsLoader.cc), [ImportOpticalMaterial.hh](src/celeritas/io/ImportOpticalMaterial.hh) | Modified | ~30-50 |
| 7 | Integration-level unit test: a surface with a metal material exercising `DielectricInteractor` end-to-end | existing `DielectricInteractionModel`/`DielectricInteractor` test, if any (none found; would be new) | New | ~80-120 |

Total (pieces 1-5, 7): roughly 350-450 lines. With piece 6: +30-50.

Note: Geant4 does **not** have a standard bulk-`G4Material` optical property
for a complex/imaginary refractive index — `kIMAGINARYRINDEX`/`kREALRINDEX` in
`G4OpBoundaryProcess` are read from the **surface's** `G4MaterialPropertiesTable`
only (confirmed in `comparison.md`, `GetReflectivity()`/`Initialise()`
excerpts). Since `imaginary_refractive_index` lives on the bulk optical
material (as agreed), piece 6 imports it by reading the surface-level
`IMAGINARYRINDEX` property and writing it into the post-material's grid the
first time that material is encountered, validating against mismatches on
subsequent surfaces referencing the same material (see Decisions below).

## Physical example -> test plan

From the confirmed `request.md` physical example:

- **Normal incidence** (confirms the calculator against a hand-derivable
  formula): `n1 = 1` (vacuum), `n2 = 1.2`, `k2 = 7.0`, `cos(theta_1) = 1`.
  Expected `R = ((n2-1)^2 + k2^2) / ((n2+1)^2 + k2^2) = 49.04 / 53.84
  ~= 0.910924...`. Tolerance: exact (`EXPECT_SOFT_EQ`, double precision,
  analytic formula vs. the general TE/TM calculator at `theta_1 = 0`, where
  TE and TM must agree).
- **Oblique incidence** (confirms the general TE/TM complex formula against
  Geant4's `GetReflectivity()` structure): same `n2`, `k2`, at a few angles,
  e.g. 30 deg and 60 deg, for both pure TE and pure TM incident polarization
  (mirroring the existing `Fresnel.test.cc` `CoordinateAxes`/`TE`/`TM`
  pattern). Expected values computed directly from the complex Fresnel
  formulas (`rTE`, `rTM` above) — I will compute and hardcode these as
  `PRINT_EXPECTED`-style reference values once the calculator exists, same
  convention as other Celeritas grid/table tests.
- **Sanity bounds**: `0 <= R <= 1` for a scan of angles 0-90 deg (`EXPECT_GE`/`LE`),
  and `k2 = 0` reduces to the existing real-valued `FresnelCalculator` result
  (cross-check against `FresnelCalculator::calc_reflectivity()` with the same
  `n1`, `n2`).

No new Geant4-run or external-data step needed: all reference values are
closed-form from the complex Fresnel equations, consistent with
`FresnelCalculator`'s own citation style (Fowles section 2.6).

## Decisions (confirmed by developer)

1. **Scope**: pieces 1-5 and 7 are in scope. Piece 6 (Geant4 import) is
   **included** (option 2): read the surface-level `kIMAGINARYRINDEX` in
   `GeantSurfacePhysicsLoader.cc` (alongside the existing `kREALRINDEX`/
   `DielectricInteraction::from_metal()` path,
   [GeantSurfacePhysicsLoader.cc:437-452](src/celeritas/ext/detail/GeantSurfacePhysicsLoader.cc#L437-L452)),
   and write it into the post-material's imaginary-index grid the first time
   that material is encountered. If a later surface supplies a different
   value for the same material, `CELER_VALIDATE` against the mismatch rather
   than silently overwriting.
2. **PR split**: everything in **one PR** (pieces 1-7). Nothing will be
   committed by the agent; the developer commits and opens the PR.
3. **Naming**: new class is `ComplexFresnelCalculator`; new per-material grid
   and `ImportOpticalProperty`/`inp::` field is `imaginary_refractive_index`
   (matches Geant4's `IMAGINARYRINDEX` naming), paired with the existing
   `refractive_index`.

Total estimated size: ~380-490 lines across one PR.

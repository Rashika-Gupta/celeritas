# Design: dielectric-metal complex-Fresnel reflectivity

Implements `plan.md`'s pieces 1-7 in a single PR. References `comparison.md`
for the Geant4 formula and `request.md` for the contract and physical example.

## Files to add or change

| Piece | File | Change |
|---|---|---|
| 1 | [FresnelCalculator.hh](src/celeritas/optical/surface/model/FresnelCalculator.hh) | Extract shared TE/TM geometry into a new private helper struct `FresnelGeometry` |
| 2 | `src/celeritas/optical/surface/model/ComplexFresnelCalculator.hh` | New class |
| 3 | `test/celeritas/optical/ComplexFresnel.test.cc` | New test file, mirrors `Fresnel.test.cc` harness |
| 4 | [MaterialData.hh](src/celeritas/optical/MaterialData.hh), [MaterialParams.hh](src/celeritas/optical/MaterialParams.hh)/[.cc](src/celeritas/optical/MaterialParams.cc), [MaterialView.hh](src/celeritas/optical/MaterialView.hh), [ImportOpticalMaterial.hh](src/celeritas/io/ImportOpticalMaterial.hh) | Add `imaginary_refractive_index` grid, paired with `refractive_index` |
| 5 | [DielectricInteractor.hh](src/celeritas/optical/surface/model/DielectricInteractor.hh), [DielectricInteractionModel.hh](src/celeritas/optical/surface/model/DielectricInteractionModel.hh)/[.cc](src/celeritas/optical/surface/model/DielectricInteractionModel.cc) | Branch reflectivity calc by `DielectricInterface` |
| 6 | [GeantSurfacePhysicsLoader.hh](src/celeritas/ext/detail/GeantSurfacePhysicsLoader.hh)/[.cc](src/celeritas/ext/detail/GeantSurfacePhysicsLoader.cc), [GeantSurfacePhysicsHelper.hh](src/celeritas/ext/detail/GeantSurfacePhysicsHelper.hh), [GeantPhysicsLoader.cc](src/celeritas/ext/detail/GeantPhysicsLoader.cc) | Import surface-level `IMAGINARYRINDEX` into the post-material's grid |
| 7 | `test/celeritas/optical/surface_model_DielectricInteractionModel.test.cc` (new, no existing test found) | Integration test |

## Piece 1: shared geometry (`FresnelGeometry`)

In [FresnelCalculator.hh](src/celeritas/optical/surface/model/FresnelCalculator.hh),
`cos_theta_`, `p_axis_` (returned by `te_axis()`), `tm_axis()`,
`inc_te_component()`, `inc_tm_component()` ([FresnelCalculator.hh:188-227](src/celeritas/optical/surface/model/FresnelCalculator.hh#L188-L227))
depend only on `direction_`, `polarization_`, `normal_` — not on
`relative_r_index_`/`cosine_ratio_` (Snell's law). Extract these into:

```cpp
class FresnelGeometry
{
  public:
    inline CELER_FUNCTION FresnelGeometry(Real3 const& direction,
                                          Real3 const& polarization,
                                          Real3 const& normal);

    CELER_FUNCTION real_type cos_theta() const { return cos_theta_; }
    CELER_FUNCTION Real3 const& te_axis() const { return p_axis_; }
    CELER_FUNCTION Real3 tm_axis(Real3 const& direction) const;
    CELER_FUNCTION real_type inc_te_component() const;
    CELER_FUNCTION real_type inc_tm_component() const;

  private:
    Real3 const& direction_;
    Real3 const& polarization_;
    Real3 const& normal_;
    real_type cos_theta_;
    Real3 p_axis_;
};
```

`FresnelCalculator` holds a `FresnelGeometry geom_` member and delegates to it
(removing the duplicated private members/methods it replaces); its public API
and behavior are unchanged. `ComplexFresnelCalculator` (piece 2) constructs
its own `FresnelGeometry` the same way. No behavior change for existing
dielectric-dielectric tests.

## Piece 2: `ComplexFresnelCalculator`

New file, same directory/namespace as `FresnelCalculator`. Models the
post-material as `n2_complex = n2 + i*k2` (`k2 >= 0`), pre-material as real
`n1` (dielectric side only — a metal-metal interface is out of scope per
`request.md`).

```cpp
class ComplexFresnelCalculator
{
  public:
    explicit inline CELER_FUNCTION ComplexFresnelCalculator(
        Real3 const& direction,
        Real3 const& polarization,
        Real3 const& normal,
        real_type n1,
        real_type n2,
        real_type k2);

    explicit inline CELER_FUNCTION ComplexFresnelCalculator(
        Real3 const& inc_direction,
        ParticleTrackView const& photon,
        Real3 const& normal,
        MaterialView const& pre_material,
        MaterialView const& post_material);

    // Total reflectivity, weighted by incident TE/TM polarization fractions
    inline CELER_FUNCTION real_type calc_reflectivity() const;

  private:
    inline CELER_FUNCTION real_type calc_reflectivity_te() const;
    inline CELER_FUNCTION real_type calc_reflectivity_tm() const;

    FresnelGeometry geom_;
    real_type n1_;
    real_type n2_;
    real_type k2_;
};
```

Algorithm (complex Fresnel, matching `comparison.md`'s cited
`G4OpBoundaryProcess::CalculateReflectivity()`/`GetReflectivity()`):

```
cos_i   = geom_.cos_theta()                      // real
sin2_i  = 1 - cos_i^2
n2c     = complex(n2_, k2_)
n2c_sq  = n2c * n2c                               // complex
// Complex "cos_t" term under the radical, principal branch (Re >= 0)
radicand = n2c_sq - n1_^2 * sin2_i                // complex
cos_t    = complex_sqrt(radicand)                 // CELER_FUNCTION helper

r_te = (n1_ * cos_i - cos_t) / (n1_ * cos_i + cos_t)
r_tm = (n2c_sq * cos_i - n1_ * cos_t) / (n2c_sq * cos_i + n1_ * cos_t)

R_te = |r_te|^2
R_tm = |r_tm|^2

R = (te_comp_sq * R_te + tm_comp_sq * R_tm) / (te_comp_sq + tm_comp_sq)
    // same weighting as FresnelCalculator::calc_reflectivity()
```

Complex arithmetic (`+`, `-`, `*`, `/`, `complex_sqrt`, `norm`/`abs2`) is
implemented as small free `CELER_FUNCTION`s operating on a local
`struct Complex { real_type re, im; }` (or a pair of `real_type`s) — no
`std::complex` (not device-usable, confirmed: no complex helper exists under
`src/corecel/`). `complex_sqrt` uses the standard principal-branch formula
(`sqrt(z) = sqrt((|z|+Re z)/2) + i*sign(Im z)*sqrt((|z|-Re z)/2)`), which is
well-defined for all finite `z` including the real axis (`k2 = 0` case) — this
is the `k2 = 0` cross-check against `FresnelCalculator`.

`is_total_internal_reflection()` does not apply (absorptive `n2c` always
yields `Re(cos_t) > 0`, so this calculator has no TIR branch); `R` from the
above is always in `[0, 1]` by construction (`CELER_ENSURE`).

## Piece 3: unit tests

`test/celeritas/optical/ComplexFresnel.test.cc`, mirroring `Fresnel.test.cc`'s
`CoordinateAxes`/`TE`/`TM` `LinearPolarization` pattern (raw constructor, no
`MaterialView`/import pipeline). Test plan (from `plan.md`, unchanged):
- Normal incidence: `n1=1`, `n2=1.2`, `k2=7.0` -> `R = ((n2-1)^2+k2^2) /
  ((n2+1)^2+k2^2) ~= 0.910924` (`EXPECT_SOFT_EQ`, TE == TM at `cos_i = 1`).
- Oblique incidence (30deg, 60deg), pure TE and pure TM incident
  polarization: closed-form complex-Fresnel reference values, hand-computed
  and hardcoded (`PRINT_EXPECTED` convention).
- Sanity: `0 <= R <= 1` for a scan over incidence angle.
- `k2 = 0` cross-check: `ComplexFresnelCalculator::calc_reflectivity()` ==
  `FresnelCalculator::calc_reflectivity()` for matching `n1`, `n2`
  (`EXPECT_SOFT_EQ`, same angles/polarizations).

## Piece 4: per-material `imaginary_refractive_index`

Paired with `refractive_index` at every layer:
- `ImportOpticalMaterial.hh`: add `inp::Grid imaginary_refractive_index;` to
  `ImportOpticalProperty`, alongside the existing `refractive_index` field.
- `MaterialData.hh`: add
  `OpticalMaterialItems<NonuniformGridRecord> imaginary_refractive_index;` to
  `MaterialParamsData`, next to `refractive_index`/`group_velocity`; include
  in `operator bool()`/`operator=` consistently (mirrors existing pattern).
- `MaterialParams.cc`: in the constructor loop that builds `refractive_index`
  via `NonuniformGridInserter`, build `imaginary_refractive_index` the same
  way; when a material has no `ImportOpticalProperty::imaginary_refractive_index`
  (non-metal-capable material), insert an empty grid via the existing no-arg
  `NonuniformGridInserter::operator()()` (same pattern as optional grids
  elsewhere in this file). No monotonicity validation (only `refractive_index`
  needs that; absorption index has no such physical constraint).
- `MaterialView.hh`: add `has_imaginary_refractive_index()` and
  `make_imaginary_refractive_index_calculator()`, mirroring
  `make_refractive_index_calculator()`.

## Piece 5: wire into `DielectricInteractor`

In [DielectricInteractor.hh](src/celeritas/optical/surface/model/DielectricInteractor.hh)
(`operator()`, [DielectricInteractor.hh:150-158](src/celeritas/optical/surface/model/DielectricInteractor.hh#L150-L158)):

- Replace the single `fresnel_` (`FresnelCalculator`) member with one built
  conditionally on `dielectric_interface_`: for `DielectricInterface::metal`,
  build a `ComplexFresnelCalculator` from `pre_material`, `post_material`
  (reading `n2`/`k2` off `post_material`'s new accessors); for
  `DielectricInterface::dielectric`, keep the existing `FresnelCalculator`.
  Since the two calculators have different types, store this as a
  `Variant<FresnelCalculator, ComplexFresnelCalculator>` (or an inline
  `if (dielectric_interface_ == metal) { ... } else { ... }` dispatch in
  `operator()` calling a small local `calc_reflectivity()` helper) — exact
  mechanism to be finalized against existing Celeritas `Variant`/visitor
  conventions during implementation, since `FresnelCalculator` currently
  always builds in the constructor's member-initializer list
  ([DielectricInteractor.hh:122-128](src/celeritas/optical/surface/model/DielectricInteractor.hh#L122-L128)).
- The metal refracted branch
  ([DielectricInteractor.hh:155-157](src/celeritas/optical/surface/model/DielectricInteractor.hh#L155-L157))
  keeps calling `SurfaceInteraction::from_absorption()` — only the
  reflectivity used to sample reflect-vs-refract changes, not the refract
  outcome (still out of scope per `request.md`: rough-metal re-bounce).
- `DielectricInteractionModel`/`DielectricInteractionData` need no structural
  change (the `DielectricInterface` enum and per-surface
  `DielectricInteraction::from_metal()` wiring already exist); only the
  interactor-side calculator selection changes.

## Piece 6: Geant4 import of `imaginary_refractive_index`

Geant4 only exposes `kIMAGINARYRINDEX` as a **surface** property (confirmed:
no bulk-`G4Material` equivalent). Import path:

- [GeantSurfacePhysicsLoader.cc:437-452](src/celeritas/ext/detail/GeantSurfacePhysicsLoader.cc#L437-L452)
  (`insert_interaction`, `dielectric_metal` case) is where `from_metal()` is
  currently built. Add a call to read `IMAGINARYRINDEX` via
  `helper.get_property(...)` (same pattern as `insert_reflectivity`,
  [GeantSurfacePhysicsLoader.cc:390-422](src/celeritas/ext/detail/GeantSurfacePhysicsLoader.cc#L390-L422)).
- Resolving *which* `ImportOpticalMaterial` (i.e. which `OptMatId`) to write
  into requires the post-side material of the surface. This is not currently
  threaded into `GeantSurfacePhysicsLoader`.

  **Resolved**: added `GeantSurfacePhysicsHelper::post_material_id()`, which
  resolves the exit-side `G4Material` from the surface's underlying
  `G4LogicalSurface` (`GetVolume2()`'s material for a
  `G4LogicalBorderSurface`; the attached logical volume's own material for a
  `G4LogicalSkinSurface`, matching Geant4's `G4OpBoundaryProcess::Material2`
  convention), then maps it to an `OptMatId` via
  `GeantGeoParams::geo_optical_id_map()` (mirroring
  `GeantGeoParams.cc`'s `make_inp_surfaces`). `GeantSurfacePhysicsLoader`'s
  new `insert_imaginary_refractive_index()` calls this from the
  `dielectric_metal` case of `insert_interaction()`.

- On first encountering a given `OptMatId`, write the imported
  `IMAGINARYRINDEX` grid into `materials_[opt_id].properties
  .imaginary_refractive_index`. On a subsequent surface referencing the same
  material with a **different** grid, `CELER_VALIDATE` and fail loudly rather
  than silently overwrite (per the confirmed decision in `plan.md`).
- `ImportOpticalMaterial.hh` needs no change beyond piece 4's new field.

## Device considerations

- All new code is `CELER_FUNCTION` (host+device); `ComplexFresnelCalculator`
  and its complex-arithmetic helpers use only `real_type` pairs, matching
  `CELERITAS_REAL_TYPE=double` on this checkout.
- `complex_sqrt` must avoid branch divergence issues beyond what
  `FresnelCalculator` already has (one `sign(Im z)` branch, same cost class as
  the existing `sin_phi >= 1` TIR branch in `FresnelCalculator`'s
  constructor).
- No new per-track state; `imaginary_refractive_index` is a `Params`-side
  `NonuniformGridRecord`, same storage/access pattern as `refractive_index`
  (no state growth per track slot).
- Single-precision risk: `complex_sqrt`'s `sqrt((|z|-Re z)/2)` can lose
  precision for `Im z` near zero and `Re z > 0` (cancellation); not a concern
  at `double` (`CELERITAS_REAL_TYPE=double` here), but worth a `\note` since
  Celeritas also supports `float`.

## Test plan

See piece 3 above for `ComplexFresnelCalculator` unit tests, and `plan.md`'s
piece 7 for the integration-level `DielectricInteractor`/
`DielectricInteractionModel` test (metal surface, same physical example,
checked at the `SurfaceInteraction` level via sampled reflect/absorb
statistics with a fixed RNG seed, `1/sqrt(N)` tolerance).

## Deviations

**Piece 5 dispatch mechanism**: confirmed via `grep_search` that no `Variant`
class/utility exists anywhere under `src/corecel/`, so the proposed
`Variant<FresnelCalculator, ComplexFresnelCalculator>` member storage is
unavailable. Implemented instead as: keep `fresnel_` (`FresnelCalculator`) as
an unconditionally-built member (used for the dielectric branch's
reflectivity and refraction), and store `pre_material_`/`post_material_`
references as new members; in `operator()`, for `DielectricInterface::metal`,
construct a local stack `ComplexFresnelCalculator` from those references and
use its `calc_reflectivity()` instead of `fresnel_`'s. No dual-type storage
is needed since `ComplexFresnelCalculator` is only ever constructed
on-the-fly inside the metal branch.

Piece 6's post-material resolution mechanism is resolved above (piece 6
section): `GeantSurfacePhysicsHelper::post_material_id()`.

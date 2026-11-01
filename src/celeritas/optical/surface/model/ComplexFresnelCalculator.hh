//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/surface/model/ComplexFresnelCalculator.hh
//---------------------------------------------------------------------------//
#pragma once

#include "corecel/Macros.hh"
#include "celeritas/optical/MaterialView.hh"
#include "celeritas/optical/ParticleTrackView.hh"
#include "celeritas/optical/Types.hh"

#include "FresnelGeometry.hh"

namespace celeritas
{
namespace optical
{
//---------------------------------------------------------------------------//
/*!
 * Calculate reflectivity at a dielectric-metal interface.
 *
 * The incident (pre) material has a real refractive index \c n1 ; the
 * absorptive (post, metal) material has a complex refractive index
 * \c n2 + i*k2 . Reflectivity is calculated from the complex Fresnel
 * equations for the TE and TM polarizations, following the same TE/TM
 * decomposition as \c FresnelCalculator (see \c FresnelGeometry), weighted
 * by the incident polarization's TE/TM fractions.
 *
 * \note Metal interfaces are always reflect-or-absorb: this calculator does
 * not provide a refracted direction, unlike \c FresnelCalculator.
 */
class ComplexFresnelCalculator
{
  public:
    //! Minimal host+device complex number, since \c std::complex cannot be
    //! used on device
    struct Complex
    {
        real_type re{0};
        real_type im{0};
    };

  public:
    // Construct from initial state
    explicit inline CELER_FUNCTION ComplexFresnelCalculator(
        Real3 const& direction,
        Real3 const& polarization,
        Real3 const& normal,
        real_type n1,
        real_type n2,
        real_type k2);

    // Construct from track views
    explicit inline CELER_FUNCTION ComplexFresnelCalculator(
        Real3 const& inc_direction,
        ParticleTrackView const& photon,
        Real3 const& normal,
        MaterialView const& pre_material,
        MaterialView const& post_material);

    // Calculate total reflectivity
    inline CELER_FUNCTION real_type calc_reflectivity() const;

  private:
    // Calculate reflectivity coefficients
    inline CELER_FUNCTION real_type calc_reflectivity_te(Complex cos_t) const;
    inline CELER_FUNCTION real_type calc_reflectivity_tm(Complex cos_t) const;

    FresnelGeometry geom_;
    real_type n1_;
    real_type n2_;
    real_type k2_;
};

//---------------------------------------------------------------------------//
// FREE FUNCTIONS
//---------------------------------------------------------------------------//
// Minimal complex arithmetic (host+device, no std::complex)

inline CELER_FUNCTION auto operator+(ComplexFresnelCalculator::Complex a,
                                     ComplexFresnelCalculator::Complex b)
    -> ComplexFresnelCalculator::Complex
{
    return {a.re + b.re, a.im + b.im};
}

inline CELER_FUNCTION auto operator-(ComplexFresnelCalculator::Complex a,
                                     ComplexFresnelCalculator::Complex b)
    -> ComplexFresnelCalculator::Complex
{
    return {a.re - b.re, a.im - b.im};
}

inline CELER_FUNCTION auto operator*(ComplexFresnelCalculator::Complex a,
                                     ComplexFresnelCalculator::Complex b)
    -> ComplexFresnelCalculator::Complex
{
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}

inline CELER_FUNCTION auto operator*(real_type a,
                                     ComplexFresnelCalculator::Complex b)
    -> ComplexFresnelCalculator::Complex
{
    return {a * b.re, a * b.im};
}

inline CELER_FUNCTION auto operator/(ComplexFresnelCalculator::Complex a,
                                     ComplexFresnelCalculator::Complex b)
    -> ComplexFresnelCalculator::Complex
{
    real_type denom = ipow<2>(b.re) + ipow<2>(b.im);
    return {(a.re * b.re + a.im * b.im) / denom,
            (a.im * b.re - a.re * b.im) / denom};
}

//! Squared magnitude of a complex number
inline CELER_FUNCTION real_type norm(ComplexFresnelCalculator::Complex z)
{
    return ipow<2>(z.re) + ipow<2>(z.im);
}

//! Principal branch complex square root (\c Re result >= 0)
inline CELER_FUNCTION auto complex_sqrt(ComplexFresnelCalculator::Complex z)
    -> ComplexFresnelCalculator::Complex
{
    real_type mag = sqrt(ipow<2>(z.re) + ipow<2>(z.im));
    real_type re = sqrt(max<real_type>(0, (mag + z.re) / 2));
    real_type im = sqrt(max<real_type>(0, (mag - z.re) / 2));
    return {re, z.im < 0 ? -im : im};
}

//---------------------------------------------------------------------------//
// INLINE DEFINITIONS
//---------------------------------------------------------------------------//
/*!
 * Construct calculator from initial photon and surface physics data.
 */
CELER_FUNCTION ComplexFresnelCalculator::ComplexFresnelCalculator(
    Real3 const& direction,
    Real3 const& polarization,
    Real3 const& normal,
    real_type n1,
    real_type n2,
    real_type k2)
    : geom_(direction, polarization, normal), n1_(n1), n2_(n2), k2_(k2)
{
    CELER_EXPECT(n1 > 0);
    CELER_EXPECT(n2 > 0);
    CELER_EXPECT(k2 >= 0);
}

//---------------------------------------------------------------------------//
/*!
 * Construct from track views.
 */
CELER_FUNCTION ComplexFresnelCalculator::ComplexFresnelCalculator(
    Real3 const& inc_direction,
    ParticleTrackView const& photon,
    Real3 const& normal,
    MaterialView const& pre_material,
    MaterialView const& post_material)
    : ComplexFresnelCalculator(
          inc_direction,
          photon.polarization(),
          normal,
          pre_material.make_refractive_index_calculator()(
              value_as<units::MevEnergy>(photon.energy())),
          post_material.make_refractive_index_calculator()(
              value_as<units::MevEnergy>(photon.energy())),
          post_material.has_imaginary_refractive_index()
              ? post_material.make_imaginary_refractive_index_calculator()(
                    value_as<units::MevEnergy>(photon.energy()))
              : real_type{0})
{
}

//---------------------------------------------------------------------------//
/*!
 * Calculate total reflectivity for the incident photon.
 */
CELER_FUNCTION real_type ComplexFresnelCalculator::calc_reflectivity() const
{
    real_type cos_i = geom_.cos_theta();
    real_type sin2_i = 1 - ipow<2>(cos_i);

    Complex n2c{n2_, k2_};
    Complex n2c_sq = n2c * n2c;
    Complex radicand = n2c_sq - Complex{ipow<2>(n1_) * sin2_i, 0};
    Complex cos_t = complex_sqrt(radicand);

    real_type te_comp_sq = ipow<2>(geom_.inc_te_component());
    real_type tm_comp_sq = ipow<2>(geom_.inc_tm_component());
    real_type total_reflectivity
        = (te_comp_sq * this->calc_reflectivity_te(cos_t)
           + tm_comp_sq * this->calc_reflectivity_tm(cos_t))
          / (te_comp_sq + tm_comp_sq);

    CELER_ENSURE(0 <= total_reflectivity && total_reflectivity <= 1);

    return total_reflectivity;
}

//---------------------------------------------------------------------------//
/*!
 * Calculate reflectivity coefficient of the TE component.
 */
CELER_FUNCTION real_type ComplexFresnelCalculator::calc_reflectivity_te(
    Complex cos_t) const
{
    Complex n1_cos_i{n1_ * geom_.cos_theta(), 0};
    Complex r_te = (n1_cos_i - cos_t) / (n1_cos_i + cos_t);
    return norm(r_te);
}

//---------------------------------------------------------------------------//
/*!
 * Calculate reflectivity coefficient of the TM component.
 */
CELER_FUNCTION real_type ComplexFresnelCalculator::calc_reflectivity_tm(
    Complex cos_t) const
{
    Complex n2c_sq{ipow<2>(n2_) - ipow<2>(k2_), 2 * n2_ * k2_};
    Complex n1_cos_t = real_type{n1_} * cos_t;
    Complex n2c_sq_cos_i = n2c_sq * Complex{geom_.cos_theta(), 0};
    Complex r_tm = (n2c_sq_cos_i - n1_cos_t) / (n2c_sq_cos_i + n1_cos_t);
    return norm(r_tm);
}

//---------------------------------------------------------------------------//
}  // namespace optical
}  // namespace celeritas

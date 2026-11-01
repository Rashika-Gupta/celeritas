//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/surface/model/FresnelGeometry.hh
//---------------------------------------------------------------------------//
#pragma once

#include "corecel/Macros.hh"
#include "corecel/Types.hh"
#include "celeritas/optical/surface/SurfacePhysicsUtils.hh"

namespace celeritas
{
namespace optical
{
//---------------------------------------------------------------------------//
/*!
 * Shared TE/TM polarization-axis geometry for Fresnel-equation calculators.
 *
 * Incident waves are decomposed into transverse-electric (TE) and
 * transverse-magnetic (TM) polarizations. The interaction plane is defined as
 * the span of the photon direction and the surface normal. The TE (TM)
 * polarization has the electric (magnetic) field polarization transverse to
 * the interaction plane. If the direction is parallel to the surface normal,
 * then the interaction plane is degenerate and the incident photon is
 * defined to be entirely in the TE polarization.
 *
 * This geometry does not depend on the relative refractive index, so it is
 * shared by \c FresnelCalculator (real refractive index) and \c
 * ComplexFresnelCalculator (complex, absorptive refractive index).
 */
class FresnelGeometry
{
  public:
    // Construct from incident direction, polarization, and surface normal
    inline CELER_FUNCTION FresnelGeometry(Real3 const& direction,
                                          Real3 const& polarization,
                                          Real3 const& normal);

    //! Cosine of the angle of incidence relative to the normal
    CELER_FUNCTION real_type cos_theta() const { return cos_theta_; }

    // Polarization axes
    inline CELER_FUNCTION Real3 const& te_axis() const;
    inline CELER_FUNCTION Real3 tm_axis(Real3 const& direction) const;

    // Incident photon polarization components
    inline CELER_FUNCTION real_type inc_te_component() const;
    inline CELER_FUNCTION real_type inc_tm_component() const;

  private:
    Real3 const& direction_;
    Real3 const& polarization_;
    Real3 const& normal_;

    real_type cos_theta_;
    Real3 p_axis_;
};

//---------------------------------------------------------------------------//
// INLINE DEFINITIONS
//---------------------------------------------------------------------------//
/*!
 * Construct from incident direction, polarization, and surface normal.
 */
CELER_FUNCTION FresnelGeometry::FresnelGeometry(
    Real3 const& direction, Real3 const& polarization, Real3 const& normal)
    : direction_(direction), polarization_(polarization), normal_(normal)
{
    CELER_EXPECT(is_soft_unit_vector(direction_));
    CELER_EXPECT(is_soft_unit_vector(polarization_));
    CELER_EXPECT(is_soft_unit_vector(normal_));
    CELER_EXPECT(is_entering_surface(direction_, normal));

    // Sometimes dot product of normalized parallel vectors is the next
    // representation after 1. Round down to exactly 1 to avoid errors.
    using namespace celeritas::literals;
    CELER_EXPECT(-dot_product(direction_, normal_) <= std::nextafter(1_r, 2_r));
    cos_theta_ = min(-dot_product(direction_, normal_), 1_r);

    Real3 s_axis = make_orthogonal(direction_, normal);
    s_axis = soft_zero(norm(s_axis)) ? cross_product(polarization_, normal)
                                     : make_unit_vector(s_axis);
    p_axis_ = cross_product(normal_, s_axis);
}

//---------------------------------------------------------------------------//
/*!
 * Get the polarization vector for the TE component.
 */
CELER_FUNCTION Real3 const& FresnelGeometry::te_axis() const
{
    return p_axis_;
}

//---------------------------------------------------------------------------//
/*!
 * Get the polarization vector for the TM component based on the given
 * direction.
 */
CELER_FUNCTION Real3 FresnelGeometry::tm_axis(Real3 const& direction) const
{
    return cross_product(this->te_axis(), direction);
}

//---------------------------------------------------------------------------//
/*!
 * Get the incident photon TE polarization component.
 */
CELER_FUNCTION real_type FresnelGeometry::inc_te_component() const
{
    return dot_product(polarization_, this->te_axis());
}

//---------------------------------------------------------------------------//
/*!
 * Get the incident photon TM polarization component.
 */
CELER_FUNCTION real_type FresnelGeometry::inc_tm_component() const
{
    return dot_product(polarization_, this->tm_axis(direction_));
}

//---------------------------------------------------------------------------//
}  // namespace optical
}  // namespace celeritas

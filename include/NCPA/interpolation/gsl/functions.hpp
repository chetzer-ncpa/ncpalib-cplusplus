/**
 * @file NCPA/interpolation/gsl/functions.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Conversion helpers between `interpolator_type_t` and GSL's
 *        `gsl_interp_type`.
 *
 * Provides bidirectional mapping functions `interpolator_type()` and
 * `gsl_interpolator_type()` in `NCPA::interpolation::GSL` when
 * `NCPA_ENABLE_GSL` is enabled.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation/gsl/functions.hpp"
 *
 * #if NCPA_ENABLE_GSL
 * using namespace NCPA::interpolation;
 * const gsl_interp_type *gtype =
 *     GSL::gsl_interpolator_type( interpolator_type_t::GSL_CUBIC );
 * interpolator_type_t itype = GSL::interpolator_type( gtype );
 * #endif
 * @endcode
 */
#pragma once

#include "NCPA/extern.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/gsl/declarations.hpp"

#if NCPA_ENABLE_GSL
#  include "gsl/gsl_spline.h"

#  include <string>

namespace NCPA {
    namespace interpolation {
        namespace GSL {
            /**
             * @brief Convert a GSL `gsl_interp_type` descriptor pointer to an
             *        NCPA `interpolator_type_t` value.
             * @param gsl_type Pointer to a GSL interpolation type descriptor
             *        (e.g., `gsl_interp_cspline`).
             * @return Corresponding `interpolator_type_t` enumerator.
             * @throws UnsupportedInterpolator if @p gsl_type is null or
             *         unrecognized.
             */
            inline interpolator_type_t interpolator_type(
                const gsl_interp_type *gsl_type ) {
                if (gsl_type == nullptr) {
                    throw UnsupportedInterpolator(
                        "Null GSL interpolator type" );
                }
                std::string gslname = gsl_type->name;
                if (gslname == "linear") {
                    return interpolator_type_t::GSL_LINEAR;
                } else if (gslname == "cspline") {
                    return interpolator_type_t::GSL_CUBIC;
                } else if (gslname == "akima") {
                    return interpolator_type_t::GSL_AKIMA;
                } else if (gslname == "akima-periodic") {
                    return interpolator_type_t::GSL_AKIMA_PERIODIC;
                } else if (gslname == "polynomial") {
                    return interpolator_type_t::GSL_POLYNOMIAL;
                } else if (gslname == "cspline-periodic") {
                    return interpolator_type_t::GSL_CUBIC_PERIODIC;
#  if NCPA_ENABLE_GSL_STEFFEN
                } else if (gslname == "steffen") {
                    return interpolator_type_t::GSL_STEFFEN;
#  endif
                } else {
                    throw UnsupportedInterpolator(
                        "Unrecognized GSL interpolator" );
                }
            }

            /**
             * @brief Convert an NCPA `interpolator_type_t` value to the
             *        corresponding GSL `gsl_interp_type` pointer.
             * @param inttype GSL-backed `interpolator_type_t` enumerator.
             * @return Pointer to the matching `gsl_interp_type` descriptor.
             * @throws UnsupportedInterpolator if @p inttype does not
             *         correspond to a supported GSL spline type.
             */
            inline const gsl_interp_type *gsl_interpolator_type(
                interpolator_type_t inttype ) {
                switch (inttype) {
                    case interpolator_type_t::GSL_LINEAR:
                        return gsl_interp_linear;
                    case interpolator_type_t::GSL_CUBIC:
                        return gsl_interp_cspline;
                    case interpolator_type_t::GSL_AKIMA:
                        return gsl_interp_akima;
                    case interpolator_type_t::GSL_AKIMA_PERIODIC:
                        return gsl_interp_akima_periodic;
                    case interpolator_type_t::GSL_POLYNOMIAL:
                        return gsl_interp_polynomial;
                    case interpolator_type_t::GSL_CUBIC_PERIODIC:
                        return gsl_interp_cspline_periodic;
#  if NCPA_ENABLE_GSL_STEFFEN
                    case interpolator_type_t::GSL_STEFFEN:
                        return gsl_interp_steffen;
#  endif
                    default:
                        throw UnsupportedInterpolator(
                            "Unrecognized GSL interpolator" );
                }
            }
        }  // namespace GSL
    }  // namespace interpolation
}  // namespace NCPA
#endif

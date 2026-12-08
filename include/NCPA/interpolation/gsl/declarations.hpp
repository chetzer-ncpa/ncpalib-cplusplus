/**
 * @file NCPA/interpolation/gsl/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Forward declarations for the GSL interpolation backend.
 *
 * Forward-declares `NCPA::interpolation::GSL::GSLSpline` when
 * `NCPA_ENABLE_GSL` is enabled.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation/gsl/declarations.hpp"
 * #include <memory>
 *
 * #if NCPA_ENABLE_GSL
 * std::unique_ptr<NCPA::interpolation::GSL::GSLSpline<double>> ptr;
 * #endif
 * @endcode
 */
#pragma once

#include "NCPA/extern.hpp"
#include "NCPA/interpolation/exceptions.hpp"

#if NCPA_ENABLE_GSL
#  include "gsl/gsl_spline.h"

namespace NCPA {
    namespace interpolation {
        namespace GSL {
            /**
             * @brief 1-D spline engine backed by GNU Scientific Library (GSL).
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class GSLSpline;
        }  // namespace GSL
    }  // namespace interpolation
}  // namespace NCPA
#endif

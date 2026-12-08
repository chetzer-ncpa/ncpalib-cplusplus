/**
 * @file NCPA/interpolation/gsl.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Umbrella header for the GNU Scientific Library (GSL) interpolation
 *        backend.
 *
 * Includes forward declarations, type conversion helpers, and the RAII
 * `GSLSpline` 1-D interpolation engine when `NCPA_ENABLE_GSL` is enabled.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 * #include <vector>
 *
 * using namespace NCPA::interpolation;
 *
 * #if NCPA_ENABLE_GSL
 * Interpolator<double> interp( interpolator_type_t::GSL_CUBIC );
 * interp.fill( std::vector<double>{ 0.0, 1.0, 2.0, 3.0 },
 *              std::vector<double>{ 0.0, 1.0, 4.0, 9.0 } );
 * interp.ready();
 * double val = interp.eval_f( 1.5 );
 * #endif
 * @endcode
 */

/**
 * @namespace NCPA::interpolation::GSL
 * @brief GNU Scientific Library (GSL) 1-D spline backend and type-mapping
 *        utilities.
 */
#pragma once

#include "NCPA/extern.hpp"
#include "NCPA/interpolation/declarations.hpp"

#if NCPA_ENABLE_GSL
// new API
#  include "NCPA/interpolation/gsl/declarations.hpp"
#  include "NCPA/interpolation/gsl/functions.hpp"
#  include "NCPA/interpolation/gsl/GSLSpline.hpp"

// old API
#  include "NCPA/interpolation/gsl/gsl_declarations.hpp"
#  include "NCPA/interpolation/gsl/gsl_interpolators.hpp"
#endif

/**
 * @file NCPA/interpolation/lanl.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Umbrella header for the LANL InfraGA interpolation backend.
 *
 * Includes forward declarations, common lookup/matrix utilities, and 1-D,
 * 2-D, and 3-D spline engines adapted from LANL InfraGA (`LinearSpline1D`,
 * `NaturalCubicSpline1D`, `NaturalSpline2D`, `BicubicSpline2D`,
 * `HybridSpline3D`) when `NCPA_ENABLE_LANL` is enabled.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 * #include <vector>
 *
 * using namespace NCPA::interpolation;
 *
 * #if NCPA_ENABLE_LANL
 * Interpolator<double> interp( interpolator_type_t::LANL_CUBIC );
 * interp.fill( std::vector<double>{ 0.0, 1.0, 2.0, 3.0 },
 *              std::vector<double>{ 0.0, 1.0, 4.0, 9.0 } );
 * interp.ready();
 * double val = interp.eval_f( 1.5 );
 * #endif
 * @endcode
 */

/**
 * @namespace NCPA::interpolation::LANL
 * @brief 1-D, 2-D, and 3-D spline engines and utilities adapted from the
 *        Los Alamos National Laboratory (LANL) InfraGA package.
 */
#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_LANL
// new API
#  include "NCPA/interpolation/lanl/declarations.hpp"
#  include "NCPA/interpolation/lanl/Common.hpp"
#  include "NCPA/interpolation/lanl/Spline1D.hpp"
#  include "NCPA/interpolation/lanl/LinearSpline1D.hpp"
#  include "NCPA/interpolation/lanl/NaturalCubicSpline1D.hpp"
#  include "NCPA/interpolation/lanl/NaturalSpline2D.hpp"
#  include "NCPA/interpolation/lanl/BicubicSpline2D.hpp"
#  include "NCPA/interpolation/lanl/HybridSpline3D.hpp"

// old API
#  include "NCPA/interpolation/lanl/lanl_declarations.hpp"
#  include "NCPA/interpolation/lanl/lanl_spline_1d.hpp"
#  include "NCPA/interpolation/lanl/lanl_linear_spline_1d.hpp"
#  include "NCPA/interpolation/lanl/lanl_natural_cubic_spline_1d.hpp"
#  include "NCPA/interpolation/lanl/lanl_natural_spline_2d.hpp"
#  include "NCPA/interpolation/lanl/lanl_bicubic_spline_2d.hpp"
#  include "NCPA/interpolation/lanl/lanl_hybrid_spline_3d.hpp"
#endif

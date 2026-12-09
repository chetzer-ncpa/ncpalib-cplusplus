/**
 * @file NCPA/interpolation.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Umbrella header for the NCPA interpolation module.
 *
 * Includes the complete dimension-agnostic interpolation API (`Interpolator`,
 * `abstract_spline`, `spline_nd`, `NewInterpolatorFactory`, nearest-neighbor
 * splines, and optional GSL and LANL InfraGA spline backends) as well as
 * exception and type declarations.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 * #include <vector>
 *
 * using namespace NCPA::interpolation;
 *
 * std::vector<double> x{ 0.0, 1.0, 2.0, 3.0 };
 * std::vector<double> f{ 0.0, 1.0, 4.0, 9.0 };
 *
 * Interpolator<double> interp( interpolator_type_t::NEAREST_NEIGHBOR );
 * interp.fill( x, f );
 * interp.set_extrapolator( extrapolator_type::CONSTANT );
 * interp.ready();
 * double val = interp.eval_f( 1.2 );
 * @endcode
 */

/**
 * @namespace NCPA::interpolation
 * @brief Dimension-agnostic 1D, 2D, and 3D real and complex interpolation
 *        engines, factories, and value-semantic wrappers.
 */
#pragma once

// new API
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/interpolation/Interpolator.hpp"
#include "NCPA/interpolation/NearestNeighborSpline.hpp"
#include "NCPA/interpolation/NearestNeighborSpline2D.hpp"

// old API
#include "NCPA/interpolation/abstract_spline_1d.hpp"
#include "NCPA/interpolation/abstract_spline_2d.hpp"
#include "NCPA/interpolation/abstract_spline_3d.hpp"
#include "NCPA/interpolation/defines.hpp"
#include "NCPA/interpolation/Extrapolator1D.hpp"
#include "NCPA/interpolation/Interpolator1D.hpp"
#include "NCPA/interpolation/Interpolator2D.hpp"
#include "NCPA/interpolation/Interpolator3D.hpp"
#include "NCPA/interpolation/nearest_neighbor_spline_1d.hpp"
#include "NCPA/interpolation/nearest_neighbor_spline_2d.hpp"
#include "NCPA/interpolation/stratified_spline_2d.hpp"

// both APIs
#include "NCPA/interpolation/builders.hpp"
#include "NCPA/interpolation/gsl.hpp"
#include "NCPA/interpolation/lanl.hpp"

#ifndef NCPA_INTERPOLATION_DEFAULT_1D
#  if NCPA_ENABLE_GSL
#    if NCPA_ENABLE_GSL_STEFFEN
#      define NCPA_INTERPOLATION_DEFAULT_1D \
          NCPA::interpolation::interpolator_1d_type_t::GSL_STEFFEN
#    else
#      define NCPA_INTERPOLATION_DEFAULT_1D \
          NCPA::interpolation::interpolator_1d_type_t::GSL_CUBIC
#    endif
#  elif NCPA_ENABLE_LANL
#    define NCPA_INTERPOLATION_DEFAULT_1D \
        NCPA::interpolation::interpolator_1d_type_t::LANL_CUBIC
#  else
#    define NCPA_INTERPOLATION_DEFAULT_1D \
        NCPA::interpolation::interpolator_1d_type_t::NEAREST_NEIGHBOR
#  endif
#endif

#ifndef NCPA_INTERPOLATION_DEFAULT_2D
#  if NCPA_ENABLE_LANL
#    define NCPA_INTERPOLATION_DEFAULT_2D \
        NCPA::interpolation::interpolator_2d_type_t::LANL_BICUBIC
#  else
#    define NCPA_INTERPOLATION_DEFAULT_2D \
        NCPA::interpolation::interpolator_2d_type_t::NEAREST_NEIGHBOR
#  endif
#endif

#ifndef NCPA_INTERPOLATION_DEFAULT_3D
#  if NCPA_ENABLE_LANL
#    define NCPA_INTERPOLATION_DEFAULT_3D \
        NCPA::interpolation::interpolator_3d_type_t::LANL_HYBRID
#  endif
#endif

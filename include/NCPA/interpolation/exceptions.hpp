/**
 * @file NCPA/interpolation/exceptions.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Exception types thrown by the NCPA interpolation module.
 *
 * Defines domain-specific exception classes derived from standard library
 * exceptions (`std::invalid_argument`, `std::out_of_range`, `std::logic_error`)
 * for reporting invalid dimensions, mismatched grid sizes, forbidden
 * extrapolation, uninitialized interpolators, and unsupported algorithms or
 * derivatives.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 * #include <iostream>
 *
 * using namespace NCPA::interpolation;
 *
 * try {
 *     Interpolator<double> interp( interpolator_type_t::NEAREST_NEIGHBOR );
 *     interp.fill( std::vector<double>{ 0.0, 1.0 },
 *                  std::vector<double>{ 10.0, 20.0 } );
 *     interp.set_extrapolator( extrapolator_type::FORBIDDEN );
 *     interp.ready();
 *     double val = interp.eval_f( 5.0 );
 * } catch ( const ExtrapolationForbidden& e ) {
 *     std::cerr << e.what() << '\n';
 * }
 * @endcode
 */
#pragma once

#include "NCPA/exceptions.hpp"

#include <stdexcept>

namespace NCPA {
    namespace interpolation {
        /**
         * @brief Thrown when variadic derivative arguments cannot be
         *        unambiguously parsed into coordinates and axis indices.
         */
        NCPA_DEFINE_EXCEPTION( AmbiguousCoordinates, std::invalid_argument )

        /**
         * @brief Thrown when input data fails backend validation (e.g., too
         *        few grid points for a spline type).
         */
        NCPA_DEFINE_EXCEPTION( BadInput, std::invalid_argument )

        /**
         * @brief Thrown when the number of supplied coordinates or grid
         *        dimensions does not match the interpolator's dimensionality.
         */
        NCPA_DEFINE_EXCEPTION( DimensionsDoNotMatch, std::invalid_argument )

        /**
         * @brief Thrown when evaluating outside the domain of an axis
         *        configured with `extrapolator_type::FORBIDDEN`.
         */
        NCPA_DEFINE_EXCEPTION( ExtrapolationForbidden, std::out_of_range )

        /**
         * @brief Thrown when axis and function-value container sizes are
         *        inconsistent during `fill()`.
         */
        NCPA_DEFINE_EXCEPTION( InputSizesDoNotMatch, std::invalid_argument )

        /**
         * @brief Thrown when an operation requires a populated or initialized
         *        interpolation engine that is not yet ready.
         */
        NCPA_DEFINE_EXCEPTION( InterpolatorNotReady, std::logic_error )

        /**
         * @brief Thrown when an invalid axis index or dimension count is
         *        specified.
         */
        NCPA_DEFINE_EXCEPTION( InvalidDimensions, std::invalid_argument )

        /**
         * @brief Thrown when a low-level segment lookup receives a coordinate
         *        outside the grid bounds.
         */
        NCPA_DEFINE_EXCEPTION( RequestedPointOutOfBounds, std::out_of_range )

        /**
         * @brief Thrown when requesting a derivative order not supported by
         *        the active interpolation backend.
         */
        NCPA_DEFINE_EXCEPTION( UnsupportedDerivative, std::out_of_range )

        /**
         * @brief Thrown when an unrecognized `extrapolator_type` value is
         *        encountered.
         */
        NCPA_DEFINE_EXCEPTION( UnsupportedExtrapolator, std::out_of_range )

        /**
         * @brief Thrown when an `interpolator_type_t` value is unrecognized or
         *        unavailable in the current build configuration.
         */
        NCPA_DEFINE_EXCEPTION( UnsupportedInterpolator, std::out_of_range )
    }  // namespace interpolation
}  // namespace NCPA

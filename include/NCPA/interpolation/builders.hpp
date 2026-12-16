/**
 * @file NCPA/interpolation/builders.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @brief Factory classes for constructing concrete interpolation engines.
 *
 * Defines `NCPA::interpolation::NewInterpolatorFactory` for the unified
 * dimension-agnostic API (`interpolator_type_t` -> `spline_ptr_t<FloatType>`),
 * alongside the deprecated legacy `InterpolatorFactory` for backwards
 * compatibility.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 *
 * using namespace NCPA::interpolation;
 *
 * if (NewInterpolatorFactory::can_build( interpolator_type_t::NEAREST_NEIGHBOR )) {
 *     auto engine = NewInterpolatorFactory::build<double>(
 *         interpolator_type_t::NEAREST_NEIGHBOR );
 *     Interpolator<double> interp( std::move( engine ) );
 * }
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/defines.hpp"



// new API
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/defines.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/interpolation/NearestNeighborSpline.hpp"
#include "NCPA/interpolation/NearestNeighborSpline2D.hpp"

// old API
#include "NCPA/interpolation/abstract_spline_1d.hpp"
#include "NCPA/interpolation/defines.hpp"
#include "NCPA/interpolation/Extrapolator1D.hpp"
#include "NCPA/interpolation/Interpolator1D.hpp"
#include "NCPA/interpolation/nearest_neighbor_spline_1d.hpp"
#include "NCPA/interpolation/stratified_spline_2d.hpp"

// both APIs
#include "NCPA/interpolation/gsl.hpp"
#include "NCPA/interpolation/lanl.hpp"

#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <memory>
#include <stdexcept>

namespace NCPA {
    namespace interpolation {

        /**
         * @brief Factory for instantiating concrete `abstract_spline` engines
         *        from `interpolator_type_t`.
         */
        class NewInterpolatorFactory {
            public:
                /**
                 * @brief Check whether the requested interpolator type is
                 *        supported in the current build configuration.
                 * @param interptype Interpolator type to query.
                 * @return `true` if `build()` can construct an engine for
                 *         @p interptype, `false` otherwise.
                 */
                static bool can_build( interpolator_type_t interptype ) {
                    switch (interptype) {
                        case interpolator_type_t::NEAREST_NEIGHBOR:
                        case interpolator_type_t::NEAREST_NEIGHBOR_2D:
#if NCPA_ENABLE_LANL
                        case interpolator_type_t::LANL_LINEAR:
                        case interpolator_type_t::LANL_CUBIC:
                        case interpolator_type_t::LANL_NATURAL_2D:
                        case interpolator_type_t::LANL_BICUBIC_2D:
                        case interpolator_type_t::LANL_HYBRID_3D:
#endif
#if NCPA_ENABLE_GSL
                        case interpolator_type_t::GSL_LINEAR:
                        case interpolator_type_t::GSL_POLYNOMIAL:
                        case interpolator_type_t::GSL_CUBIC:
                        case interpolator_type_t::GSL_CUBIC_PERIODIC:
                        case interpolator_type_t::GSL_AKIMA:
                        case interpolator_type_t::GSL_AKIMA_PERIODIC:
#  if NCPA_ENABLE_GSL_STEFFEN
                        case interpolator_type_t::GSL_STEFFEN:
#  endif
#endif
                            return true;
                        default:
                            return false;
                    }
                }

                /**
                 * @brief Construct a concrete spline engine for the specified
                 *        interpolator type.
                 * @tparam FloatType Floating-point scalar type (defaults to
                 *         `double`).
                 * @param interptype Interpolator type to construct.
                 * @return Owning pointer to a newly allocated
                 *         `abstract_spline<FloatType>`.
                 * @throws UnsupportedInterpolator if @p interptype is
                 *         unrecognized or its backend library is disabled.
                 */
                template<typename FloatType = double>
                static spline_ptr_t<FloatType> build(
                    interpolator_type_t interptype ) {
                    switch (interptype) {
                        case interpolator_type_t::NEAREST_NEIGHBOR:
                            return std::make_unique<
                                NearestNeighborSpline<FloatType>>();
                        case interpolator_type_t::NEAREST_NEIGHBOR_2D:
                            return std::make_unique<
                                NearestNeighborSpline2D<FloatType>>();
#if NCPA_ENABLE_LANL
                        case interpolator_type_t::LANL_LINEAR:
                            return std::make_unique<
                                LANL::LinearSpline1D<FloatType>>();
                        case interpolator_type_t::LANL_CUBIC:
                            return std::make_unique<
                                LANL::NaturalCubicSpline1D<FloatType>>();
                        case interpolator_type_t::LANL_NATURAL_2D:
                            return std::make_unique<
                                LANL::NaturalSpline2D<FloatType>>();
                        case interpolator_type_t::LANL_BICUBIC_2D:
                            return std::make_unique<
                                LANL::BicubicSpline2D<FloatType>>();
                        case interpolator_type_t::LANL_HYBRID_3D:
                            return std::make_unique<
                                LANL::HybridSpline3D<FloatType>>();
#endif
#if NCPA_ENABLE_GSL
                        case interpolator_type_t::GSL_LINEAR:
                        case interpolator_type_t::GSL_AKIMA:
                        case interpolator_type_t::GSL_AKIMA_PERIODIC:
                        case interpolator_type_t::GSL_CUBIC_PERIODIC:
                        case interpolator_type_t::GSL_CUBIC:
                        case interpolator_type_t::GSL_POLYNOMIAL:
#  if NCPA_ENABLE_GSL_STEFFEN
                        case interpolator_type_t::GSL_STEFFEN:
#  endif
                            return std::make_unique<GSL::GSLSpline<FloatType>>(
                                GSL::gsl_interpolator_type( interptype ) );
#endif
                        default:
                            throw UnsupportedInterpolator(
                                "Requested interpolator type "
                                "unrecognized; either it is undefined, not "
                                "applicable, or you don't have the libraries "
                                "available." );
                    }
                }
        };

        // old API
        NCPA_SUPPRESS_DEPRECATION_PUSH
        template<typename INDEPTYPE, typename DEPTYPE>
        class [[deprecated(
            "Use NCPA::interpolation::NewInterpolatorFactory or "
            "Interpolator<T>(interpolator_type_t)" )]] InterpolatorFactory {
            public:
                static bool can_build( interpolator_1d_type_t interptype ) {
                    switch (interptype) {
                        case interpolator_1d_type_t::NEAREST_NEIGHBOR:
#if NCPA_ENABLE_LANL
                        case interpolator_1d_type_t::LANL_LINEAR:
                        case interpolator_1d_type_t::LANL_CUBIC:
#endif
#if NCPA_ENABLE_GSL
                        case interpolator_1d_type_t::GSL_LINEAR:
                        case interpolator_1d_type_t::GSL_POLYNOMIAL:
                        case interpolator_1d_type_t::GSL_CUBIC:
                        case interpolator_1d_type_t::GSL_CUBIC_PERIODIC:
                        case interpolator_1d_type_t::GSL_AKIMA:
                        case interpolator_1d_type_t::GSL_AKIMA_PERIODIC:
#  if NCPA_ENABLE_GSL_STEFFEN
                        case interpolator_1d_type_t::GSL_STEFFEN:
#  endif
#endif
                            return true;
                        default:
                            return false;
                    }
                }

                static bool can_build( interpolator_2d_type_t interptype ) {
                    switch (interptype) {
                        case interpolator_2d_type_t::NEAREST_NEIGHBOR:
#if NCPA_ENABLE_LANL
                        case interpolator_2d_type_t::LANL_NATURAL:
                        case interpolator_2d_type_t::LANL_BICUBIC:
#endif
                            return true;
                        default:
                            return false;
                    }
                }

                static bool can_build( interpolator_3d_type_t interptype ) {
                    switch (interptype) {
#if NCPA_ENABLE_LANL
                        case interpolator_3d_type_t::LANL_HYBRID:
                            return true;
#endif
                        default:
                            return false;
                    }
                }

                // template<typename INDEPTYPE, typename DEPTYPE>
                static Interpolator1D<INDEPTYPE, DEPTYPE> build(
                    interpolator_1d_type_t interptype ) {
                    Interpolator1D<INDEPTYPE, DEPTYPE> interp;

                    switch (interptype) {
                        case interpolator_1d_type_t::NEAREST_NEIGHBOR:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new nearest_neighbor_spline_1d<
                                        INDEPTYPE, DEPTYPE>() ) );
                            break;
#if NCPA_ENABLE_LANL
                        case interpolator_1d_type_t::LANL_LINEAR:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new LANL::linear_spline_1d<INDEPTYPE,
                                                               DEPTYPE>() ) );
                            break;
                        case interpolator_1d_type_t::LANL_CUBIC:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new LANL::natural_cubic_spline_1d<
                                        INDEPTYPE, DEPTYPE>() ) );
                            break;
#endif
#if NCPA_ENABLE_GSL
                        case interpolator_1d_type_t::GSL_LINEAR:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new GSL::gsl_spline_1d<INDEPTYPE, DEPTYPE>(
                                        gsl_interp_linear ) ) );
                            break;
                        case interpolator_1d_type_t::GSL_POLYNOMIAL:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new GSL::gsl_spline_1d<INDEPTYPE, DEPTYPE>(
                                        gsl_interp_polynomial ) ) );
                            break;
                        case interpolator_1d_type_t::GSL_CUBIC:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new GSL::gsl_spline_1d<INDEPTYPE, DEPTYPE>(
                                        gsl_interp_cspline ) ) );
                            break;
                        case interpolator_1d_type_t::GSL_CUBIC_PERIODIC:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new GSL::gsl_spline_1d<INDEPTYPE, DEPTYPE>(
                                        gsl_interp_cspline_periodic ) ) );
                            break;
                        case interpolator_1d_type_t::GSL_AKIMA:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new GSL::gsl_spline_1d<INDEPTYPE, DEPTYPE>(
                                        gsl_interp_akima ) ) );
                            break;
                        case interpolator_1d_type_t::GSL_AKIMA_PERIODIC:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new GSL::gsl_spline_1d<INDEPTYPE, DEPTYPE>(
                                        gsl_interp_akima_periodic ) ) );
                            break;
#  if NCPA_ENABLE_GSL_STEFFEN
                        case interpolator_1d_type_t::GSL_STEFFEN:
                            interp.set_engine(
                                spline_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new GSL::gsl_spline_1d<INDEPTYPE, DEPTYPE>(
                                        gsl_interp_steffen ) ) );
                            break;
#  endif
#endif
                        default:
                            throw std::range_error(
                                "Requested 1-D interpolator type "
                                "unrecognized; either it is undefined, not "
                                "applicable, or you don't have the libraries "
                                "available." );
                    }
                    return interp;
                }

                // template<typename INDEPTYPE, typename DEPTYPE>
                static Interpolator2D<INDEPTYPE, DEPTYPE> build(
                    interpolator_2d_type_t interptype ) {
                    Interpolator2D<INDEPTYPE, DEPTYPE> interp;

                    switch (interptype) {
                        case interpolator_2d_type_t::NEAREST_NEIGHBOR:
                            interp.set_engine(
                                spline_engine_2d_t<INDEPTYPE, DEPTYPE>(
                                    new nearest_neighbor_spline_2d<
                                        INDEPTYPE, DEPTYPE>() ) );
                            break;
#if NCPA_ENABLE_LANL
                        case interpolator_2d_type_t::LANL_NATURAL:
                            interp.set_engine(
                                spline_engine_2d_t<INDEPTYPE, DEPTYPE>(
                                    new LANL::natural_spline_2d<INDEPTYPE,
                                                                DEPTYPE>() ) );
                            break;
                        case interpolator_2d_type_t::LANL_BICUBIC:
                            interp.set_engine(
                                spline_engine_2d_t<INDEPTYPE, DEPTYPE>(
                                    new LANL::bicubic_spline_2d<INDEPTYPE,
                                                                DEPTYPE>() ) );
                            break;
#endif
                        default:
                            throw std::range_error(
                                "Requested 2-D interpolator type "
                                "unrecognized; either it is undefined, not "
                                "applicable, you don't have the libraries "
                                "available, or you need to use a different "
                                "build() method." );
                    }
                    return interp;
                }

                static Interpolator2D<INDEPTYPE, DEPTYPE> build(
                    interpolator_2d_type_t interp2type,
                    interpolator_1d_type_t interp1type,
                    size_t stratified_axis = 0 ) {
                    Interpolator2D<INDEPTYPE, DEPTYPE> interp;
                    stratified_axis_type_t params( stratified_axis,
                                                   interp1type );

                    switch (interp2type) {
                        case interpolator_2d_type_t::STRATIFIED:
                            interp.set_engine(
                                spline_engine_2d_t<INDEPTYPE, DEPTYPE>(
                                    new stratified_spline_2d<
                                        INDEPTYPE, DEPTYPE,
                                        stratified_axis_type_t>( params ) ) );
                            break;
                        default:
                            throw std::range_error(
                                "Requested 2-D interpolator type "
                                "unrecognized; either it is undefined, not "
                                "applicable, you don't have the libraries "
                                "available, or you need to use a different "
                                "build() method." );
                    }
                    return interp;
                }

                // template<typename INDEPTYPE, typename DEPTYPE>
                static Interpolator3D<INDEPTYPE, DEPTYPE> build(
                    interpolator_3d_type_t interptype ) {
                    Interpolator3D<INDEPTYPE, DEPTYPE> interp;

                    switch (interptype) {
#if NCPA_ENABLE_LANL
                        case interpolator_3d_type_t::LANL_HYBRID:
                            interp.set_engine(
                                spline_engine_3d_t<INDEPTYPE, DEPTYPE>(
                                    new LANL::hybrid_spline_3d<INDEPTYPE,
                                                               DEPTYPE>() ) );
                            break;
#endif
                        default:
                            std::ostringstream oss;
                            oss << "Requested 3-D interpolator type "
                                   "unrecognized; either it is undefined, "
                                   "not applicable, or you don't have the "
                                   "libraries available.";
                            throw std::range_error( oss.str() );
                    }
                    return interp;
                }

                static Extrapolator1D<INDEPTYPE, DEPTYPE> build(
                    extrapolator_1d_type_t interptype ) {
                    Extrapolator1D<INDEPTYPE, DEPTYPE> extrap;

                    switch (interptype) {
                        case extrapolator_1d_type_t::CONSTANT:
                            extrap.set_engine(
                                extrapolator_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new _constant_extrapolator_1d<
                                        INDEPTYPE, DEPTYPE>() ) );
                            break;
                        case extrapolator_1d_type_t::ZERO:
                            extrap.set_engine(
                                extrapolator_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new _zero_extrapolator_1d<INDEPTYPE,
                                                              DEPTYPE>() ) );
                            break;
                        case extrapolator_1d_type_t::LINEAR:
                            extrap.set_engine(
                                extrapolator_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new _linear_extrapolator_1d<INDEPTYPE,
                                                                DEPTYPE>() ) );
                            break;
                        case extrapolator_1d_type_t::FORBIDDEN:
                            extrap.set_engine(
                                extrapolator_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new _forbidden_extrapolator_1d<
                                        INDEPTYPE, DEPTYPE>() ) );
                            break;
                        case extrapolator_1d_type_t::PERIODIC:
                            extrap.set_engine(
                                extrapolator_engine_1d_t<INDEPTYPE, DEPTYPE>(
                                    new _periodic_extrapolator_1d<
                                        INDEPTYPE, DEPTYPE>() ) );
                            break;
                        default:
                            throw std::range_error(
                                "Requested 1-D extrapolator type "
                                "unrecognized; either it is undefined, not "
                                "applicable, or you don't have the libraries "
                                "available." );
                    }
                    return extrap;
                }
        };
        NCPA_SUPPRESS_DEPRECATION_POP

    }  // namespace interpolation
}  // namespace NCPA

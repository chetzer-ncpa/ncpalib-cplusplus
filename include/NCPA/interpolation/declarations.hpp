/**
 * @file NCPA/interpolation/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical
 * Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Forward declarations, enumerations, and helper utilities for the
 *        NCPA interpolation module.
 *
 * Declares `interpolator_type_t`, `extrapolator_type`, the `dimensions()`
 * query utility, smart-pointer alias `spline_ptr_t`, and forward declarations
 * for core interpolation engine and wrapper classes.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation/declarations.hpp"
 *
 * using namespace NCPA::interpolation;
 *
 * size_t nd = dimensions( interpolator_type_t::NEAREST_NEIGHBOR_2D ); // 2
 * extrapolator_type ext = extrapolator_type::CONSTANT;
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/defines.hpp"
#include "NCPA/extern.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/interpolation/gsl/declarations.hpp"
#include "NCPA/interpolation/lanl/declarations.hpp"

#include <cstddef>
#include <memory>
#include <utility>

namespace NCPA {
    namespace interpolation {
        /**
         * @brief Enumeration of supported dimension-agnostic interpolation
         *        algorithms.
         */
        enum class interpolator_type_t {
            NEAREST_NEIGHBOR,    ///< 1-D nearest-neighbor interpolation.
            NEAREST_NEIGHBOR_2D  ///< 2-D nearest-neighbor interpolation.
#if NCPA_ENABLE_LANL
            ,
            LANL_LINEAR,      ///< 1-D piecewise linear spline (LANL InfraGA).
            LANL_CUBIC,       ///< 1-D natural cubic spline (LANL InfraGA).
            LANL_NATURAL_2D,  ///< 2-D natural cubic spline (LANL InfraGA).
            LANL_BICUBIC_2D,  ///< 2-D bicubic Hermite spline (LANL InfraGA).
            LANL_HYBRID_3D  ///< 3-D hybrid bicubic/natural-cubic spline (LANL
                            ///< InfraGA).
#endif
#if NCPA_ENABLE_GSL
            ,
            GSL_LINEAR,          ///< 1-D GSL linear interpolation.
            GSL_POLYNOMIAL,      ///< 1-D GSL polynomial interpolation.
            GSL_CUBIC,           ///< 1-D GSL natural cubic spline.
            GSL_AKIMA,           ///< 1-D GSL non-rounded Akima spline.
            GSL_CUBIC_PERIODIC,  ///< 1-D GSL periodic cubic spline.
            GSL_AKIMA_PERIODIC   ///< 1-D GSL periodic Akima spline.
#  if NCPA_ENABLE_GSL_STEFFEN
            ,
            GSL_STEFFEN  ///< 1-D GSL monotonic Steffen spline (GSL >= 2).
#  endif
            ,
            DELAUNAY_CLOUGH_TOCHER_2D  ///< 2-D Delaunay triangulation with
                                       ///< Clough-Tocher interpolation
#endif
        };

        /**
         * @brief Enumeration of out-of-domain extrapolation behaviors applied
         *        independently along each interpolation axis.
         */
        enum class extrapolator_type {
            FORBIDDEN,  ///< Throw ExtrapolationForbidden when outside bounds.
            CONSTANT,   ///< Clamp out-of-bounds coordinates to axis limits
                        ///< (derivatives become 0).
            PERIODIC,   ///< Wrap out-of-bounds coordinates periodically into
                        ///< the axis domain.
            ZERO  ///< Return 0 for values and derivatives outside axis limits.
        };

        /**
         * @brief Return the spatial dimensionality associated with an
         *        interpolator type.
         * @param inttype Interpolator type identifier.
         * @return Number of spatial dimensions (1, 2, or 3).
         * @throws UnsupportedInterpolator if @p inttype is unrecognized or
         *         its backend is unavailable.
         */
        inline size_t dimensions( interpolator_type_t inttype ) {
            switch (inttype) {
                case interpolator_type_t::NEAREST_NEIGHBOR:
#if NCPA_ENABLE_LANL
                case interpolator_type_t::LANL_LINEAR:
                case interpolator_type_t::LANL_CUBIC:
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
                    return 1;
                case interpolator_type_t::NEAREST_NEIGHBOR_2D:
                case interpolator_type_t::DELAUNAY_CLOUGH_TOCHER_2D:
#if NCPA_ENABLE_LANL
                case interpolator_type_t::LANL_NATURAL_2D:
                case interpolator_type_t::LANL_BICUBIC_2D:
#endif
                    return 2;
#if NCPA_ENABLE_LANL
                case interpolator_type_t::LANL_HYBRID_3D:
                    return 3;
#endif
                default:
                    throw UnsupportedInterpolator(
                        "Requested interpolator type "
                        "unrecognized; either it is undefined, not "
                        "applicable, or you don't have the libraries "
                        "available." );
            }
        }

        /**
         * @brief Polymorphic base class for dimension-agnostic spline engines.
         * @tparam FloatType Floating-point scalar type (defaults to `double`).
         */
        template<typename FloatType = double>
        class abstract_spline;

        /**
         * @brief Fixed-dimension storage base class for 1D, 2D, and 3D spline
         *        engines.
         * @tparam N Number of spatial dimensions (1, 2, or 3).
         * @tparam FloatType Floating-point scalar type (defaults to `double`).
         */
        template<size_t N, typename FloatType = double>
        class spline_nd;

        /**
         * @brief Owning smart pointer to a polymorphic `abstract_spline`.
         * @tparam FloatType Floating-point scalar type.
         */
        template<typename FloatType>
        using spline_ptr_t = std::unique_ptr<abstract_spline<FloatType>>;

        /**
         * @brief 1-D nearest-neighbor spline engine.
         * @tparam FloatType Floating-point scalar type (defaults to `double`).
         */
        template<typename FloatType = double>
        class NearestNeighborSpline;

        /**
         * @brief 2-D nearest-neighbor spline engine.
         * @tparam FloatType Floating-point scalar type (defaults to `double`).
         */
        template<typename FloatType = double>
        class NearestNeighborSpline2D;

        /**
         * @brief Dimension-agnostic value-semantic interpolator wrapper for
         *        real and complex scalar types.
         * @tparam FloatType Real floating-point or `std::complex` scalar type
         *         (defaults to `double`).
         * @tparam Enabler SFINAE enabler parameter.
         */
        template<typename FloatType = double, typename Enabler = void>
        class Interpolator;

        /**
         * @brief Factory class for constructing `abstract_spline` instances
         *        from `interpolator_type_t`.
         */
        class NewInterpolatorFactory;

        // old API (deprecated; retained for backwards compatibility)
        enum class interpolator_1d_type_t {
            NEAREST_NEIGHBOR
#if NCPA_ENABLE_LANL
            ,
            LANL_LINEAR,
            LANL_CUBIC
#endif
#if NCPA_ENABLE_GSL
            ,
            GSL_LINEAR,
            GSL_POLYNOMIAL,
            GSL_CUBIC,
            GSL_AKIMA,
            GSL_CUBIC_PERIODIC,
            GSL_AKIMA_PERIODIC
#  if NCPA_ENABLE_GSL_STEFFEN
            ,
            GSL_STEFFEN
#  endif
#endif
        };

        enum class interpolator_2d_type_t {
            NEAREST_NEIGHBOR,
            STRATIFIED
#if NCPA_ENABLE_LANL
            ,
            LANL_NATURAL,
            LANL_BICUBIC
#endif
        };

        enum class interpolator_3d_type_t {
#if NCPA_ENABLE_LANL
            LANL_HYBRID
#endif
        };

        enum class extrapolator_1d_type_t {
            FORBIDDEN,
            CONSTANT,
            ZERO,
            LINEAR,
            PERIODIC
        };

        enum class extrapolator_2d_type_t {
            FORBIDDEN,
            CONSTANT,
            ZERO,
            LINEAR
        };

        template<typename INDEPTYPE, typename DEPTYPE>
        class InterpolatorFactory;

        template<typename INDEPTYPE, typename DEPTYPE>
        class _abstract_spline_1d;
        template<typename INDEPTYPE, typename DEPTYPE>
        class _abstract_extrapolator_1d;

        template<typename INDEPTYPE, typename DEPTYPE>
        class _abstract_spline_2d;
        template<typename INDEPTYPE, typename DEPTYPE>
        class _abstract_extrapolator_2d;

        template<typename INDEPTYPE, typename DEPTYPE>
        class _abstract_spline_3d;

        template<typename INDEPTYPE, typename DEPTYPE, typename = void,
                 typename = void, typename = void>
        class _spline_1d : public _abstract_spline_1d<INDEPTYPE, DEPTYPE> {};

        template<typename INDEPTYPE, typename DEPTYPE, typename = void,
                 typename = void, typename = void>
        class _spline_2d : public _abstract_spline_2d<INDEPTYPE, DEPTYPE> {};

        template<typename INDEPTYPE, typename DEPTYPE, typename = void,
                 typename = void, typename = void>
        class _spline_3d : public _abstract_spline_3d<INDEPTYPE, DEPTYPE> {};

        template<typename INDEPTYPE, typename DEPTYPE, typename = void,
                 typename = void, typename = void>
        class [[deprecated(
            "Use NCPA::interpolation::NearestNeighborSpline<T>" )]]
        nearest_neighbor_spline_1d : public _spline_1d<INDEPTYPE, DEPTYPE> {};

        template<typename INDEPTYPE, typename DEPTYPE, typename = void,
                 typename = void, typename = void>
        class [[deprecated(
            "Use NCPA::interpolation::NearestNeighborSpline2D<T>" )]]
        nearest_neighbor_spline_2d : public _spline_2d<INDEPTYPE, DEPTYPE> {};

        typedef std::pair<size_t, interpolator_1d_type_t>
            stratified_axis_type_t;

        template<typename INDEPTYPE, typename DEPTYPE,
                 typename PARAMTYPE = stratified_axis_type_t, typename = void,
                 typename = void>
        class [[deprecated(
            "Use a 1-D Interpolator with extrapolator_type::CONSTANT" )]]
        stratified_spline_2d : public _spline_2d<INDEPTYPE, DEPTYPE> {};

        template<typename INDEPTYPE, typename DEPTYPE>
        using spline_engine_1d_t
            = std::unique_ptr<_spline_1d<INDEPTYPE, DEPTYPE>>;

        template<typename INDEPTYPE, typename DEPTYPE>
        using extrapolator_engine_1d_t
            = std::unique_ptr<_abstract_extrapolator_1d<INDEPTYPE, DEPTYPE>>;
        template<typename INDEPTYPE, typename DEPTYPE>
        using extrapolator_engine_2d_t
            = std::unique_ptr<_abstract_extrapolator_2d<INDEPTYPE, DEPTYPE>>;

        template<typename INDEPTYPE, typename DEPTYPE>
        using spline_engine_2d_t
            = std::unique_ptr<_spline_2d<INDEPTYPE, DEPTYPE>>;

        template<typename INDEPTYPE, typename DEPTYPE>
        using spline_engine_3d_t
            = std::unique_ptr<_spline_3d<INDEPTYPE, DEPTYPE>>;

        template<typename INDEPTYPE, typename DEPTYPE>
        class Interpolator1D;
        template<typename INDEPTYPE, typename DEPTYPE>
        class Extrapolator1D;

        template<typename INDEPTYPE, typename DEPTYPE>
        class Interpolator2D;
        template<typename INDEPTYPE, typename DEPTYPE>
        class Extrapolator2D;

        template<typename INDEPTYPE, typename DEPTYPE>
        class Interpolator3D;
    }  // namespace interpolation
}  // namespace NCPA

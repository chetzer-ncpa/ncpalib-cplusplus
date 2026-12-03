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
        enum class interpolator_type_t {
            NEAREST_NEIGHBOR,
            NEAREST_NEIGHBOR_2D
#if NCPA_ENABLE_LANL
            ,
            LANL_LINEAR,
            LANL_CUBIC,
            LANL_NATURAL_2D,
            LANL_BICUBIC_2D,
            LANL_HYBRID_3D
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

        enum class extrapolator_type { FORBIDDEN, CONSTANT, PERIODIC, ZERO };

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

        template<typename FloatType = double>
        class abstract_spline;

        template<size_t N, typename FloatType = double>
        class spline_nd;

        template<typename FloatType>
        using spline_ptr_t = std::unique_ptr<abstract_spline<FloatType>>;

        template<typename FloatType = double>
        class NearestNeighborSpline;

        template<typename FloatType = double>
        class NearestNeighborSpline2D;

        template<typename FloatType = double, typename Enabler = void>
        class Interpolator;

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

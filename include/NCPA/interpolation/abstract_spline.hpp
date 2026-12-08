/**
 * @file NCPA/interpolation/abstract_spline.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Dimension-agnostic spline engine interface (`abstract_spline`) and
 *        fixed-dimension storage base (`spline_nd<N, FloatType>`).
 *
 * Defines `NCPA::interpolation::abstract_spline<FloatType>`, the common
 * polymorphic base class for 1D, 2D, and 3D interpolation engines. Public
 * evaluation methods (`eval_f`, `eval_df`, `eval_ddf`, `eval_dddf`) follow
 * the Non-Virtual Interface (NVI) pattern, applying coordinate validation and
 * per-axis extrapolation (`FORBIDDEN`, `CONSTANT`, `PERIODIC`, `ZERO`) using
 * stack-allocated buffers before dispatching to protected `_eval_*` hooks.
 *
 * Also defines `NCPA::interpolation::spline_nd<N, FloatType>` (with aliases
 * `spline1d`, `spline2d`, `spline3d`) providing fixed-rank axis and grid
 * storage for concrete derived interpolators.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation/abstract_spline.hpp"
 *
 * using namespace NCPA::interpolation;
 *
 * // Concrete engines inherit from Cloneable<Derived, spline_nd<N, FloatType>>:
 * template<typename FloatType>
 * class MyLinear1D
 *     : public NCPA::Cloneable<MyLinear1D<FloatType>, spline1d<FloatType>> {
 *     public:
 *         interpolator_type_t interptype() const override { ... }
 *         void ready() override { ... }
 *     protected:
 *         FloatType _eval_f( const FloatType *x ) override { ... }
 *         FloatType _eval_df( const FloatType *x, size_t wrt ) override { ... }
 *         FloatType _eval_ddf( const FloatType *x, size_t, size_t ) override {
 *             return FloatType { 0 };
 *         }
 *         FloatType _eval_dddf( const FloatType *x, size_t, size_t,
 *                               size_t ) override {
 *             return FloatType { 0 };
 *         }
 * };
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace interpolation {

        namespace details {
            template<typename FloatType>
            struct ExtrapolatedCoord {
                FloatType value;
                bool clamped = false;
                bool zeroed  = false;
            };

            template<typename FloatType>
            ExtrapolatedCoord<FloatType> extrapolate_coordinate(
                extrapolator_type extype, FloatType x,
                const std::pair<FloatType, FloatType>& lims ) {
                const bool out_of_bounds = ( x < lims.first || x > lims.second );
                if (!out_of_bounds) {
                    return { x, false, false };
                }
                switch (extype) {
                    case extrapolator_type::FORBIDDEN:
                        throw ExtrapolationForbidden(
                            "Coordinate outside interpolation domain" );
                    case extrapolator_type::CONSTANT:
                        return { std::clamp( x, lims.first, lims.second ),
                                 true, false };
                    case extrapolator_type::ZERO:
                        return { std::clamp( x, lims.first, lims.second ),
                                 true, true };
                    case extrapolator_type::PERIODIC: {
                        FloatType df = lims.second - lims.first;
                        if (df <= FloatType { 0 }) {
                            return { lims.first, false, false };
                        }
                        FloatType offset = std::fmod( x - lims.first, df );
                        if (offset < FloatType { 0 }) {
                            offset += df;
                        }
                        return { lims.first + offset, false, false };
                    }
                    default:
                        throw UnsupportedExtrapolator();
                }
            }

            template<typename T, typename = void>
            struct has_at_2d : std::false_type {};

            template<typename T>
            struct has_at_2d<
                T, std::void_t<decltype( std::declval<const T&>().at(
                       size_t { 0 }, size_t { 0 } ) )>> : std::true_type {};

            template<typename T, typename = void>
            struct has_at_3d : std::false_type {};

            template<typename T>
            struct has_at_3d<
                T, std::void_t<decltype( std::declval<const T&>().at(
                       size_t { 0 }, size_t { 0 }, size_t { 0 } ) )>>
                : std::true_type {};
        }  // namespace details

        /**
         * @brief Polymorphic base class for dimension-agnostic interpolation
         *        engines.
         *
         * Implements the Non-Virtual Interface (NVI) pattern for evaluating
         * function values and partial derivatives up to third order, handling
         * coordinate dimension checks, derivative axis checks, and per-axis
         * extrapolation before delegating to protected `_eval_*` hooks.
         *
         * @tparam FloatType Floating-point scalar type used for coordinates
         *         and values.
         */
        template<typename FloatType>
        class abstract_spline : public CloneBase<abstract_spline<FloatType>> {
            public:
                /** @brief Floating-point scalar type for coordinates and values. */
                using value_type  = FloatType;
                /** @brief Polymorphic cloneable base type. */
                using parent_type = CloneBase<abstract_spline<FloatType>>;

                /** @brief Maximum number of dimensions handled in stack-allocated evaluation buffers. */
                static constexpr size_t max_stack_dims = 4;

                /** @brief Default constructor. */
                abstract_spline()          = default;
                /** @brief Virtual destructor. */
                virtual ~abstract_spline() = default;

                /**
                 * @brief Return the concrete interpolator type identifier.
                 * @return Enumerated interpolator type.
                 */
                virtual interpolator_type_t interptype() const           = 0;

                /**
                 * @brief Precompute internal spline coefficients and prepare
                 *        the engine for evaluation.
                 * @throws InterpolatorNotReady if required data have not been
                 *         populated or grid dimensions are insufficient.
                 */
                virtual void ready()                                     = 0;

                /**
                 * @brief Release all stored grid data, axes, and cached
                 *        coefficients.
                 */
                virtual void clear()                                     = 0;

                /**
                 * @brief Return the spatial dimensionality of the spline.
                 * @return Number of spatial dimensions.
                 */
                virtual size_t dimensions() const                        = 0;

                /**
                 * @brief Allocate axis and grid storage for the given
                 *        per-dimension sizes.
                 * @param dims Number of grid points along each axis.
                 * @throws DimensionsDoNotMatch if `dims.size()` does not equal
                 *         `dimensions()`.
                 */
                virtual void init( std::vector<size_t> dims )            = 0;

                /**
                 * @brief Return the `[min, max]` coordinate bounds of an axis.
                 * @param axis Zero-based axis index.
                 * @return Pair `{min_coord, max_coord}` along @p axis.
                 * @throws InvalidDimensions if @p axis is out of range.
                 * @throws InterpolatorNotReady if the axis has not been
                 *         populated.
                 */
                virtual std::pair<FloatType, FloatType> axis_limits(
                    size_t axis ) const                                  = 0;

                /**
                 * @brief Set a single coordinate value along an axis.
                 * @param axnum Zero-based axis index.
                 * @param index Zero-based point index along @p axnum.
                 * @param val Coordinate value to store.
                 */
                virtual void set_axis_value( size_t axnum, size_t index,
                                             FloatType val )             = 0;

                /**
                 * @brief Set a single function value at a multi-dimensional
                 *        grid offset.
                 * @param offsets Multi-index vector of grid offsets.
                 * @param val Function value to store.
                 */
                virtual void set_f_value( const std::vector<size_t>& offsets,
                                          FloatType val )                = 0;

                /**
                 * @brief Return the total number of grid points stored in the
                 *        spline.
                 * @return Product of all axis lengths, or `0` if uninitialized.
                 */
                virtual size_t size() const                              = 0;

                /**
                 * @brief Return coordinate `[min, max]` limits for all axes.
                 * @return Vector of `{min, max}` pairs, one per axis.
                 */
                virtual std::vector<std::pair<FloatType, FloatType>> limits()
                    const {
                    const size_t nd = this->dimensions();
                    std::vector<std::pair<FloatType, FloatType>> lim;
                    lim.reserve( nd );
                    for (size_t i = 0; i < nd; ++i) {
                        lim.push_back( this->axis_limits( i ) );
                    }
                    return lim;
                }

                /**
                 * @brief Return the default extrapolation policies for all
                 *        axes (`extrapolator_type::CONSTANT`).
                 * @return Vector of length `dimensions()` containing default
                 *         extrapolator types.
                 */
                virtual std::vector<extrapolator_type>
                default_extrapolators() const {
                    return std::vector<extrapolator_type>(
                        this->dimensions(), extrapolator_type::CONSTANT );
                }

                // ---------------------------------------------------------
                // Non-Virtual Interface (NVI) evaluation methods:
                // zero heap allocation for <= 4D, guaranteed extrapolation
                // ---------------------------------------------------------

                /**
                 * @brief Evaluate the interpolated function value from a
                 *        contiguous coordinate buffer.
                 * @param coords Pointer to an array of @p ndims coordinates.
                 * @param ndims Number of coordinates in @p coords.
                 * @return Interpolated (or extrapolated) function value.
                 * @throws DimensionsDoNotMatch if @p ndims != `dimensions()`.
                 * @throws ExtrapolationForbidden if any coordinate lies outside
                 *         an axis configured with `extrapolator_type::FORBIDDEN`.
                 */
                FloatType eval_f( const FloatType *coords, size_t ndims ) {
                    const size_t nd = this->dimensions();
                    if (ndims != nd) {
                        throw DimensionsDoNotMatch(
                            "Expected " + std::to_string( nd )
                            + " coordinates, got "
                            + std::to_string( ndims ) );
                    }
                    std::array<FloatType, max_stack_dims> adj {};
                    std::array<bool, max_stack_dims> clamped {};
                    bool zeroed = false;
                    _adjust_into( coords, nd, adj.data(), clamped.data(),
                                  zeroed );
                    if (zeroed) {
                        return FloatType { 0 };
                    }
                    return this->_eval_f( adj.data() );
                }

                /**
                 * @brief Evaluate the interpolated function value at a
                 *        coordinate vector.
                 * @param x Vector of evaluation coordinates.
                 * @return Interpolated function value.
                 * @throws DimensionsDoNotMatch if `x.size()` != `dimensions()`.
                 * @throws ExtrapolationForbidden if extrapolation is forbidden.
                 */
                FloatType eval_f( const std::vector<FloatType>& x ) {
                    return this->eval_f( x.data(), x.size() );
                }

                /**
                 * @brief Evaluate the interpolated function value from
                 *        variadic scalar coordinates.
                 * @tparam Coords Arithmetic coordinate types.
                 * @param coords Evaluation coordinates `(x1, ...)`.
                 * @return Interpolated function value.
                 * @throws DimensionsDoNotMatch if `sizeof...(Coords)` !=
                 *         `dimensions()`.
                 * @throws ExtrapolationForbidden if extrapolation is forbidden.
                 */
                template<
                    typename... Coords,
                    std::enable_if_t<
                        ( sizeof...( Coords ) > 0 )
                            && NCPA::types::all_arithmetic_v<Coords...>,
                        int> = 0>
                FloatType eval_f( Coords... coords ) {
                    std::array<FloatType, sizeof...( Coords )> c {
                        static_cast<FloatType>( coords )...
                    };
                    return this->eval_f( c.data(), c.size() );
                }

                /**
                 * @brief Evaluate a first partial derivative from a contiguous
                 *        coordinate buffer.
                 * @param coords Pointer to an array of @p ndims coordinates.
                 * @param ndims Number of coordinates in @p coords.
                 * @param wrt Zero-based axis index to differentiate with
                 *        respect to.
                 * @return First partial derivative with respect to axis @p wrt.
                 * @throws DimensionsDoNotMatch if @p ndims != `dimensions()`.
                 * @throws InvalidDimensions if @p wrt >= `dimensions()`.
                 * @throws ExtrapolationForbidden if extrapolation is forbidden.
                 */
                FloatType eval_df( const FloatType *coords, size_t ndims,
                                   size_t wrt ) {
                    const size_t nd = this->dimensions();
                    if (ndims != nd) {
                        throw DimensionsDoNotMatch(
                            "Expected " + std::to_string( nd )
                            + " coordinates, got "
                            + std::to_string( ndims ) );
                    }
                    this->_check_wrt( wrt );
                    std::array<FloatType, max_stack_dims> adj {};
                    std::array<bool, max_stack_dims> clamped {};
                    bool zeroed = false;
                    _adjust_into( coords, nd, adj.data(), clamped.data(),
                                  zeroed );
                    if (zeroed || clamped[ wrt ]) {
                        return FloatType { 0 };
                    }
                    return this->_eval_df( adj.data(), wrt );
                }

                /**
                 * @brief Evaluate a first partial derivative at a coordinate
                 *        vector.
                 * @param x Vector of evaluation coordinates.
                 * @param wrt Zero-based axis index to differentiate with
                 *        respect to.
                 * @return First partial derivative with respect to axis @p wrt.
                 * @throws DimensionsDoNotMatch if `x.size()` != `dimensions()`.
                 * @throws InvalidDimensions if @p wrt >= `dimensions()`.
                 */
                FloatType eval_df( const std::vector<FloatType>& x,
                                   size_t wrt ) {
                    return this->eval_df( x.data(), x.size(), wrt );
                }

                /**
                 * @brief Evaluate a first partial derivative from variadic
                 *        arguments.
                 *
                 * Accepts `(x1, ..., xN, wrt)` for an N-D spline, or simply
                 * `(x)` for a 1-D spline (implicitly setting `wrt = 0`).
                 *
                 * @tparam Coords Arithmetic argument types.
                 * @param coords Coordinates followed by the differentiation
                 *        axis index (or just `x` in 1-D).
                 * @return First partial derivative.
                 * @throws AmbiguousCoordinates if the argument count is neither
                 *         `dimensions() + 1` nor `1` (in 1-D).
                 */
                template<
                    typename... Coords,
                    std::enable_if_t<
                        ( sizeof...( Coords ) > 0 )
                            && NCPA::types::all_arithmetic_v<Coords...>,
                        int> = 0>
                FloatType eval_df( Coords... coords ) {
                    constexpr size_t N = sizeof...( Coords );
                    std::array<FloatType, N> c {
                        static_cast<FloatType>( coords )...
                    };
                    const size_t nd = this->dimensions();
                    if (N == nd + 1) {
                        size_t wrt = static_cast<size_t>( c[ N - 1 ] );
                        return this->eval_df( c.data(), nd, wrt );
                    } else if (N == 1 && nd == 1) {
                        return this->eval_df( c.data(), 1, 0 );
                    } else {
                        throw _ambiguous_coordinates( 1, "first" );
                    }
                }

                /**
                 * @brief Evaluate a second partial derivative from a
                 *        contiguous coordinate buffer.
                 * @param coords Pointer to an array of @p ndims coordinates.
                 * @param ndims Number of coordinates in @p coords.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @return Second partial derivative
                 *         \f$\partial^2 f / (\partial x_{\text{wrt1}} \partial x_{\text{wrt2}})\f$.
                 * @throws DimensionsDoNotMatch if @p ndims != `dimensions()`.
                 * @throws InvalidDimensions if @p wrt1 or @p wrt2 >=
                 *         `dimensions()`.
                 */
                FloatType eval_ddf( const FloatType *coords, size_t ndims,
                                    size_t wrt1, size_t wrt2 ) {
                    const size_t nd = this->dimensions();
                    if (ndims != nd) {
                        throw DimensionsDoNotMatch(
                            "Expected " + std::to_string( nd )
                            + " coordinates, got "
                            + std::to_string( ndims ) );
                    }
                    this->_check_wrt( wrt1 );
                    this->_check_wrt( wrt2 );
                    std::array<FloatType, max_stack_dims> adj {};
                    std::array<bool, max_stack_dims> clamped {};
                    bool zeroed = false;
                    _adjust_into( coords, nd, adj.data(), clamped.data(),
                                  zeroed );
                    if (zeroed || clamped[ wrt1 ] || clamped[ wrt2 ]) {
                        return FloatType { 0 };
                    }
                    return this->_eval_ddf( adj.data(), wrt1, wrt2 );
                }

                /**
                 * @brief Evaluate a second partial derivative at a coordinate
                 *        vector.
                 * @param x Vector of evaluation coordinates.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @return Second partial derivative.
                 */
                FloatType eval_ddf( const std::vector<FloatType>& x,
                                    size_t wrt1, size_t wrt2 ) {
                    return this->eval_ddf( x.data(), x.size(), wrt1, wrt2 );
                }

                /**
                 * @brief Evaluate a second partial derivative from variadic
                 *        arguments.
                 *
                 * Accepts `(x1, ..., xN, wrt1, wrt2)` for an N-D spline, or
                 * simply `(x)` for a 1-D spline (implicitly setting
                 * `wrt1 = wrt2 = 0`).
                 *
                 * @tparam Coords Arithmetic argument types.
                 * @param coords Coordinates followed by two axis indices (or
                 *        just `x` in 1-D).
                 * @return Second partial derivative.
                 * @throws AmbiguousCoordinates if the argument count is neither
                 *         `dimensions() + 2` nor `1` (in 1-D).
                 */
                template<
                    typename... Coords,
                    std::enable_if_t<
                        ( sizeof...( Coords ) > 0 )
                            && NCPA::types::all_arithmetic_v<Coords...>,
                        int> = 0>
                FloatType eval_ddf( Coords... coords ) {
                    constexpr size_t N = sizeof...( Coords );
                    std::array<FloatType, N> c {
                        static_cast<FloatType>( coords )...
                    };
                    const size_t nd = this->dimensions();
                    if (N == nd + 2) {
                        size_t wrt1 = static_cast<size_t>( c[ N - 2 ] );
                        size_t wrt2 = static_cast<size_t>( c[ N - 1 ] );
                        return this->eval_ddf( c.data(), nd, wrt1, wrt2 );
                    } else if (N == 1 && nd == 1) {
                        return this->eval_ddf( c.data(), 1, 0, 0 );
                    } else {
                        throw _ambiguous_coordinates( 2, "second" );
                    }
                }

                /**
                 * @brief Evaluate a third partial derivative from a contiguous
                 *        coordinate buffer.
                 * @param coords Pointer to an array of @p ndims coordinates.
                 * @param ndims Number of coordinates in @p coords.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @param wrt3 Third zero-based differentiation axis index.
                 * @return Third partial derivative.
                 * @throws DimensionsDoNotMatch if @p ndims != `dimensions()`.
                 * @throws InvalidDimensions if any axis index is out of range.
                 * @throws UnsupportedDerivative if the backend does not
                 *         implement third derivatives.
                 */
                FloatType eval_dddf( const FloatType *coords, size_t ndims,
                                     size_t wrt1, size_t wrt2, size_t wrt3 ) {
                    const size_t nd = this->dimensions();
                    if (ndims != nd) {
                        throw DimensionsDoNotMatch(
                            "Expected " + std::to_string( nd )
                            + " coordinates, got "
                            + std::to_string( ndims ) );
                    }
                    this->_check_wrt( wrt1 );
                    this->_check_wrt( wrt2 );
                    this->_check_wrt( wrt3 );
                    std::array<FloatType, max_stack_dims> adj {};
                    std::array<bool, max_stack_dims> clamped {};
                    bool zeroed = false;
                    _adjust_into( coords, nd, adj.data(), clamped.data(),
                                  zeroed );
                    if (zeroed || clamped[ wrt1 ] || clamped[ wrt2 ]
                        || clamped[ wrt3 ]) {
                        return FloatType { 0 };
                    }
                    return this->_eval_dddf( adj.data(), wrt1, wrt2, wrt3 );
                }

                /**
                 * @brief Evaluate a third partial derivative at a coordinate
                 *        vector.
                 * @param x Vector of evaluation coordinates.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @param wrt3 Third zero-based differentiation axis index.
                 * @return Third partial derivative.
                 */
                FloatType eval_dddf( const std::vector<FloatType>& x,
                                     size_t wrt1, size_t wrt2, size_t wrt3 ) {
                    return this->eval_dddf( x.data(), x.size(), wrt1, wrt2,
                                            wrt3 );
                }

                /**
                 * @brief Evaluate a third partial derivative from variadic
                 *        arguments.
                 *
                 * Accepts `(x1, ..., xN, wrt1, wrt2, wrt3)` for an N-D spline,
                 * or simply `(x)` for a 1-D spline (implicitly setting
                 * `wrt1 = wrt2 = wrt3 = 0`).
                 *
                 * @tparam Coords Arithmetic argument types.
                 * @param coords Coordinates followed by three axis indices (or
                 *        just `x` in 1-D).
                 * @return Third partial derivative.
                 * @throws AmbiguousCoordinates if the argument count is neither
                 *         `dimensions() + 3` nor `1` (in 1-D).
                 */
                template<
                    typename... Coords,
                    std::enable_if_t<
                        ( sizeof...( Coords ) > 0 )
                            && NCPA::types::all_arithmetic_v<Coords...>,
                        int> = 0>
                FloatType eval_dddf( Coords... coords ) {
                    constexpr size_t N = sizeof...( Coords );
                    std::array<FloatType, N> c {
                        static_cast<FloatType>( coords )...
                    };
                    const size_t nd = this->dimensions();
                    if (N == nd + 3) {
                        size_t wrt1 = static_cast<size_t>( c[ N - 3 ] );
                        size_t wrt2 = static_cast<size_t>( c[ N - 2 ] );
                        size_t wrt3 = static_cast<size_t>( c[ N - 1 ] );
                        return this->eval_dddf( c.data(), nd, wrt1, wrt2,
                                                wrt3 );
                    } else if (N == 1 && nd == 1) {
                        return this->eval_dddf( c.data(), 1, 0, 0, 0 );
                    } else {
                        throw _ambiguous_coordinates( 3, "third" );
                    }
                }

                /**
                 * @brief Apply per-axis extrapolation mapping to a coordinate
                 *        vector.
                 * @param c Input coordinate vector.
                 * @return Adjusted coordinate vector mapped into the spline
                 *         domain according to each axis's `extrapolator_type`.
                 * @throws InvalidDimensions if `c.size()` != `dimensions()`.
                 * @throws ExtrapolationForbidden if any out-of-bounds axis uses
                 *         `extrapolator_type::FORBIDDEN`.
                 */
                std::vector<FloatType> adjust_coordinates(
                    std::vector<FloatType> c ) {
                    const size_t nd = this->dimensions();
                    if (c.size() != nd) {
                        throw InvalidDimensions(
                            "Number of coordinates does not match "
                            "dimensions" );
                    }
                    _check_extrapolators();
                    for (size_t i = 0; i < nd; ++i) {
                        c[ i ] = details::extrapolate_coordinate(
                                     _extrapolators[ i ], c[ i ],
                                     this->axis_limits( i ) )
                                     .value;
                    }
                    return c;
                }

                // ---------------------------------------------------------
                // Data population helpers (1D, 2D, 3D)
                // ---------------------------------------------------------

                /**
                 * @brief Populate a 1-D spline from coordinate and value
                 *        containers.
                 * @tparam Container1 1-D indexable container type for @p x
                 *         providing `.size()` and `.at(i)`.
                 * @tparam Container2 1-D indexable container type for @p f
                 *         providing `.size()` and `.at(i)`.
                 * @param x Independent axis coordinates.
                 * @param f Dependent function values.
                 * @throws DimensionsDoNotMatch if `dimensions()` != 1.
                 * @throws InputSizesDoNotMatch if `x.size()` != `f.size()`.
                 */
                template<typename Container1, typename Container2>
                void fill( const Container1& x, const Container2& f ) {
                    this->_require_dimensions( 1 );
                    if (x.size() != f.size()) {
                        throw InputSizesDoNotMatch(
                            "x and f vectors different sizes" );
                    }
                    this->init( x.size() );
                    for (size_t i = 0; i < x.size(); ++i) {
                        this->set_axis_value(
                            0, i, static_cast<FloatType>( x.at( i ) ) );
                        this->set_f_value(
                            i, static_cast<FloatType>( f.at( i ) ) );
                    }
                }

                /**
                 * @brief Populate a 2-D spline from two axis containers and a
                 *        2-D function value grid.
                 * @tparam Container1 1-D indexable container type for axes.
                 * @tparam Container2 2-D grid container supporting either
                 *         `f.at(i, j)` (e.g., `SmartArray<2, T>`) or nested
                 *         `f.at(i).at(j)` (e.g., `std::vector<std::vector<T>>`).
                 * @param x1 Coordinates along axis 0.
                 * @param x2 Coordinates along axis 1.
                 * @param f 2-D grid of dependent function values.
                 * @throws DimensionsDoNotMatch if `dimensions()` != 2.
                 * @throws InputSizesDoNotMatch if @p f dimensions do not match
                 *         `(x1.size(), x2.size())`.
                 */
                template<typename Container1, typename Container2>
                void fill( const Container1& x1, const Container1& x2,
                           const Container2& f ) {
                    this->_require_dimensions( 2 );
                    const size_t n1 = x1.size();
                    const size_t n2 = x2.size();
                    if constexpr (details::has_at_2d<Container2>::value) {
                        if (n1 * n2 != f.size()) {
                            throw InputSizesDoNotMatch(
                                "x and f container sizes do not match" );
                        }
                    } else {
                        if (f.size() != n1) {
                            throw InputSizesDoNotMatch(
                                "x1 and f outer sizes do not match" );
                        }
                        for (size_t i = 0; i < n1; ++i) {
                            if (f.at( i ).size() != n2) {
                                throw InputSizesDoNotMatch(
                                    "x2 and f inner sizes do not match" );
                            }
                        }
                    }
                    this->init( n1, n2 );
                    for (size_t j = 0; j < n2; ++j) {
                        this->set_axis_value(
                            1, j, static_cast<FloatType>( x2.at( j ) ) );
                    }
                    for (size_t i = 0; i < n1; ++i) {
                        this->set_axis_value(
                            0, i, static_cast<FloatType>( x1.at( i ) ) );
                        for (size_t j = 0; j < n2; ++j) {
                            if constexpr (details::has_at_2d<
                                              Container2>::value) {
                                this->set_f_value(
                                    i, j,
                                    static_cast<FloatType>( f.at( i, j ) ) );
                            } else {
                                this->set_f_value(
                                    i, j,
                                    static_cast<FloatType>(
                                        f.at( i ).at( j ) ) );
                            }
                        }
                    }
                }

                /**
                 * @brief Populate a 3-D spline from three axis containers and
                 *        a 3-D function value grid.
                 * @tparam Container1 1-D indexable container type for axes.
                 * @tparam Container2 3-D grid container supporting either
                 *         `f.at(i, j, k)` (e.g., `SmartArray<3, T>`) or nested
                 *         `f.at(i).at(j).at(k)`.
                 * @param x1 Coordinates along axis 0.
                 * @param x2 Coordinates along axis 1.
                 * @param x3 Coordinates along axis 2.
                 * @param f 3-D grid of dependent function values.
                 * @throws DimensionsDoNotMatch if `dimensions()` != 3.
                 * @throws InputSizesDoNotMatch if @p f dimensions do not match
                 *         `(x1.size(), x2.size(), x3.size())`.
                 */
                template<typename Container1, typename Container2>
                void fill( const Container1& x1, const Container1& x2,
                           const Container1& x3, const Container2& f ) {
                    this->_require_dimensions( 3 );
                    const size_t n1 = x1.size();
                    const size_t n2 = x2.size();
                    const size_t n3 = x3.size();
                    if constexpr (details::has_at_3d<Container2>::value) {
                        if (n1 * n2 * n3 != f.size()) {
                            throw InputSizesDoNotMatch(
                                "x and f container sizes do not match" );
                        }
                    } else {
                        if (f.size() != n1) {
                            throw InputSizesDoNotMatch(
                                "x1 and f outer sizes do not match" );
                        }
                        for (size_t i = 0; i < n1; ++i) {
                            if (f.at( i ).size() != n2) {
                                throw InputSizesDoNotMatch(
                                    "x2 and f middle sizes do not match" );
                            }
                            for (size_t j = 0; j < n2; ++j) {
                                if (f.at( i ).at( j ).size() != n3) {
                                    throw InputSizesDoNotMatch(
                                        "x3 and f inner sizes do not match" );
                                }
                            }
                        }
                    }
                    this->init( n1, n2, n3 );
                    for (size_t j = 0; j < n2; ++j) {
                        this->set_axis_value(
                            1, j, static_cast<FloatType>( x2.at( j ) ) );
                    }
                    for (size_t k = 0; k < n3; ++k) {
                        this->set_axis_value(
                            2, k, static_cast<FloatType>( x3.at( k ) ) );
                    }
                    for (size_t i = 0; i < n1; ++i) {
                        this->set_axis_value(
                            0, i, static_cast<FloatType>( x1.at( i ) ) );
                        for (size_t j = 0; j < n2; ++j) {
                            for (size_t k = 0; k < n3; ++k) {
                                if constexpr (details::has_at_3d<
                                                  Container2>::value) {
                                    this->set_f_value(
                                        i, j, k,
                                        static_cast<FloatType>(
                                            f.at( i, j, k ) ) );
                                } else {
                                    this->set_f_value(
                                        i, j, k,
                                        static_cast<FloatType>(
                                            f.at( i ).at( j ).at( k ) ) );
                                }
                            }
                        }
                    }
                }

                /**
                 * @brief Allocate axis and grid storage using variadic
                 *        integral dimension sizes.
                 * @tparam Dims Integral dimension size types.
                 * @param dims Grid point count for each axis.
                 */
                template<
                    typename... Dims,
                    std::enable_if_t<
                        ( sizeof...( Dims ) > 0 )
                            && ( std::is_integral_v<Dims> && ... ),
                        int> = 0>
                void init( Dims... dims ) {
                    this->init( std::vector<size_t> {
                        static_cast<size_t>( dims )... } );
                }

                /**
                 * @brief Set the extrapolation policy uniformly for all axes.
                 * @param extype Extrapolation mode to apply to every axis.
                 */
                void set_extrapolator( extrapolator_type extype ) {
                    _check_extrapolators();
                    for (size_t i = 0; i < this->dimensions(); ++i) {
                        _extrapolators[ i ] = extype;
                    }
                }

                /**
                 * @brief Set the extrapolation policy for a single axis.
                 * @param axis Zero-based axis index.
                 * @param extype Extrapolation mode to apply to @p axis.
                 * @throws InvalidDimensions if @p axis >= `dimensions()`.
                 */
                void set_extrapolator( size_t axis, extrapolator_type extype ) {
                    if (axis >= this->dimensions()) {
                        throw InvalidDimensions(
                            "Axis " + std::to_string( axis )
                            + " out of range for "
                            + std::to_string( this->dimensions() )
                            + "-D interpolator" );
                    }
                    _check_extrapolators();
                    _extrapolators[ axis ] = extype;
                }

                /**
                 * @brief Retrieve the extrapolation policy for an axis.
                 * @param axis Zero-based axis index (defaults to `0`).
                 * @return Configured `extrapolator_type` for @p axis.
                 * @throws InvalidDimensions if @p axis >= `dimensions()`.
                 */
                extrapolator_type extrapolator( size_t axis = 0 ) {
                    if (axis >= this->dimensions()) {
                        throw InvalidDimensions(
                            "Axis " + std::to_string( axis )
                            + " out of range for "
                            + std::to_string( this->dimensions() )
                            + "-D interpolator" );
                    }
                    _check_extrapolators();
                    return _extrapolators[ axis ];
                }

                /**
                 * @brief Set a function value in a 1-D grid.
                 * @param offset Zero-based grid index.
                 * @param val Function value to store.
                 */
                virtual void set_f_value( size_t offset, FloatType val ) {
                    this->set_f_value( std::vector<size_t> { offset }, val );
                }

                /**
                 * @brief Set a function value in a 2-D grid.
                 * @param o1 Zero-based index along axis 0.
                 * @param o2 Zero-based index along axis 1.
                 * @param val Function value to store.
                 */
                virtual void set_f_value( size_t o1, size_t o2,
                                          FloatType val ) {
                    this->set_f_value( std::vector<size_t> { o1, o2 }, val );
                }

                /**
                 * @brief Set a function value in a 3-D grid.
                 * @param o1 Zero-based index along axis 0.
                 * @param o2 Zero-based index along axis 1.
                 * @param o3 Zero-based index along axis 2.
                 * @param val Function value to store.
                 */
                virtual void set_f_value( size_t o1, size_t o2, size_t o3,
                                          FloatType val ) {
                    this->set_f_value( std::vector<size_t> { o1, o2, o3 },
                                       val );
                }

                /**
                 * @brief Swap base state between two `abstract_spline`
                 *        instances.
                 * @param a First spline.
                 * @param b Second spline.
                 */
                friend void swap( abstract_spline<FloatType>& a,
                                  abstract_spline<FloatType>& b ) noexcept {
                    using std::swap;
                    swap( a._extrapolators, b._extrapolators );
                }

            protected:
                abstract_spline( const abstract_spline& )             = default;
                abstract_spline( abstract_spline&& ) noexcept         = default;
                abstract_spline& operator=( const abstract_spline& )  = default;
                abstract_spline& operator=( abstract_spline&& ) noexcept
                    = default;

                /**
                 * @brief Backend hook for evaluating the function value at
                 *        domain-adjusted coordinates.
                 * @param x Pointer to `dimensions()` in-domain coordinates.
                 * @return Evaluated function value.
                 */
                virtual FloatType _eval_f( const FloatType *x ) = 0;

                /**
                 * @brief Backend hook for evaluating a first partial
                 *        derivative at domain-adjusted coordinates.
                 * @param x Pointer to `dimensions()` in-domain coordinates.
                 * @param wrt Zero-based differentiation axis index.
                 * @return Evaluated first partial derivative.
                 */
                virtual FloatType _eval_df( const FloatType *x, size_t wrt )
                    = 0;

                /**
                 * @brief Backend hook for evaluating a second partial
                 *        derivative at domain-adjusted coordinates.
                 * @param x Pointer to `dimensions()` in-domain coordinates.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @return Evaluated second partial derivative.
                 */
                virtual FloatType _eval_ddf( const FloatType *x, size_t wrt1,
                                             size_t wrt2 )
                    = 0;

                /**
                 * @brief Backend hook for evaluating a third partial
                 *        derivative at domain-adjusted coordinates.
                 * @param x Pointer to `dimensions()` in-domain coordinates.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @param wrt3 Third zero-based differentiation axis index.
                 * @return Evaluated third partial derivative.
                 */
                virtual FloatType _eval_dddf( const FloatType *x, size_t wrt1,
                                              size_t wrt2, size_t wrt3 )
                    = 0;

                std::vector<extrapolator_type> _extrapolators;

                void _adjust_into( const FloatType *coords, size_t nd,
                                   FloatType *out, bool *clamped,
                                   bool& zeroed ) {
                    _check_extrapolators();
                    zeroed = false;
                    for (size_t i = 0; i < nd; ++i) {
                        auto r = details::extrapolate_coordinate(
                            _extrapolators[ i ], coords[ i ],
                            this->axis_limits( i ) );
                        out[ i ]     = r.value;
                        clamped[ i ] = r.clamped;
                        if (r.zeroed) {
                            zeroed = true;
                        }
                    }
                }

                AmbiguousCoordinates _ambiguous_coordinates(
                    size_t derivnum, const std::string& derivname ) const {
                    std::ostringstream oss;
                    oss << "Expected ";
                    if (this->dimensions() == 1) {
                        oss << "1 or ";
                    }
                    oss << this->dimensions() + derivnum << " arguments for "
                        << derivname << " derivative: ("
                        << _num_list( "x", this->dimensions() ) << ","
                        << _num_list( "wrt", derivnum ) << ")";
                    if (this->dimensions() == 1) {
                        oss << " or (x1) assuming wrt == 0";
                    }
                    oss << ".";
                    return AmbiguousCoordinates( oss.str() );
                }

                template<typename T>
                void _check_dimensions( const std::vector<T>& x ) const {
                    if (x.size() != this->dimensions()) {
                        throw DimensionsDoNotMatch(
                            "Expected " + std::to_string( this->dimensions() )
                            + " coordinates, got "
                            + std::to_string( x.size() ) );
                    }
                }

                void _require_dimensions( size_t expected ) const {
                    if (expected != this->dimensions()) {
                        throw DimensionsDoNotMatch(
                            "Expected " + std::to_string( this->dimensions() )
                            + "-D call, got " + std::to_string( expected )
                            + "-D" );
                    }
                }

                void _check_extrapolators() {
                    if (_extrapolators.size() != this->dimensions()) {
                        _extrapolators = this->default_extrapolators();
                    }
                }

                void _check_wrt( size_t n ) const {
                    if (n >= this->dimensions()) {
                        throw InvalidDimensions(
                            "Cannot differentiate by invalid dimension "
                            + std::to_string( n ) );
                    }
                }

                static std::string _num_list( const std::string& base,
                                              size_t n ) {
                    std::ostringstream oss;
                    for (size_t i = 0; i < n; ++i) {
                        if (i > 0) {
                            oss << ",";
                        }
                        oss << base << ( i + 1 );
                    }
                    return oss.str();
                }
        };

        /**
         * @brief Fixed-dimension storage base class for 1D, 2D, and 3D spline
         *        engines.
         *
         * Stores axis coordinate vectors and either a `std::vector<FloatType>`
         * (for `N == 1`) or `NCPA::arrays::SmartArray<N, FloatType>` (for
         * `N == 2, 3`) of dependent function values, implementing the standard
         * storage-management virtual methods of `abstract_spline<FloatType>`.
         *
         * @tparam N Number of spatial dimensions (must be 1, 2, or 3).
         * @tparam FloatType Floating-point scalar type.
         */
        template<size_t N, typename FloatType>
        class spline_nd : public abstract_spline<FloatType> {
                static_assert( N >= 1 && N <= 3,
                               "spline_nd supports 1D, 2D, and 3D splines" );

            public:
                /** @brief Polymorphic base spline type. */
                using parent_t = abstract_spline<FloatType>;
                /** @brief Storage type for a single coordinate axis. */
                using AxesType = std::vector<FloatType>;
                /** @brief Storage type for dependent function values (`std::vector` in 1D, `SmartArray<N>` in 2D/3D). */
                using FType
                    = std::conditional_t<N == 1, std::vector<FloatType>,
                                         NCPA::arrays::SmartArray<N, FloatType>>;

                using parent_t::init;
                using parent_t::set_f_value;

                /** @brief Default constructor. */
                spline_nd()                                 = default;
                /** @brief Default copy constructor. */
                spline_nd( const spline_nd& )               = default;
                /** @brief Default move constructor. */
                spline_nd( spline_nd&& ) noexcept           = default;
                /** @brief Default copy assignment operator. */
                spline_nd& operator=( const spline_nd& )    = default;
                /** @brief Default move assignment operator. */
                spline_nd& operator=( spline_nd&& ) noexcept = default;
                /** @brief Default virtual destructor. */
                ~spline_nd() override                       = default;

                /**
                 * @brief Swap two `spline_nd` instances.
                 * @param a First spline.
                 * @param b Second spline.
                 */
                friend void swap( spline_nd<N, FloatType>& a,
                                  spline_nd<N, FloatType>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<parent_t&>( a ),
                          static_cast<parent_t&>( b ) );
                    swap( a._axes, b._axes );
                    swap( a._f_vals, b._f_vals );
                }

                /**
                 * @brief Return the fixed spatial dimensionality `N`.
                 * @return `N`.
                 */
                size_t dimensions() const override { return N; }

                /**
                 * @brief Mutable accessor for the coordinate vector of axis
                 *        @p n.
                 * @param n Zero-based axis index (`0 <= n < N`).
                 * @return Reference to the axis coordinate vector.
                 * @throws InvalidDimensions if `n >= N`.
                 */
                AxesType& axes( size_t n ) {
                    if (n >= N) {
                        throw InvalidDimensions(
                            "Axis " + std::to_string( n ) + " too large for "
                            + std::to_string( N ) + "-D interpolator" );
                    }
                    return _axes[ n ];
                }

                /**
                 * @brief Const accessor for the coordinate vector of axis
                 *        @p n.
                 * @param n Zero-based axis index (`0 <= n < N`).
                 * @return Const reference to the axis coordinate vector.
                 * @throws InvalidDimensions if `n >= N`.
                 */
                const AxesType& axes( size_t n ) const {
                    if (n >= N) {
                        throw InvalidDimensions(
                            "Axis " + std::to_string( n ) + " too large for "
                            + std::to_string( N ) + "-D interpolator" );
                    }
                    return _axes[ n ];
                }

                /**
                 * @brief Mutable accessor for the dependent function value
                 *        grid.
                 * @return Reference to the underlying `FType` storage.
                 */
                FType& f() noexcept { return _f_vals; }

                /**
                 * @brief Const accessor for the dependent function value grid.
                 * @return Const reference to the underlying `FType` storage.
                 */
                const FType& f() const noexcept { return _f_vals; }

                /** @brief Clear all stored axes and function values. */
                void clear() override {
                    for (auto& ax : _axes) {
                        ax.clear();
                    }
                    _f_vals.clear();
                }

                /**
                 * @brief Resize all axes and the dependent value grid to match
                 *        @p dims.
                 * @param dims Vector of length `N` specifying axis sizes.
                 * @throws DimensionsDoNotMatch if `dims.size() != N`.
                 */
                void init( std::vector<size_t> dims ) override {
                    this->_check_dimensions( dims );
                    for (size_t i = 0; i < N; ++i) {
                        _axes[ i ].resize( dims[ i ] );
                    }
                    if constexpr (N == 1) {
                        _f_vals.resize( dims[ 0 ] );
                    } else {
                        _f_vals.resize( dims );
                    }
                }

                /**
                 * @brief Set a single coordinate value along an axis.
                 * @param axnum Zero-based axis index.
                 * @param index Zero-based point index along @p axnum.
                 * @param val Coordinate value to store.
                 */
                void set_axis_value( size_t axnum, size_t index,
                                     FloatType val ) override {
                    this->axes( axnum ).at( index ) = val;
                }

                /**
                 * @brief Set a function value using a multi-index offset
                 *        vector.
                 * @param offsets Vector of `N` zero-based grid indices.
                 * @param val Function value to store.
                 * @throws DimensionsDoNotMatch if `offsets.size() != N`.
                 */
                void set_f_value( const std::vector<size_t>& offsets,
                                  FloatType val ) override {
                    this->_check_dimensions( offsets );
                    if constexpr (N == 1) {
                        _f_vals.at( offsets[ 0 ] ) = val;
                    } else if constexpr (N == 2) {
                        _f_vals.at( offsets[ 0 ], offsets[ 1 ] ) = val;
                    } else {
                        _f_vals.at( offsets[ 0 ], offsets[ 1 ],
                                    offsets[ 2 ] ) = val;
                    }
                }

                /**
                 * @brief Set a 1-D grid function value.
                 * @param offset Zero-based index along axis 0.
                 * @param val Function value to store.
                 * @throws DimensionsDoNotMatch if `N != 1`.
                 */
                void set_f_value( size_t offset, FloatType val ) override {
                    if constexpr (N == 1) {
                        _f_vals.at( offset ) = val;
                    } else {
                        throw DimensionsDoNotMatch(
                            "1-D set_f_value called on "
                            + std::to_string( N ) + "-D spline" );
                    }
                }

                /**
                 * @brief Set a 2-D grid function value.
                 * @param o1 Zero-based index along axis 0.
                 * @param o2 Zero-based index along axis 1.
                 * @param val Function value to store.
                 * @throws DimensionsDoNotMatch if `N != 2`.
                 */
                void set_f_value( size_t o1, size_t o2,
                                  FloatType val ) override {
                    if constexpr (N == 2) {
                        _f_vals.at( o1, o2 ) = val;
                    } else {
                        throw DimensionsDoNotMatch(
                            "2-D set_f_value called on "
                            + std::to_string( N ) + "-D spline" );
                    }
                }

                /**
                 * @brief Set a 3-D grid function value.
                 * @param o1 Zero-based index along axis 0.
                 * @param o2 Zero-based index along axis 1.
                 * @param o3 Zero-based index along axis 2.
                 * @param val Function value to store.
                 * @throws DimensionsDoNotMatch if `N != 3`.
                 */
                void set_f_value( size_t o1, size_t o2, size_t o3,
                                  FloatType val ) override {
                    if constexpr (N == 3) {
                        _f_vals.at( o1, o2, o3 ) = val;
                    } else {
                        throw DimensionsDoNotMatch(
                            "3-D set_f_value called on "
                            + std::to_string( N ) + "-D spline" );
                    }
                }

                /**
                 * @brief Return the `{front, back}` bounds of axis @p axis.
                 * @param axis Zero-based axis index.
                 * @return Pair `{min_coord, max_coord}`.
                 * @throws InvalidDimensions if `axis >= N`.
                 * @throws InterpolatorNotReady if the axis is empty.
                 */
                std::pair<FloatType, FloatType> axis_limits(
                    size_t axis ) const override {
                    const auto& ax = this->axes( axis );
                    if (ax.empty()) {
                        throw InterpolatorNotReady(
                            "Axis " + std::to_string( axis )
                            + " has not been populated" );
                    }
                    return { ax.front(), ax.back() };
                }

                /**
                 * @brief Return the total number of grid points across all
                 *        axes.
                 * @return Product of all `N` axis lengths, or `0` if any axis
                 *         is empty.
                 */
                size_t size() const override {
                    size_t n = 1;
                    for (const auto& ax : _axes) {
                        if (ax.empty()) {
                            return 0;
                        }
                        n *= ax.size();
                    }
                    return n;
                }

            protected:
                std::array<AxesType, N> _axes;
                FType _f_vals;
        };

        /**
         * @brief Convenience alias for a 1-D fixed-dimension spline base.
         * @tparam FloatType Floating-point scalar type.
         */
        template<typename FloatType>
        using spline1d = spline_nd<1, FloatType>;

        /**
         * @brief Convenience alias for a 2-D fixed-dimension spline base.
         * @tparam FloatType Floating-point scalar type.
         */
        template<typename FloatType>
        using spline2d = spline_nd<2, FloatType>;

        /**
         * @brief Convenience alias for a 3-D fixed-dimension spline base.
         * @tparam FloatType Floating-point scalar type.
         */
        template<typename FloatType>
        using spline3d = spline_nd<3, FloatType>;
    }  // namespace interpolation
}  // namespace NCPA

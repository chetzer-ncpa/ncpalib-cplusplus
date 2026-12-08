/**
 * @file NCPA/interpolation/Interpolator.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Dimension-agnostic value-semantic interface for 1D, 2D, and 3D
 *        real and complex interpolation.
 *
 * Defines `NCPA::interpolation::Interpolator<T>` for floating-point types
 * (`double`, `float`, etc.) and `std::complex<FloatType>`. Wraps one (real) or
 * two (complex) `abstract_spline<FloatType>` engines with deep-copy value
 * semantics, uniform `fill()` / `ready()` / `eval_f()` / `eval_df()` /
 * `eval_ddf()` / `eval_dddf()` entry points, and per-axis extrapolation
 * control without requiring pointer notation.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 *
 * using namespace NCPA::interpolation;
 *
 * // 1D real cubic interpolation:
 * Interpolator<double> interp1d( interpolator_type_t::LANL_CUBIC );
 * interp1d.fill( x, f );
 * interp1d.set_extrapolator( extrapolator_type::CONSTANT );
 * interp1d.ready();
 * double val   = interp1d.eval_f( 1.25 );
 * double slope = interp1d.eval_df( 1.25 );
 *
 * // 2D real bicubic interpolation:
 * Interpolator<double> interp2d( interpolator_type_t::LANL_BICUBIC_2D );
 * interp2d.fill( x_axis, y_axis, f_grid_2d );
 * interp2d.ready();
 * double fxy  = interp2d.eval_f( 1.2, 3.4 );
 * double dfdy = interp2d.eval_df( 1.2, 3.4, 1 );
 *
 * // 1D complex interpolation (internally pairs two real engines):
 * Interpolator<std::complex<double>> cinterp( interpolator_type_t::LANL_LINEAR );
 * cinterp.fill( x, f_complex );
 * cinterp.ready();
 * std::complex<double> cval = cinterp.eval_f( 1.25 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/interpolation/builders.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/types.hpp"

#include <complex>
#include <cstddef>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace interpolation {

        namespace details {
            template<typename T, typename = void>
            struct scalar_element_type {
                using type = T;
            };

            template<typename T>
            struct scalar_element_type<
                T, std::void_t<typename T::value_type>> {
                using type
                    = typename scalar_element_type<typename T::value_type>::type;
            };

            template<typename T>
            struct scalar_element_type<
                std::complex<T>, void> {
                using type = std::complex<T>;
            };

            template<typename Container>
            inline constexpr bool is_complex_container_v
                = NCPA::types::is_complex_v<
                    typename scalar_element_type<std::decay_t<Container>>::type>;
        }  // namespace details

        /**
         * @brief Value-semantic interpolator wrapper for real floating-point
         *        scalar types.
         *
         * Owns a polymorphic `abstract_spline<FloatType>` engine and forwards
         * grid population, initialization, extrapolation configuration, and
         * evaluation requests while supporting deep copying and move semantics.
         *
         * @tparam FloatType Real floating-point scalar type (e.g. `float`,
         *         `double`, `long double`).
         */
        template<typename FloatType>
        class Interpolator<
            FloatType,
            std::enable_if_t<std::is_floating_point_v<FloatType>>> {
                friend class Interpolator<std::complex<FloatType>>;

            public:
                /** @brief Value type returned by evaluation methods. */
                using value_type = FloatType;

                /** @brief Default-construct an empty (null-engine) interpolator. */
                Interpolator() = default;

                /**
                 * @brief Construct an interpolator backed by the requested
                 *        algorithm via `NewInterpolatorFactory`.
                 * @param interptype Interpolator algorithm identifier.
                 * @throws UnsupportedInterpolator if @p interptype is
                 *         unrecognized or disabled.
                 */
                explicit Interpolator( interpolator_type_t interptype ) :
                    _spline {
                        NewInterpolatorFactory::build<FloatType>( interptype )
                    } {}

                /**
                 * @brief Construct by taking ownership of a spline engine
                 *        pointer.
                 * @param spline Owning pointer to a concrete spline engine.
                 */
                explicit Interpolator(
                    std::unique_ptr<abstract_spline<FloatType>> spline ) :
                    _spline { std::move( spline ) } {}

                /**
                 * @brief Construct by cloning the engine owned by a smart
                 *        pointer.
                 * @param spline Pointer to the engine to clone (may be null).
                 */
                explicit Interpolator(
                    const std::unique_ptr<abstract_spline<FloatType>>& spline )
                    :
                    _spline { spline ? spline->clone() : nullptr } {}

                /**
                 * @brief Construct by cloning a spline engine reference.
                 * @param spline Spline engine to clone.
                 */
                explicit Interpolator(
                    const abstract_spline<FloatType>& spline ) :
                    _spline { spline.clone() } {}

                /**
                 * @brief Deep-copy constructor.
                 * @param other Interpolator to copy.
                 */
                Interpolator( const Interpolator<FloatType>& other ) :
                    _spline { other._spline ? other._spline->clone()
                                            : nullptr } {}

                /**
                 * @brief Move constructor.
                 * @param other Interpolator to move from.
                 */
                Interpolator( Interpolator&& other ) noexcept = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Interpolator to assign from.
                 * @return Reference to `*this`.
                 */
                Interpolator<FloatType>& operator=(
                    Interpolator<FloatType> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Swap two real `Interpolator` instances.
                 * @param a First interpolator.
                 * @param b Second interpolator.
                 */
                friend void swap( Interpolator<FloatType>& a,
                                  Interpolator<FloatType>& b ) noexcept {
                    using std::swap;
                    swap( a._spline, b._spline );
                }

                /**
                 * @brief Check whether an underlying spline engine is present.
                 * @return `true` if the internal engine is non-null, `false`
                 *         otherwise.
                 */
                explicit operator bool() const noexcept {
                    return static_cast<bool>( _spline );
                }

                /** @brief Clear all data stored in the underlying engine. */
                void clear() {
                    if (_spline) {
                        _spline->clear();
                    }
                }

                /**
                 * @brief Return the spatial dimensionality of the engine.
                 * @return Dimensionality (1, 2, or 3), or `0` if empty.
                 */
                size_t dimensions() const {
                    return _spline ? _spline->dimensions() : 0;
                }

                /**
                 * @brief Return the total number of grid points stored.
                 * @return Grid point count, or `0` if empty or uninitialized.
                 */
                size_t size() const { return _spline ? _spline->size() : 0; }

                /**
                 * @brief Evaluate the interpolated function value.
                 * @tparam Coords Argument types forwarded to
                 *         `abstract_spline::eval_f()`.
                 * @param coords Coordinate arguments (variadic scalars,
                 *        `std::vector`, or pointer + count).
                 * @return Interpolated function value.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                template<typename... Coords>
                FloatType eval_f( Coords&&... coords ) {
                    _check_spline();
                    return _spline->eval_f( std::forward<Coords>( coords )... );
                }

                /**
                 * @brief Evaluate a first partial derivative.
                 * @tparam Coords Argument types forwarded to
                 *         `abstract_spline::eval_df()`.
                 * @param coords Coordinates and differentiation axis index.
                 * @return First partial derivative.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                template<typename... Coords>
                FloatType eval_df( Coords&&... coords ) {
                    _check_spline();
                    return _spline->eval_df(
                        std::forward<Coords>( coords )... );
                }

                /**
                 * @brief Evaluate a second partial derivative.
                 * @tparam Coords Argument types forwarded to
                 *         `abstract_spline::eval_ddf()`.
                 * @param coords Coordinates and differentiation axis indices.
                 * @return Second partial derivative.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                template<typename... Coords>
                FloatType eval_ddf( Coords&&... coords ) {
                    _check_spline();
                    return _spline->eval_ddf(
                        std::forward<Coords>( coords )... );
                }

                /**
                 * @brief Evaluate a third partial derivative.
                 * @tparam Coords Argument types forwarded to
                 *         `abstract_spline::eval_dddf()`.
                 * @param coords Coordinates and differentiation axis indices.
                 * @return Third partial derivative.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                template<typename... Coords>
                FloatType eval_dddf( Coords&&... coords ) {
                    _check_spline();
                    return _spline->eval_dddf(
                        std::forward<Coords>( coords )... );
                }

                /**
                 * @brief Populate a 1-D interpolator from axis and value
                 *        containers.
                 * @tparam Container1 1-D container type for @p x.
                 * @tparam Container2 1-D container type for @p f.
                 * @param x Independent axis coordinates.
                 * @param f Dependent function values.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                template<typename Container1, typename Container2>
                void fill( const Container1& x, const Container2& f ) {
                    _check_spline();
                    _spline->fill( x, f );
                }

                /**
                 * @brief Populate a 2-D interpolator from axis containers and
                 *        a 2-D grid.
                 * @tparam Container1 1-D container type for axes.
                 * @tparam Container2 2-D grid container type for @p f.
                 * @param x1 Coordinates along axis 0.
                 * @param x2 Coordinates along axis 1.
                 * @param f 2-D grid of dependent values.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                template<typename Container1, typename Container2>
                void fill( const Container1& x1, const Container1& x2,
                           const Container2& f ) {
                    _check_spline();
                    _spline->fill( x1, x2, f );
                }

                /**
                 * @brief Populate a 3-D interpolator from axis containers and
                 *        a 3-D grid.
                 * @tparam Container1 1-D container type for axes.
                 * @tparam Container2 3-D grid container type for @p f.
                 * @param x1 Coordinates along axis 0.
                 * @param x2 Coordinates along axis 1.
                 * @param x3 Coordinates along axis 2.
                 * @param f 3-D grid of dependent values.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                template<typename Container1, typename Container2>
                void fill( const Container1& x1, const Container1& x2,
                           const Container1& x3, const Container2& f ) {
                    _check_spline();
                    _spline->fill( x1, x2, x3, f );
                }

                /**
                 * @brief Initialize grid dimensions from a vector of sizes.
                 * @param dims Number of grid points along each axis.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                void init( std::vector<size_t> dims ) {
                    _check_spline();
                    _spline->init( std::move( dims ) );
                }

                /**
                 * @brief Initialize grid dimensions from variadic integral
                 *        sizes.
                 * @tparam Dims Integral dimension size types.
                 * @param dims Number of grid points along each axis.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                template<typename... Dims,
                         std::enable_if_t<
                             ( sizeof...( Dims ) > 0 )
                                 && ( std::is_integral_v<Dims> && ... ),
                             int> = 0>
                void init( Dims... dims ) {
                    this->init( std::vector<size_t> {
                        static_cast<size_t>( dims )... } );
                }

                /**
                 * @brief Return the underlying interpolator algorithm type.
                 * @return Enumerated `interpolator_type_t`.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                interpolator_type_t interptype() const {
                    _check_spline();
                    return _spline->interptype();
                }

                /**
                 * @brief Return the `[min, max]` coordinate bounds of an axis.
                 * @param axis Zero-based axis index.
                 * @return Pair `{min_coord, max_coord}`.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                std::pair<FloatType, FloatType> axis_limits(
                    size_t axis ) const {
                    _check_spline();
                    return _spline->axis_limits( axis );
                }

                /**
                 * @brief Return coordinate `[min, max]` bounds for all axes.
                 * @return Vector of `{min, max}` pairs.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                std::vector<std::pair<FloatType, FloatType>> limits() const {
                    _check_spline();
                    return _spline->limits();
                }

                /**
                 * @brief Finalize the underlying engine and precompute spline
                 *        coefficients.
                 * @throws InterpolatorNotReady if the engine is null or data
                 *         have not been populated.
                 */
                void ready() {
                    _check_spline();
                    _spline->ready();
                }

                /**
                 * @brief Set the extrapolation policy uniformly for all axes.
                 * @param extype Extrapolation policy.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                void set_extrapolator( extrapolator_type extype ) {
                    _check_spline();
                    _spline->set_extrapolator( extype );
                }

                /**
                 * @brief Set the extrapolation policy for a specific axis.
                 * @param axis Zero-based axis index.
                 * @param extype Extrapolation policy.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                void set_extrapolator( size_t axis, extrapolator_type extype ) {
                    _check_spline();
                    _spline->set_extrapolator( axis, extype );
                }

                /**
                 * @brief Query the extrapolation policy for an axis.
                 * @param axis Zero-based axis index (defaults to `0`).
                 * @return Configured `extrapolator_type` for @p axis.
                 * @throws InterpolatorNotReady if the engine is null.
                 */
                extrapolator_type extrapolator( size_t axis = 0 ) {
                    _check_spline();
                    return _spline->extrapolator( axis );
                }

            protected:
                std::unique_ptr<abstract_spline<FloatType>> _spline;

                void _check_spline() const {
                    if (!_spline) {
                        throw InterpolatorNotReady(
                            "Interpolator engine is null" );
                    }
                }
        };

        /**
         * @brief Value-semantic interpolator specialization for
         *        `std::complex` scalar types.
         *
         * Pairs two independent real `abstract_spline<FloatType>` engines
         * (for real and imaginary components) and exposes the same unified
         * `fill()`, `ready()`, and `eval_*()` interface, supporting both
         * complex-valued containers and separate real/imaginary container
         * pairs.
         *
         * @tparam ComplexType Complex scalar type (`std::complex<FloatType>`).
         */
        template<typename ComplexType>
        class Interpolator<
            ComplexType,
            std::enable_if_t<NCPA::types::is_complex_v<ComplexType>>> {
                using FloatType = typename ComplexType::value_type;

            public:
                /** @brief Complex value type returned by evaluation methods. */
                using value_type = ComplexType;

                /** @brief Default-construct an empty complex interpolator. */
                Interpolator() = default;

                /**
                 * @brief Construct a complex interpolator by creating real and
                 *        imaginary engines of the requested type.
                 * @param interptype Interpolator algorithm identifier.
                 * @throws UnsupportedInterpolator if @p interptype is
                 *         unrecognized or disabled.
                 */
                explicit Interpolator( interpolator_type_t interptype ) :
                    _rspline {
                        NewInterpolatorFactory::build<FloatType>( interptype )
                    },
                    _ispline {
                        NewInterpolatorFactory::build<FloatType>( interptype )
                    } {}

                /**
                 * @brief Construct by taking ownership of separate real and
                 *        imaginary spline engines.
                 * @param rspline Owning pointer to the real-part engine.
                 * @param ispline Owning pointer to the imaginary-part engine.
                 */
                Interpolator(
                    std::unique_ptr<abstract_spline<FloatType>> rspline,
                    std::unique_ptr<abstract_spline<FloatType>> ispline ) :
                    _rspline { std::move( rspline ) },
                    _ispline { std::move( ispline ) } {}

                /**
                 * @brief Construct by cloning separate real and imaginary
                 *        spline engine pointers.
                 * @param rspline Real-part engine pointer to clone (may be null).
                 * @param ispline Imaginary-part engine pointer to clone (may be null).
                 */
                Interpolator(
                    const std::unique_ptr<abstract_spline<FloatType>>& rspline,
                    const std::unique_ptr<abstract_spline<FloatType>>& ispline )
                    :
                    _rspline { rspline ? rspline->clone() : nullptr },
                    _ispline { ispline ? ispline->clone() : nullptr } {}

                /**
                 * @brief Deep-copy constructor.
                 * @param other Complex interpolator to copy.
                 */
                Interpolator( const Interpolator<ComplexType>& other ) :
                    _rspline { other._rspline ? other._rspline->clone()
                                              : nullptr },
                    _ispline { other._ispline ? other._ispline->clone()
                                              : nullptr } {}

                /**
                 * @brief Construct a complex interpolator with zero imaginary
                 *        part from a real `Interpolator<FloatType>`.
                 * @param other Real interpolator to clone as the real part.
                 */
                explicit Interpolator( const Interpolator<FloatType>& other ) :
                    _rspline { other._spline ? other._spline->clone()
                                             : nullptr },
                    _ispline { nullptr } {}

                /**
                 * @brief Construct from two real `Interpolator<FloatType>`
                 *        instances representing real and imaginary parts.
                 * @param other_r Interpolator for the real part.
                 * @param other_i Interpolator for the imaginary part.
                 */
                Interpolator( const Interpolator<FloatType>& other_r,
                              const Interpolator<FloatType>& other_i ) :
                    _rspline { other_r._spline ? other_r._spline->clone()
                                               : nullptr },
                    _ispline { other_i._spline ? other_i._spline->clone()
                                               : nullptr } {}

                /**
                 * @brief Move constructor.
                 * @param other Complex interpolator to move from.
                 */
                Interpolator( Interpolator&& other ) noexcept = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Complex interpolator to assign from.
                 * @return Reference to `*this`.
                 */
                Interpolator<ComplexType>& operator=(
                    Interpolator<ComplexType> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Swap two complex `Interpolator` instances.
                 * @param a First interpolator.
                 * @param b Second interpolator.
                 */
                friend void swap( Interpolator<ComplexType>& a,
                                  Interpolator<ComplexType>& b ) noexcept {
                    using std::swap;
                    swap( a._rspline, b._rspline );
                    swap( a._ispline, b._ispline );
                }

                /**
                 * @brief Check whether the real-part spline engine is non-null.
                 * @return `true` if the real engine is present, `false`
                 *         otherwise.
                 */
                explicit operator bool() const noexcept {
                    return static_cast<bool>( _rspline );
                }

                /** @brief Clear both real and imaginary engines. */
                void clear() {
                    if (_rspline) {
                        _rspline->clear();
                    }
                    if (_ispline) {
                        _ispline->clear();
                    }
                }

                /**
                 * @brief Return the spatial dimensionality of the engine.
                 * @return Dimensionality (1, 2, or 3), or `0` if empty.
                 */
                size_t dimensions() const {
                    return _rspline ? _rspline->dimensions() : 0;
                }

                /**
                 * @brief Return the total number of grid points stored.
                 * @return Grid point count, or `0` if empty or uninitialized.
                 */
                size_t size() const { return _rspline ? _rspline->size() : 0; }

                // 1D fill: real + imag containers

                /**
                 * @brief Populate a 1-D complex interpolator from separate
                 *        real and imaginary value containers.
                 * @tparam Container1 1-D coordinate container type.
                 * @tparam Container2 1-D real scalar container type.
                 * @param x Independent axis coordinates.
                 * @param fr Real parts of dependent values.
                 * @param fi Imaginary parts of dependent values.
                 * @throws InterpolatorNotReady if either engine is null.
                 */
                template<
                    typename Container1, typename Container2,
                    std::enable_if_t<
                        !details::is_complex_container_v<Container2>, int> = 0>
                void fill( const Container1& x, const Container2& fr,
                           const Container2& fi ) {
                    _check_rspline();
                    _check_ispline();
                    _rspline->fill( x, fr );
                    _ispline->fill( x, fi );
                }

                // 1D fill: complex container

                /**
                 * @brief Populate a 1-D complex interpolator from a container
                 *        of complex values.
                 * @tparam Container1 1-D coordinate container type.
                 * @tparam Container2 1-D complex value container type.
                 * @param x Independent axis coordinates.
                 * @param f Complex dependent function values.
                 * @throws InterpolatorNotReady if either engine is null.
                 */
                template<
                    typename Container1, typename Container2,
                    std::enable_if_t<
                        details::is_complex_container_v<Container2>, int> = 0>
                void fill( const Container1& x, const Container2& f ) {
                    _check_rspline();
                    _check_ispline();
                    const size_t n = f.size();
                    std::vector<FloatType> rvec, ivec;
                    rvec.reserve( n );
                    ivec.reserve( n );
                    for (size_t i = 0; i < n; ++i) {
                        const auto& val = f.at( i );
                        rvec.push_back( static_cast<FloatType>( val.real() ) );
                        ivec.push_back( static_cast<FloatType>( val.imag() ) );
                    }
                    _rspline->fill( x, rvec );
                    _ispline->fill( x, ivec );
                }

                // 2D fill: real + imag containers

                /**
                 * @brief Populate a 2-D complex interpolator from separate
                 *        real and imaginary 2-D value grids.
                 * @tparam Container1 1-D axis container type.
                 * @tparam Container2 2-D real grid container type.
                 * @param x1 Coordinates along axis 0.
                 * @param x2 Coordinates along axis 1.
                 * @param fr 2-D grid of real parts.
                 * @param fi 2-D grid of imaginary parts.
                 * @throws InterpolatorNotReady if either engine is null.
                 */
                template<
                    typename Container1, typename Container2,
                    std::enable_if_t<
                        !details::is_complex_container_v<Container2>, int> = 0>
                void fill( const Container1& x1, const Container1& x2,
                           const Container2& fr, const Container2& fi ) {
                    _check_rspline();
                    _check_ispline();
                    _rspline->fill( x1, x2, fr );
                    _ispline->fill( x1, x2, fi );
                }

                // 2D fill: complex container (SmartArray<2>, SmartVector, or
                // nested std::vector)

                /**
                 * @brief Populate a 2-D complex interpolator from a 2-D grid
                 *        of complex values.
                 * @tparam Container1 1-D axis container type.
                 * @tparam Container2 2-D complex grid container type
                 *         (`SmartArray<2>`, nested `std::vector`, etc.).
                 * @param x1 Coordinates along axis 0.
                 * @param x2 Coordinates along axis 1.
                 * @param f 2-D grid of complex function values.
                 * @throws InterpolatorNotReady if either engine is null.
                 */
                template<
                    typename Container1, typename Container2,
                    std::enable_if_t<
                        details::is_complex_container_v<Container2>, int> = 0>
                void fill( const Container1& x1, const Container1& x2,
                           const Container2& f ) {
                    _check_rspline();
                    _check_ispline();
                    const size_t n1 = x1.size();
                    const size_t n2 = x2.size();
                    NCPA::arrays::SmartArray<2, FloatType> rgrid( n1, n2 );
                    NCPA::arrays::SmartArray<2, FloatType> igrid( n1, n2 );
                    for (size_t i = 0; i < n1; ++i) {
                        for (size_t j = 0; j < n2; ++j) {
                            if constexpr (details::has_at_2d<
                                              Container2>::value) {
                                const auto& val    = f.at( i, j );
                                rgrid.at( i, j )
                                    = static_cast<FloatType>( val.real() );
                                igrid.at( i, j )
                                    = static_cast<FloatType>( val.imag() );
                            } else {
                                const auto& val    = f.at( i ).at( j );
                                rgrid.at( i, j )
                                    = static_cast<FloatType>( val.real() );
                                igrid.at( i, j )
                                    = static_cast<FloatType>( val.imag() );
                            }
                        }
                    }
                    _rspline->fill( x1, x2, rgrid );
                    _ispline->fill( x1, x2, igrid );
                }

                // 3D fill: real + imag containers

                /**
                 * @brief Populate a 3-D complex interpolator from separate
                 *        real and imaginary 3-D value grids.
                 * @tparam Container1 1-D axis container type.
                 * @tparam Container2 3-D real grid container type.
                 * @param x1 Coordinates along axis 0.
                 * @param x2 Coordinates along axis 1.
                 * @param x3 Coordinates along axis 2.
                 * @param fr 3-D grid of real parts.
                 * @param fi 3-D grid of imaginary parts.
                 * @throws InterpolatorNotReady if either engine is null.
                 */
                template<
                    typename Container1, typename Container2,
                    std::enable_if_t<
                        !details::is_complex_container_v<Container2>, int> = 0>
                void fill( const Container1& x1, const Container1& x2,
                           const Container1& x3, const Container2& fr,
                           const Container2& fi ) {
                    _check_rspline();
                    _check_ispline();
                    _rspline->fill( x1, x2, x3, fr );
                    _ispline->fill( x1, x2, x3, fi );
                }

                // 3D fill: complex container (SmartArray<3>, SmartVector, or
                // nested std::vector)

                /**
                 * @brief Populate a 3-D complex interpolator from a 3-D grid
                 *        of complex values.
                 * @tparam Container1 1-D axis container type.
                 * @tparam Container2 3-D complex grid container type
                 *         (`SmartArray<3>`, nested `std::vector`, etc.).
                 * @param x1 Coordinates along axis 0.
                 * @param x2 Coordinates along axis 1.
                 * @param x3 Coordinates along axis 2.
                 * @param f 3-D grid of complex function values.
                 * @throws InterpolatorNotReady if either engine is null.
                 */
                template<
                    typename Container1, typename Container2,
                    std::enable_if_t<
                        details::is_complex_container_v<Container2>, int> = 0>
                void fill( const Container1& x1, const Container1& x2,
                           const Container1& x3, const Container2& f ) {
                    _check_rspline();
                    _check_ispline();
                    const size_t n1 = x1.size();
                    const size_t n2 = x2.size();
                    const size_t n3 = x3.size();
                    NCPA::arrays::SmartArray<3, FloatType> rgrid( n1, n2, n3 );
                    NCPA::arrays::SmartArray<3, FloatType> igrid( n1, n2, n3 );
                    for (size_t i = 0; i < n1; ++i) {
                        for (size_t j = 0; j < n2; ++j) {
                            for (size_t k = 0; k < n3; ++k) {
                                if constexpr (details::has_at_3d<
                                                  Container2>::value) {
                                    const auto& val = f.at( i, j, k );
                                    rgrid.at( i, j, k )
                                        = static_cast<FloatType>( val.real() );
                                    igrid.at( i, j, k )
                                        = static_cast<FloatType>( val.imag() );
                                } else {
                                    const auto& val
                                        = f.at( i ).at( j ).at( k );
                                    rgrid.at( i, j, k )
                                        = static_cast<FloatType>( val.real() );
                                    igrid.at( i, j, k )
                                        = static_cast<FloatType>( val.imag() );
                                }
                            }
                        }
                    }
                    _rspline->fill( x1, x2, x3, rgrid );
                    _ispline->fill( x1, x2, x3, igrid );
                }

                /**
                 * @brief Initialize grid dimensions for both real and
                 *        imaginary engines.
                 * @param dims Number of grid points along each axis.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                void init( std::vector<size_t> dims ) {
                    _check_rspline();
                    _rspline->init( dims );
                    if (_ispline) {
                        _ispline->init( std::move( dims ) );
                    }
                }

                /**
                 * @brief Initialize grid dimensions using variadic integral
                 *        sizes.
                 * @tparam Dims Integral dimension size types.
                 * @param dims Number of grid points along each axis.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                template<typename... Dims,
                         std::enable_if_t<
                             ( sizeof...( Dims ) > 0 )
                                 && ( std::is_integral_v<Dims> && ... ),
                             int> = 0>
                void init( Dims... dims ) {
                    this->init( std::vector<size_t> {
                        static_cast<size_t>( dims )... } );
                }

                /**
                 * @brief Return the underlying interpolator algorithm type.
                 * @return Enumerated `interpolator_type_t`.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                interpolator_type_t interptype() const {
                    _check_rspline();
                    return _rspline->interptype();
                }

                /**
                 * @brief Return the `[min, max]` coordinate bounds of an axis.
                 * @param axis Zero-based axis index.
                 * @return Pair `{min_coord, max_coord}`.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                std::pair<FloatType, FloatType> axis_limits(
                    size_t axis ) const {
                    _check_rspline();
                    return _rspline->axis_limits( axis );
                }

                /**
                 * @brief Return coordinate `[min, max]` bounds for all axes.
                 * @return Vector of `{min, max}` pairs.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                std::vector<std::pair<FloatType, FloatType>> limits() const {
                    _check_rspline();
                    return _rspline->limits();
                }

                /**
                 * @brief Finalize both real and imaginary spline engines.
                 * @throws InterpolatorNotReady if the real engine is null or
                 *         grid data are missing.
                 */
                void ready() {
                    _check_rspline();
                    _rspline->ready();
                    if (_ispline) {
                        _ispline->ready();
                    }
                }

                /**
                 * @brief Set the extrapolation policy uniformly across all
                 *        axes for both engines.
                 * @param extype Extrapolation policy.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                void set_extrapolator( extrapolator_type extype ) {
                    _check_rspline();
                    _rspline->set_extrapolator( extype );
                    if (_ispline) {
                        _ispline->set_extrapolator( extype );
                    }
                }

                /**
                 * @brief Set the extrapolation policy for a single axis on
                 *        both engines.
                 * @param axis Zero-based axis index.
                 * @param extype Extrapolation policy.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                void set_extrapolator( size_t axis, extrapolator_type extype ) {
                    _check_rspline();
                    _rspline->set_extrapolator( axis, extype );
                    if (_ispline) {
                        _ispline->set_extrapolator( axis, extype );
                    }
                }

                /**
                 * @brief Query the extrapolation policy for an axis.
                 * @param axis Zero-based axis index (defaults to `0`).
                 * @return Configured `extrapolator_type` for @p axis.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                extrapolator_type extrapolator( size_t axis = 0 ) {
                    _check_rspline();
                    return _rspline->extrapolator( axis );
                }

                /**
                 * @brief Evaluate the interpolated complex function value.
                 * @tparam Coords Argument types forwarded to
                 *         `abstract_spline::eval_f()`.
                 * @param coords Coordinate arguments.
                 * @return Complex interpolated value (with imaginary part `0`
                 *         if the imaginary engine is null).
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                template<typename... Coords>
                ComplexType eval_f( Coords&&... coords ) {
                    _check_rspline();
                    return ComplexType {
                        _rspline->eval_f( coords... ),
                        _ispline ? _ispline->eval_f( coords... )
                                 : FloatType { 0 }
                    };
                }

                /**
                 * @brief Evaluate a complex first partial derivative.
                 * @tparam Coords Argument types forwarded to
                 *         `abstract_spline::eval_df()`.
                 * @param coords Coordinates and differentiation axis index.
                 * @return Complex first partial derivative.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                template<typename... Coords>
                ComplexType eval_df( Coords&&... coords ) {
                    _check_rspline();
                    return ComplexType {
                        _rspline->eval_df( coords... ),
                        _ispline ? _ispline->eval_df( coords... )
                                 : FloatType { 0 }
                    };
                }

                /**
                 * @brief Evaluate a complex second partial derivative.
                 * @tparam Coords Argument types forwarded to
                 *         `abstract_spline::eval_ddf()`.
                 * @param coords Coordinates and differentiation axis indices.
                 * @return Complex second partial derivative.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                template<typename... Coords>
                ComplexType eval_ddf( Coords&&... coords ) {
                    _check_rspline();
                    return ComplexType {
                        _rspline->eval_ddf( coords... ),
                        _ispline ? _ispline->eval_ddf( coords... )
                                 : FloatType { 0 }
                    };
                }

                /**
                 * @brief Evaluate a complex third partial derivative.
                 * @tparam Coords Argument types forwarded to
                 *         `abstract_spline::eval_dddf()`.
                 * @param coords Coordinates and differentiation axis indices.
                 * @return Complex third partial derivative.
                 * @throws InterpolatorNotReady if the real engine is null.
                 */
                template<typename... Coords>
                ComplexType eval_dddf( Coords&&... coords ) {
                    _check_rspline();
                    return ComplexType {
                        _rspline->eval_dddf( coords... ),
                        _ispline ? _ispline->eval_dddf( coords... )
                                 : FloatType { 0 }
                    };
                }

            protected:
                std::unique_ptr<abstract_spline<FloatType>> _rspline, _ispline;

                void _check_rspline() const {
                    if (!_rspline) {
                        throw InterpolatorNotReady(
                            "Real interpolator engine is null" );
                    }
                }

                void _check_ispline() const {
                    if (!_ispline) {
                        throw InterpolatorNotReady(
                            "Imaginary interpolator engine is null" );
                    }
                }
        };
    }  // namespace interpolation
}  // namespace NCPA

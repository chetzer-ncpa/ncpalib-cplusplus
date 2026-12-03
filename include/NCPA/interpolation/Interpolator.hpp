/**
 * @file Interpolator.hpp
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

        template<typename FloatType>
        class Interpolator<
            FloatType,
            std::enable_if_t<std::is_floating_point_v<FloatType>>> {
                friend class Interpolator<std::complex<FloatType>>;

            public:
                using value_type = FloatType;

                Interpolator() = default;

                explicit Interpolator( interpolator_type_t interptype ) :
                    _spline {
                        NewInterpolatorFactory::build<FloatType>( interptype )
                    } {}

                explicit Interpolator(
                    std::unique_ptr<abstract_spline<FloatType>> spline ) :
                    _spline { std::move( spline ) } {}

                explicit Interpolator(
                    const std::unique_ptr<abstract_spline<FloatType>>& spline )
                    :
                    _spline { spline ? spline->clone() : nullptr } {}

                explicit Interpolator(
                    const abstract_spline<FloatType>& spline ) :
                    _spline { spline.clone() } {}

                Interpolator( const Interpolator<FloatType>& other ) :
                    _spline { other._spline ? other._spline->clone()
                                            : nullptr } {}

                Interpolator( Interpolator<FloatType>&& other ) noexcept
                    = default;

                Interpolator<FloatType>& operator=(
                    Interpolator<FloatType> other ) {
                    swap( *this, other );
                    return *this;
                }

                friend void swap( Interpolator<FloatType>& a,
                                  Interpolator<FloatType>& b ) noexcept {
                    using std::swap;
                    swap( a._spline, b._spline );
                }

                explicit operator bool() const noexcept {
                    return static_cast<bool>( _spline );
                }

                void clear() {
                    if (_spline) {
                        _spline->clear();
                    }
                }

                size_t dimensions() const {
                    return _spline ? _spline->dimensions() : 0;
                }

                size_t size() const { return _spline ? _spline->size() : 0; }

                template<typename... Coords>
                FloatType eval_f( Coords&&... coords ) {
                    _check_spline();
                    return _spline->eval_f( std::forward<Coords>( coords )... );
                }

                template<typename... Coords>
                FloatType eval_df( Coords&&... coords ) {
                    _check_spline();
                    return _spline->eval_df(
                        std::forward<Coords>( coords )... );
                }

                template<typename... Coords>
                FloatType eval_ddf( Coords&&... coords ) {
                    _check_spline();
                    return _spline->eval_ddf(
                        std::forward<Coords>( coords )... );
                }

                template<typename... Coords>
                FloatType eval_dddf( Coords&&... coords ) {
                    _check_spline();
                    return _spline->eval_dddf(
                        std::forward<Coords>( coords )... );
                }

                template<typename Container1, typename Container2>
                void fill( const Container1& x, const Container2& f ) {
                    _check_spline();
                    _spline->fill( x, f );
                }

                template<typename Container1, typename Container2>
                void fill( const Container1& x1, const Container1& x2,
                           const Container2& f ) {
                    _check_spline();
                    _spline->fill( x1, x2, f );
                }

                template<typename Container1, typename Container2>
                void fill( const Container1& x1, const Container1& x2,
                           const Container1& x3, const Container2& f ) {
                    _check_spline();
                    _spline->fill( x1, x2, x3, f );
                }

                void init( std::vector<size_t> dims ) {
                    _check_spline();
                    _spline->init( std::move( dims ) );
                }

                template<typename... Dims,
                         std::enable_if_t<
                             ( sizeof...( Dims ) > 0 )
                                 && ( std::is_integral_v<Dims> && ... ),
                             int> = 0>
                void init( Dims... dims ) {
                    this->init( std::vector<size_t> {
                        static_cast<size_t>( dims )... } );
                }

                interpolator_type_t interptype() const {
                    _check_spline();
                    return _spline->interptype();
                }

                std::pair<FloatType, FloatType> axis_limits(
                    size_t axis ) const {
                    _check_spline();
                    return _spline->axis_limits( axis );
                }

                std::vector<std::pair<FloatType, FloatType>> limits() const {
                    _check_spline();
                    return _spline->limits();
                }

                void ready() {
                    _check_spline();
                    _spline->ready();
                }

                void set_extrapolator( extrapolator_type extype ) {
                    _check_spline();
                    _spline->set_extrapolator( extype );
                }

                void set_extrapolator( size_t axis, extrapolator_type extype ) {
                    _check_spline();
                    _spline->set_extrapolator( axis, extype );
                }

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

        template<typename ComplexType>
        class Interpolator<
            ComplexType,
            std::enable_if_t<NCPA::types::is_complex_v<ComplexType>>> {
                using FloatType = typename ComplexType::value_type;

            public:
                using value_type = ComplexType;

                Interpolator() = default;

                explicit Interpolator( interpolator_type_t interptype ) :
                    _rspline {
                        NewInterpolatorFactory::build<FloatType>( interptype )
                    },
                    _ispline {
                        NewInterpolatorFactory::build<FloatType>( interptype )
                    } {}

                Interpolator(
                    std::unique_ptr<abstract_spline<FloatType>> rspline,
                    std::unique_ptr<abstract_spline<FloatType>> ispline ) :
                    _rspline { std::move( rspline ) },
                    _ispline { std::move( ispline ) } {}

                Interpolator(
                    const std::unique_ptr<abstract_spline<FloatType>>& rspline,
                    const std::unique_ptr<abstract_spline<FloatType>>& ispline )
                    :
                    _rspline { rspline ? rspline->clone() : nullptr },
                    _ispline { ispline ? ispline->clone() : nullptr } {}

                Interpolator( const Interpolator<ComplexType>& other ) :
                    _rspline { other._rspline ? other._rspline->clone()
                                              : nullptr },
                    _ispline { other._ispline ? other._ispline->clone()
                                              : nullptr } {}

                explicit Interpolator( const Interpolator<FloatType>& other ) :
                    _rspline { other._spline ? other._spline->clone()
                                             : nullptr },
                    _ispline { nullptr } {}

                Interpolator( const Interpolator<FloatType>& other_r,
                              const Interpolator<FloatType>& other_i ) :
                    _rspline { other_r._spline ? other_r._spline->clone()
                                               : nullptr },
                    _ispline { other_i._spline ? other_i._spline->clone()
                                               : nullptr } {}

                Interpolator( Interpolator<ComplexType>&& other ) noexcept
                    = default;

                Interpolator<ComplexType>& operator=(
                    Interpolator<ComplexType> other ) {
                    swap( *this, other );
                    return *this;
                }

                friend void swap( Interpolator<ComplexType>& a,
                                  Interpolator<ComplexType>& b ) noexcept {
                    using std::swap;
                    swap( a._rspline, b._rspline );
                    swap( a._ispline, b._ispline );
                }

                explicit operator bool() const noexcept {
                    return static_cast<bool>( _rspline );
                }

                void clear() {
                    if (_rspline) {
                        _rspline->clear();
                    }
                    if (_ispline) {
                        _ispline->clear();
                    }
                }

                size_t dimensions() const {
                    return _rspline ? _rspline->dimensions() : 0;
                }

                size_t size() const { return _rspline ? _rspline->size() : 0; }

                // 1D fill: real + imag containers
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

                void init( std::vector<size_t> dims ) {
                    _check_rspline();
                    _rspline->init( dims );
                    if (_ispline) {
                        _ispline->init( std::move( dims ) );
                    }
                }

                template<typename... Dims,
                         std::enable_if_t<
                             ( sizeof...( Dims ) > 0 )
                                 && ( std::is_integral_v<Dims> && ... ),
                             int> = 0>
                void init( Dims... dims ) {
                    this->init( std::vector<size_t> {
                        static_cast<size_t>( dims )... } );
                }

                interpolator_type_t interptype() const {
                    _check_rspline();
                    return _rspline->interptype();
                }

                std::pair<FloatType, FloatType> axis_limits(
                    size_t axis ) const {
                    _check_rspline();
                    return _rspline->axis_limits( axis );
                }

                std::vector<std::pair<FloatType, FloatType>> limits() const {
                    _check_rspline();
                    return _rspline->limits();
                }

                void ready() {
                    _check_rspline();
                    _rspline->ready();
                    if (_ispline) {
                        _ispline->ready();
                    }
                }

                void set_extrapolator( extrapolator_type extype ) {
                    _check_rspline();
                    _rspline->set_extrapolator( extype );
                    if (_ispline) {
                        _ispline->set_extrapolator( extype );
                    }
                }

                void set_extrapolator( size_t axis, extrapolator_type extype ) {
                    _check_rspline();
                    _rspline->set_extrapolator( axis, extype );
                    if (_ispline) {
                        _ispline->set_extrapolator( axis, extype );
                    }
                }

                extrapolator_type extrapolator( size_t axis = 0 ) {
                    _check_rspline();
                    return _rspline->extrapolator( axis );
                }

                template<typename... Coords>
                ComplexType eval_f( Coords&&... coords ) {
                    _check_rspline();
                    return ComplexType {
                        _rspline->eval_f( coords... ),
                        _ispline ? _ispline->eval_f( coords... )
                                 : FloatType { 0 }
                    };
                }

                template<typename... Coords>
                ComplexType eval_df( Coords&&... coords ) {
                    _check_rspline();
                    return ComplexType {
                        _rspline->eval_df( coords... ),
                        _ispline ? _ispline->eval_df( coords... )
                                 : FloatType { 0 }
                    };
                }

                template<typename... Coords>
                ComplexType eval_ddf( Coords&&... coords ) {
                    _check_rspline();
                    return ComplexType {
                        _rspline->eval_ddf( coords... ),
                        _ispline ? _ispline->eval_ddf( coords... )
                                 : FloatType { 0 }
                    };
                }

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

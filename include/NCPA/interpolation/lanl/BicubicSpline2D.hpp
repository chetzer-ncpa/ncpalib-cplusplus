/*********************************************************************
Elements of this code are modified from LANL InfraGA under the following
license: Copyright (c) 2014, Triad National Security, LLC

All rights reserved.

Copyright 2014. Triad National Security, LLC. This software was produced under
U.S. Government contract 89233218CNA000001 for Los Alamos National Laboratory
(LANL), which is operated by Los Alamos National Security, LLC for the U.S.
Department of Energy. The U.S. Government has rights to use, reproduce, and
distribute this software.  NEITHER THE GOVERNMENT NOR LOS ALAMOS NATIONAL
SECURITY, LLC MAKES ANY WARRANTY, EXPRESS OR IMPLIED, OR ASSUMES ANY LIABILITY
FOR THE USE OF THIS SOFTWARE.  If software is modified to produce derivative
works, such modified software should be clearly marked, so as not to confuse it
with the version available from LANL.

Additionally, permission is hereby granted, free of charge, to any person
obtaining a copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including without
limitation the rights to use, copy, modify, merge, publish, distribute,
sublicense, and/or sell copies of the Software, and to permit persons to whom
the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

Original InfraGA software obtained from
https://github.com/LANL-Seismoacoustics/infraGA

Modified for use in libncpa by Claus Hetzer, NCPA University of Mississippi,
claus@olemiss.edu
*/

/**
 * @file NCPA/interpolation/lanl/BicubicSpline2D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief 2-D bicubic spline engine (LANL InfraGA algorithm).
 *
 * Defines `NCPA::interpolation::LANL::BicubicSpline2D<FloatType>`, performing
 * local C1-continuous bicubic Hermite interpolation on uniform or non-uniform
 * 2-D rectilinear grids with support for first and second partial derivatives.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 *
 * #if NCPA_ENABLE_LANL
 * using namespace NCPA::interpolation;
 * Interpolator<double> interp( interpolator_type_t::LANL_BICUBIC_2D );
 * interp.fill( x_axis, y_axis, f_grid_2d );
 * interp.ready();
 * double val   = interp.eval_f( 1.2, 2.3 );
 * double d2fxy = interp.eval_ddf( 1.2, 2.3, 0, 1 );
 * #endif
 * @endcode
 */
#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_LANL
#  include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/exceptions.hpp"
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/interpolation/lanl/Common.hpp"
#include "NCPA/interpolation/lanl/declarations.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace NCPA {
    namespace interpolation {
        namespace LANL {

            /**
             * @brief 2-D local bicubic Hermite interpolation engine adapted
             *        from LANL InfraGA.
             *
             * Evaluates cell-local bicubic polynomials using finite-difference
             * corner derivatives scaled to actual grid spacing and the 16x16
             * bicubic Hermite conversion matrix. Supports function values plus
             * first and second partial derivatives; third derivatives throw
             * `UnsupportedDerivative`.
             *
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class BicubicSpline2D
                : public NCPA::Cloneable<BicubicSpline2D<FloatType>,
                                         spline2d<FloatType>> {
                    using parent_t
                        = NCPA::Cloneable<BicubicSpline2D<FloatType>,
                                          spline2d<FloatType>>;
                    using clone_t = spline2d<FloatType>;

                public:
                    using clone_t::init;

                    /** @brief Default constructor. */
                    BicubicSpline2D() = default;

                    /** @brief Default virtual destructor. */
                    ~BicubicSpline2D() override = default;

                    /**
                     * @brief Copy constructor.
                     * @param other Spline to copy.
                     */
                    BicubicSpline2D( const BicubicSpline2D<FloatType>& other )
                        = default;

                    /**
                     * @brief Move constructor.
                     * @param source Spline to move from.
                     */
                    BicubicSpline2D(
                        BicubicSpline2D<FloatType>&& source ) noexcept
                        = default;

                    /**
                     * @brief Swap two `BicubicSpline2D` instances.
                     * @param a First spline.
                     * @param b Second spline.
                     */
                    friend void swap(
                        BicubicSpline2D<FloatType>& a,
                        BicubicSpline2D<FloatType>& b ) noexcept {
                        using std::swap;
                        swap( static_cast<clone_t&>( a ),
                              static_cast<clone_t&>( b ) );
                        swap( a._accel, b._accel );
                        swap( a._dfdx_vals, b._dfdx_vals );
                        swap( a._dfdy_vals, b._dfdy_vals );
                        swap( a._f_coeffs, b._f_coeffs );
                        swap( a._dfdx_coeffs, b._dfdx_coeffs );
                        swap( a._dfdy_coeffs, b._dfdy_coeffs );
                        swap( a._coeffs_valid, b._coeffs_valid );
                    }

                    /**
                     * @brief Copy-and-swap assignment operator.
                     * @param other Spline to assign from.
                     * @return Reference to `*this`.
                     */
                    BicubicSpline2D<FloatType>& operator=(
                        BicubicSpline2D<FloatType> other ) {
                        swap( *this, other );
                        return *this;
                    }

                    /**
                     * @brief Allocate 2-D grid and derivative buffer storage.
                     * @param dims Two-element vector `{nx, ny}`.
                     * @throws DimensionsDoNotMatch if `dims.size() != 2`.
                     */
                    void init( std::vector<size_t> dims ) override {
                        this->_check_dimensions( dims );
                        size_t nx = dims.at( 0 );
                        size_t ny = dims.at( 1 );
                        this->clear();
                        clone_t::init( { nx, ny } );
                        _accel[ 0 ]   = 0;
                        _accel[ 1 ]   = 0;
                        _coeffs_valid = false;
                        if (nx > 0 && ny > 0) {
                            _dfdx_vals.resize( nx, ny );
                            _dfdy_vals.resize( nx, ny );
                        }
                    }

                    /**
                     * @brief Return `interpolator_type_t::LANL_BICUBIC_2D`.
                     * @return `interpolator_type_t::LANL_BICUBIC_2D`.
                     */
                    interpolator_type_t interptype() const override {
                        return interpolator_type_t::LANL_BICUBIC_2D;
                    }

                    /** @brief Clear grid storage, cached cell coefficients, and accelerators. */
                    void clear() override {
                        clone_t::clear();
                        _dfdx_vals.clear();
                        _dfdy_vals.clear();
                        _accel[ 0 ]   = 0;
                        _accel[ 1 ]   = 0;
                        _coeffs_valid = false;
                        for (size_t i = 0; i < 4; ++i) {
                            for (size_t j = 0; j < 4; ++j) {
                                _dfdx_coeffs[ i ][ j ] = FloatType { 0 };
                                _dfdy_coeffs[ i ][ j ] = FloatType { 0 };
                                _f_coeffs[ i ][ j ]    = FloatType { 0 };
                            }
                        }
                    }

                    /**
                     * @brief Validate grid dimensions and compute initial cell
                     *        bicubic polynomial coefficients.
                     * @throws InterpolatorNotReady if either axis contains
                     *         fewer than 2 points.
                     */
                    void ready() override {
                        if (this->axes( 0 ).size() < 2
                            || this->axes( 1 ).size() < 2) {
                            throw InterpolatorNotReady(
                                "BicubicSpline2D requires at least 2 points "
                                "per axis" );
                        }
                        _update_spline_coeffs(
                            static_cast<size_t>( _accel[ 0 ] ),
                            static_cast<size_t>( _accel[ 1 ] ) );
                    }

                protected:
                    FloatType _eval_f( const FloatType *coords ) override {
                        return _eval_f_2d( coords[ 0 ], coords[ 1 ] );
                    }

                    FloatType _eval_df( const FloatType *coords,
                                        size_t wrt ) override {
                        return _eval_df_2d( coords[ 0 ], coords[ 1 ], wrt );
                    }

                    FloatType _eval_ddf( const FloatType *coords, size_t wrt1,
                                         size_t wrt2 ) override {
                        return _eval_ddf_2d( coords[ 0 ], coords[ 1 ], wrt1,
                                             wrt2 );
                    }

                    FloatType _eval_dddf( const FloatType *, size_t, size_t,
                                          size_t ) override {
                        throw UnsupportedDerivative(
                            "3rd derivatives not defined for bicubic "
                            "interpolators." );
                    }

                    FloatType _eval_f_2d( FloatType x, FloatType y ) {
                        size_t nx, ny;
                        FloatType x_scaled, y_scaled;
                        FloatType result;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();

                        if (!_coeffs_valid || !_same_cell( x, y )) {
                            nx = find_segment( x, _x_vals, _length_x,
                                               _accel[ 0 ] );
                            ny = find_segment( y, _y_vals, _length_y,
                                               _accel[ 1 ] );
                            _update_spline_coeffs( nx, ny );
                        } else {
                            nx = static_cast<size_t>( _accel[ 0 ] );
                            ny = static_cast<size_t>( _accel[ 1 ] );
                        }

                        x_scaled = ( x - _x_vals[ nx ] )
                                 / ( _x_vals[ nx + 1 ] - _x_vals[ nx ] );
                        y_scaled = ( y - _y_vals[ ny ] )
                                 / ( _y_vals[ ny + 1 ] - _y_vals[ ny ] );

                        result = 0.0;
                        for (size_t j = 0; j < 4; j++) {
                            for (size_t k = 0; k < 4; k++) {
                                result += std::pow( x_scaled, (FloatType)j )
                                        * std::pow( y_scaled, (FloatType)k )
                                        * _f_coeffs[ j ][ k ];
                            }
                        }
                        return result;
                    }

                    FloatType _eval_df_2d( FloatType x, FloatType y,
                                           size_t n ) {
                        size_t nx, ny;
                        FloatType dx, dy, x_scaled, y_scaled;
                        FloatType result   = 0.0;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();

                        if (!_coeffs_valid || !_same_cell( x, y )) {
                            nx = find_segment( x, _x_vals, _length_x,
                                               _accel[ 0 ] );
                            ny = find_segment( y, _y_vals, _length_y,
                                               _accel[ 1 ] );
                            _update_spline_coeffs( nx, ny );
                        } else {
                            nx = static_cast<size_t>( _accel[ 0 ] );
                            ny = static_cast<size_t>( _accel[ 1 ] );
                        }

                        dx       = _x_vals[ nx + 1 ] - _x_vals[ nx ];
                        x_scaled = ( x - _x_vals[ nx ] ) / dx;
                        dy       = _y_vals[ ny + 1 ] - _y_vals[ ny ];
                        y_scaled = ( y - _y_vals[ ny ] ) / dy;

                        result = 0.0;
                        if (n == 0) {
                            for (size_t j = 1; j < 4; j++) {
                                for (size_t k = 0; k < 4; k++) {
                                    result
                                        += std::pow( x_scaled,
                                                     (FloatType)( j - 1 ) )
                                         * std::pow( y_scaled, (FloatType)k )
                                         * _f_coeffs[ j ][ k ] * (FloatType)j
                                         / dx;
                                }
                            }
                        } else if (n == 1) {
                            for (size_t j = 0; j < 4; j++) {
                                for (size_t k = 1; k < 4; k++) {
                                    result
                                        += std::pow( x_scaled, (FloatType)j )
                                         * std::pow( y_scaled,
                                                     (FloatType)( k - 1 ) )
                                         * _f_coeffs[ j ][ k ] * (FloatType)k
                                         / dy;
                                }
                            }
                        } else {
                            throw std::logic_error(
                                "Invalid dimension requested, must be 0 or "
                                "1" );
                        }

                        return result;
                    }

                    FloatType _eval_ddf_2d( FloatType x, FloatType y,
                                            size_t n1, size_t n2 ) {
                        size_t nx, ny;
                        FloatType dx, dy, x_scaled, y_scaled;
                        FloatType result   = 0.0;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();

                        if (!_coeffs_valid || !_same_cell( x, y )) {
                            nx = find_segment( x, _x_vals, _length_x,
                                               _accel[ 0 ] );
                            ny = find_segment( y, _y_vals, _length_y,
                                               _accel[ 1 ] );
                            _update_spline_coeffs( nx, ny );
                        } else {
                            nx = static_cast<size_t>( _accel[ 0 ] );
                            ny = static_cast<size_t>( _accel[ 1 ] );
                        }

                        dx       = _x_vals[ nx + 1 ] - _x_vals[ nx ];
                        x_scaled = ( x - _x_vals[ nx ] ) / dx;
                        dy       = _y_vals[ ny + 1 ] - _y_vals[ ny ];
                        y_scaled = ( y - _y_vals[ ny ] ) / dy;

                        result = 0.0;
                        if (n1 == 0 && n2 == 0) {
                            for (size_t j = 2; j < 4; j++) {
                                for (size_t k = 0; k < 4; k++) {
                                    result
                                        += std::pow( x_scaled,
                                                     (FloatType)( j - 2 ) )
                                         * std::pow( y_scaled, (FloatType)k )
                                         * _f_coeffs[ j ][ k ]
                                         * (FloatType)( j * ( j - 1 ) )
                                         / ( dx * dx );
                                }
                            }
                        } else if (n1 == 1 && n2 == 1) {
                            for (size_t j = 0; j < 4; j++) {
                                for (size_t k = 2; k < 4; k++) {
                                    result
                                        += std::pow( x_scaled, (FloatType)j )
                                         * std::pow( y_scaled,
                                                     (FloatType)( k - 2 ) )
                                         * _f_coeffs[ j ][ k ]
                                         * (FloatType)( k * ( k - 1 ) )
                                         / ( dy * dy );
                                }
                            }
                        } else if (( n1 == 0 && n2 == 1 )
                                   || ( n1 == 1 && n2 == 0 )) {
                            for (size_t j = 1; j < 4; j++) {
                                for (size_t k = 1; k < 4; k++) {
                                    result += std::pow( x_scaled,
                                                        (FloatType)( j - 1 ) )
                                            * std::pow( y_scaled,
                                                        (FloatType)( k - 1 ) )
                                            * _f_coeffs[ j ][ k ]
                                            * (FloatType)( j * k )
                                            / ( dx * dy );
                                }
                            }
                        } else {
                            throw std::logic_error(
                                "Invalid dimension requested, must be 0 or "
                                "1" );
                        }

                        return result;
                    }

                    bool _initialized() const {
                        return !( this->axes( 0 ).empty()
                                  || this->axes( 1 ).empty()
                                  || this->f().size() == 0
                                  || _dfdx_vals.size() == 0
                                  || _dfdy_vals.size() == 0 );
                    }

                    bool _same_cell( FloatType x, FloatType y ) const {
                        const FloatType *_x_vals = this->axes( 0 ).data();
                        const FloatType *_y_vals = this->axes( 1 ).data();
                        if (_x_vals[ _accel[ 0 ] ] <= x
                            && x <= _x_vals[ _accel[ 0 ] + 1 ]) {
                            if (_y_vals[ _accel[ 1 ] ] <= y
                                && y <= _y_vals[ _accel[ 1 ] + 1 ]) {
                                return true;
                            }
                        }
                        return false;
                    }

                    void _update_spline_coeffs( size_t nx1, size_t ny1 ) {
                        size_t _length_x = this->axes( 0 ).size();
                        size_t _length_y = this->axes( 1 ).size();

                        FloatType A[ 16 ], X[ 16 ];
                        size_t nx1_up, nx1_dn, nx2, nx2_up, nx2_dn, ny1_up,
                            ny1_dn, ny2, ny2_up, ny2_dn;

                        nx1_up = nx1 + 1;
                        nx1_dn = nx1 > 0 ? nx1 - 1 : 0;
                        nx2    = nx1 + 1;
                        ny1_up = ny1 + 1;
                        ny1_dn = ny1 > 0 ? ny1 - 1 : 0;
                        ny2    = ny1 + 1;

                        nx2_up = std::min( nx2 + 1, _length_x - 1 );
                        nx2_dn = nx2 - 1;
                        ny2_up = std::min( ny2 + 1, _length_y - 1 );
                        ny2_dn = ny2 - 1;

                        // MODIFIED FROM UPSTREAM LANL InfraGA:
                        // The unit-square bicubic Hermite conversion matrix
                        // expects corner values of f, df/du = (df/dx)*dx,
                        // df/dv = (df/dy)*dy, and d2f/dudv = (d2f/dxdy)*dx*dy
                        // where u = (x - x[nx1])/dx and v = (y - y[ny1])/dy.
                        // Upstream InfraGA omitted the finite-difference
                        // denominators (overestimating interior slopes by ~2x)
                        // and used a single diagonal difference
                        // f(i+1,j+1) - f(i-1,j-1) for X[12..15] instead of the
                        // four-point mixed-partial stencil. Scaling by actual
                        // grid spacing fixes both issues, restores C1
                        // continuity across cells, reproduces linear/bilinear
                        // surfaces exactly, and supports non-uniform grids.
                        const FloatType *_x_vals = this->axes( 0 ).data();
                        const FloatType *_y_vals = this->axes( 1 ).data();
                        const FloatType dx       = _x_vals[ nx2 ] - _x_vals[ nx1 ];
                        const FloatType dy       = _y_vals[ ny2 ] - _y_vals[ ny1 ];
                        const FloatType dx1      = _x_vals[ nx1_up ] - _x_vals[ nx1_dn ];
                        const FloatType dx2      = _x_vals[ nx2_up ] - _x_vals[ nx2_dn ];
                        const FloatType dy1      = _y_vals[ ny1_up ] - _y_vals[ ny1_dn ];
                        const FloatType dy2      = _y_vals[ ny2_up ] - _y_vals[ ny2_dn ];

                        X[ 0 ] = this->f().at( nx1, ny1 );
                        X[ 1 ] = this->f().at( nx2, ny1 );
                        X[ 2 ] = this->f().at( nx1, ny2 );
                        X[ 3 ] = this->f().at( nx2, ny2 );

                        X[ 4 ] = ( this->f().at( nx1_up, ny1 )
                                   - this->f().at( nx1_dn, ny1 ) )
                               * ( dx / dx1 );
                        X[ 5 ] = ( this->f().at( nx2_up, ny1 )
                                   - this->f().at( nx2_dn, ny1 ) )
                               * ( dx / dx2 );
                        X[ 6 ] = ( this->f().at( nx1_up, ny2 )
                                   - this->f().at( nx1_dn, ny2 ) )
                               * ( dx / dx1 );
                        X[ 7 ] = ( this->f().at( nx2_up, ny2 )
                                   - this->f().at( nx2_dn, ny2 ) )
                               * ( dx / dx2 );

                        X[ 8 ]  = ( this->f().at( nx1, ny1_up )
                                    - this->f().at( nx1, ny1_dn ) )
                                * ( dy / dy1 );
                        X[ 9 ]  = ( this->f().at( nx2, ny1_up )
                                    - this->f().at( nx2, ny1_dn ) )
                                * ( dy / dy1 );
                        X[ 10 ] = ( this->f().at( nx1, ny2_up )
                                    - this->f().at( nx1, ny2_dn ) )
                                * ( dy / dy2 );
                        X[ 11 ] = ( this->f().at( nx2, ny2_up )
                                    - this->f().at( nx2, ny2_dn ) )
                                * ( dy / dy2 );

                        X[ 12 ] = ( this->f().at( nx1_up, ny1_up )
                                    - this->f().at( nx1_up, ny1_dn )
                                    - this->f().at( nx1_dn, ny1_up )
                                    + this->f().at( nx1_dn, ny1_dn ) )
                                * ( ( dx * dy ) / ( dx1 * dy1 ) );
                        X[ 13 ] = ( this->f().at( nx2_up, ny1_up )
                                    - this->f().at( nx2_up, ny1_dn )
                                    - this->f().at( nx2_dn, ny1_up )
                                    + this->f().at( nx2_dn, ny1_dn ) )
                                * ( ( dx * dy ) / ( dx2 * dy1 ) );
                        X[ 14 ] = ( this->f().at( nx1_up, ny2_up )
                                    - this->f().at( nx1_up, ny2_dn )
                                    - this->f().at( nx1_dn, ny2_up )
                                    + this->f().at( nx1_dn, ny2_dn ) )
                                * ( ( dx * dy ) / ( dx1 * dy2 ) );
                        X[ 15 ] = ( this->f().at( nx2_up, ny2_up )
                                    - this->f().at( nx2_up, ny2_dn )
                                    - this->f().at( nx2_dn, ny2_up )
                                    + this->f().at( nx2_dn, ny2_dn ) )
                                * ( ( dx * dy ) / ( dx2 * dy2 ) );

                        for (int j = 0; j < 16; j++) {
                            A[ j ] = 0.0;
                            for (int k = 0; k < 16; k++) {
                                A[ j ]
                                    += constants<FloatType>::
                                           bicubic_conversion_matrix[ j ][ k ]
                                     * X[ k ];
                            }
                        }
                        for (int j = 0; j < 4; j++) {
                            for (int k = 0; k < 4; k++) {
                                _f_coeffs[ j ][ k ] = A[ k * 4 + j ];
                            }
                        }
                        _coeffs_valid = true;
                    }

                    int _accel[ 2 ] = { 0, 0 };
                    typename clone_t::FType _dfdx_vals, _dfdy_vals;
                    FloatType _f_coeffs[ 4 ][ 4 ]    = {};
                    FloatType _dfdx_coeffs[ 4 ][ 4 ] = {};
                    FloatType _dfdy_coeffs[ 4 ][ 4 ] = {};
                    bool _coeffs_valid               = false;
            };
        }  // namespace LANL
    }  // namespace interpolation
}  // namespace NCPA
#endif

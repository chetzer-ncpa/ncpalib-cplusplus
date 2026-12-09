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
 * @file NCPA/interpolation/lanl/NaturalSpline2D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief 2-D natural cubic spline engine (LANL InfraGA algorithm).
 *
 * Defines `NCPA::interpolation::LANL::NaturalSpline2D<FloatType>`, performing
 * tensor-product natural cubic spline interpolation across rectilinear 2-D
 * grids with support for partial derivatives through third order.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 *
 * #if NCPA_ENABLE_LANL
 * using namespace NCPA::interpolation;
 * Interpolator<double> interp( interpolator_type_t::LANL_NATURAL_2D );
 * interp.fill( x_axis, y_axis, f_grid_2d );
 * interp.ready();
 * double val  = interp.eval_f( 1.2, 2.3 );
 * double dfdx = interp.eval_df( 1.2, 2.3, 0 );
 * #endif
 * @endcode
 */
#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_LANL
#  include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/lanl/Common.hpp"
#include "NCPA/interpolation/lanl/declarations.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace NCPA {
    namespace interpolation {
        namespace LANL {

            /**
             * @brief 2-D natural cubic spline interpolation engine adapted
             *        from LANL InfraGA.
             *
             * Precomputes natural cubic spline slopes along axis 1 (`y`) in
             * `ready()` and constructs a 1-D natural cubic spline along axis 0
             * (`x`) during evaluation, supporting partial derivatives through
             * third order.
             *
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class NaturalSpline2D
                : public NCPA::Cloneable<NaturalSpline2D<FloatType>,
                                         spline2d<FloatType>> {
                    using parent_t
                        = NCPA::Cloneable<NaturalSpline2D<FloatType>,
                                          spline2d<FloatType>>;
                    using clone_t = spline2d<FloatType>;

                public:
                    using clone_t::init;

                    /** @brief Default constructor. */
                    NaturalSpline2D() = default;

                    /** @brief Default virtual destructor. */
                    ~NaturalSpline2D() override = default;

                    /**
                     * @brief Copy constructor.
                     * @param other Spline to copy.
                     */
                    NaturalSpline2D( const NaturalSpline2D<FloatType>& other )
                        = default;

                    /**
                     * @brief Move constructor.
                     * @param source Spline to move from.
                     */
                    NaturalSpline2D(
                        NaturalSpline2D<FloatType>&& source ) noexcept
                        = default;

                    /**
                     * @brief Swap two `NaturalSpline2D` instances.
                     * @param a First spline.
                     * @param b Second spline.
                     */
                    friend void swap(
                        NaturalSpline2D<FloatType>& a,
                        NaturalSpline2D<FloatType>& b ) noexcept {
                        using std::swap;
                        swap( static_cast<clone_t&>( a ),
                              static_cast<clone_t&>( b ) );
                        swap( a._accel, b._accel );
                        swap( a._f_slopes, b._f_slopes );
                        swap( a._new_c, b._new_c );
                        swap( a._new_d, b._new_d );
                        swap( a._node_vals, b._node_vals );
                        swap( a._node_slopes, b._node_slopes );
                        swap( a._ready, b._ready );
                    }

                    /**
                     * @brief Copy-and-swap assignment operator.
                     * @param other Spline to assign from.
                     * @return Reference to `*this`.
                     */
                    NaturalSpline2D<FloatType>& operator=(
                        NaturalSpline2D<FloatType> other ) {
                        swap( *this, other );
                        return *this;
                    }

                    /**
                     * @brief Return `interpolator_type_t::LANL_NATURAL_2D`.
                     * @return `interpolator_type_t::LANL_NATURAL_2D`.
                     */
                    interpolator_type_t interptype() const override {
                        return interpolator_type_t::LANL_NATURAL_2D;
                    }

                    /**
                     * @brief Allocate 2-D grid storage and internal tridiagonal
                     *        workspace buffers.
                     * @param dims Two-element vector `{nx, ny}`.
                     * @throws DimensionsDoNotMatch if `dims.size() != 2`.
                     */
                    void init( std::vector<size_t> dims ) override {
                        this->_check_dimensions( dims );
                        size_t nx = dims.at( 0 );
                        size_t ny = dims.at( 1 );
                        this->clear();
                        clone_t::init( { nx, ny } );
                        if (nx > 0 && ny > 0) {
                            const size_t max_n = std::max( nx, ny );
                            _f_slopes.resize( nx, ny );
                            _new_c.resize( max_n > 1 ? max_n - 1 : 1 );
                            _new_d.resize( max_n );
                            _node_vals.resize( nx );
                            _node_slopes.resize( nx );
                        }
                    }

                    /** @brief Clear grid storage, precomputed slopes, and workspace buffers. */
                    void clear() override {
                        clone_t::clear();
                        _f_slopes.clear();
                        _new_c.clear();
                        _new_d.clear();
                        _node_slopes.clear();
                        _node_vals.clear();
                        _accel[ 0 ] = 0;
                        _accel[ 1 ] = 0;
                        _ready      = false;
                    }

                    /**
                     * @brief Precompute natural cubic spline slopes along axis
                     *        1 (`y`) for each axis 0 (`x`) grid line.
                     * @throws InterpolatorNotReady if either axis contains
                     *         fewer than 2 points.
                     */
                    void ready() override {
                        size_t _length_x = this->axes( 0 ).size();
                        size_t _length_y = this->axes( 1 ).size();
                        if (_length_x < 2 || _length_y < 2) {
                            throw InterpolatorNotReady(
                                "NaturalSpline2D requires at least 2 points "
                                "per axis" );
                        }

                        FloatType dy1, dy2, ai, bi, ci;
                        FloatType di;
                        FloatType *_y_vals = this->axes( 1 ).data();

                        for (size_t nx = 0; nx < _length_x; ++nx) {
                            bi = 2.0 / ( _y_vals[ 1 ] - _y_vals[ 0 ] );
                            ci = 1.0 / ( _y_vals[ 1 ] - _y_vals[ 0 ] );
                            di = 3.0
                               * ( this->f().at( nx, 1 )
                                   - this->f().at( nx, 0 ) )
                               / std::pow( _y_vals[ 1 ] - _y_vals[ 0 ], 2 );

                            _new_c[ 0 ] = ci / bi;
                            _new_d[ 0 ] = di / bi;

                            for (size_t ny = 1; ny < _length_y - 1; ++ny) {
                                dy1 = _y_vals[ ny ] - _y_vals[ ny - 1 ];
                                dy2 = _y_vals[ ny + 1 ] - _y_vals[ ny ];

                                ai = 1.0 / dy1;
                                bi = 2.0 * ( 1.0 / dy1 + 1.0 / dy2 );
                                ci = 1.0 / dy2;
                                di = 3.0
                                   * ( ( this->f().at( nx, ny )
                                         - this->f().at( nx, ny - 1 ) )
                                           / std::pow( dy1, 2 )
                                       + ( this->f().at( nx, ny + 1 )
                                           - this->f().at( nx, ny ) )
                                             / std::pow( dy2, 2 ) );

                                _new_c[ ny ]
                                    = ci / ( bi - _new_c[ ny - 1 ] * ai );
                                _new_d[ ny ] = ( di - _new_d[ ny - 1 ] * ai )
                                             / ( bi - _new_c[ ny - 1 ] * ai );
                            }

                            ai = 1.0
                               / ( _y_vals[ _length_y - 1 ]
                                   - _y_vals[ _length_y - 2 ] );
                            bi = 2.0
                               / ( _y_vals[ _length_y - 1 ]
                                   - _y_vals[ _length_y - 2 ] );
                            di = 3.0
                               * ( this->f().at( nx, _length_y - 1 )
                                   - this->f().at( nx, _length_y - 2 ) )
                               / std::pow( _y_vals[ _length_y - 1 ]
                                               - _y_vals[ _length_y - 2 ],
                                           2 );

                            _new_d[ _length_y - 1 ]
                                = ( di - _new_d[ _length_y - 2 ] * ai )
                                / ( bi - _new_c[ _length_y - 2 ] * ai );

                            _f_slopes.at( nx, _length_y - 1 )
                                = _new_d[ _length_y - 1 ];
                            for (int ny = static_cast<int>( _length_y ) - 2;
                                 ny >= 0; ny--) {
                                _f_slopes.at( nx, static_cast<size_t>( ny ) )
                                    = _new_d[ ny ]
                                    - _new_c[ ny ]
                                          * _f_slopes.at(
                                              nx,
                                              static_cast<size_t>( ny + 1 ) );
                            }
                        }
                        _ready = true;
                    }

                protected:
                    FloatType _eval_f( const FloatType *coords ) override {
                        _make_ready();
                        return _eval_f_2d( coords[ 0 ], coords[ 1 ] );
                    }

                    FloatType _eval_df( const FloatType *coords,
                                        size_t wrt ) override {
                        _make_ready();
                        return _eval_df_2d( coords[ 0 ], coords[ 1 ], wrt );
                    }

                    FloatType _eval_ddf( const FloatType *coords, size_t wrt1,
                                         size_t wrt2 ) override {
                        _make_ready();
                        return _eval_ddf_2d( coords[ 0 ], coords[ 1 ], wrt1,
                                             wrt2 );
                    }

                    FloatType _eval_dddf( const FloatType *coords, size_t wrt1,
                                          size_t wrt2, size_t wrt3 ) override {
                        _make_ready();
                        return _eval_dddf_2d( coords[ 0 ], coords[ 1 ], wrt1,
                                              wrt2, wrt3 );
                    }

                    FloatType _eval_f_2d( FloatType x, FloatType y ) {
                        size_t kx, ky;
                        FloatType dx, X, A, B;
                        FloatType df;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();

                        kx = find_segment( x, _x_vals, _length_x,
                                           _accel[ 0 ] );
                        ky = find_segment( y, _y_vals, _length_y,
                                           _accel[ 1 ] );

                        for (size_t nx = 0; nx < _length_x; nx++) {
                            _node_vals[ nx ] = _eval_node_f( y, nx, ky );
                        }
                        _set_node_slopes();

                        df = _node_vals[ kx + 1 ] - _node_vals[ kx ];
                        dx = _x_vals[ kx + 1 ] - _x_vals[ kx ];

                        X = ( x - _x_vals[ kx ] ) / dx;
                        A = _node_slopes[ kx ] * dx - df;
                        B = -_node_slopes[ kx + 1 ] * dx + df;

                        return _node_vals[ kx ]
                             + X
                                   * ( df
                                       + ( 1.0 - X )
                                             * ( A * ( 1.0 - X ) + B * X ) );
                    }

                    FloatType _eval_df_2d( FloatType x, FloatType y,
                                           size_t n ) {
                        size_t kx, ky;
                        FloatType df, A, B;
                        FloatType dx, X;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();

                        kx = find_segment( x, _x_vals, _length_x,
                                           _accel[ 0 ] );
                        ky = find_segment( y, _y_vals, _length_y,
                                           _accel[ 1 ] );

                        for (size_t nx = 0; nx < _length_x; nx++) {
                            if (n == 0) {
                                _node_vals[ nx ] = _eval_node_f( y, nx, ky );
                            } else {
                                _node_vals[ nx ]
                                    = _eval_node_dfdy( y, nx, ky );
                            }
                        }
                        _set_node_slopes();

                        df = _node_vals[ kx + 1 ] - _node_vals[ kx ];
                        dx = _x_vals[ kx + 1 ] - _x_vals[ kx ];

                        X = ( x - _x_vals[ kx ] ) / dx;
                        A = _node_slopes[ kx ] * dx - df;
                        B = -_node_slopes[ kx + 1 ] * dx + df;

                        if (n == 0) {
                            return df / dx
                                 + ( 1.0 - 2.0 * X )
                                       * ( A * ( 1.0 - X ) + B * X ) / dx
                                 + X * ( 1.0 - X ) * ( B - A ) / dx;
                        } else {
                            return _node_vals[ kx ]
                                 + X
                                       * ( df
                                           + ( 1.0 - X )
                                                 * ( A * ( 1.0 - X )
                                                     + B * X ) );
                        }
                    }

                    FloatType _eval_ddf_2d( FloatType x, FloatType y,
                                            size_t n1, size_t n2 ) {
                        size_t kx, ky;
                        FloatType df, A, B;
                        FloatType dx, X;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();

                        kx = find_segment( x, _x_vals, _length_x,
                                           _accel[ 0 ] );
                        ky = find_segment( y, _y_vals, _length_y,
                                           _accel[ 1 ] );

                        for (size_t nx = 0; nx < _length_x; nx++) {
                            if (n1 + n2 == 0) {
                                _node_vals[ nx ] = _eval_node_f( y, nx, ky );
                            } else if (n1 + n2 == 1) {
                                _node_vals[ nx ]
                                    = _eval_node_dfdy( y, nx, ky );
                            } else {
                                _node_vals[ nx ]
                                    = _eval_node_ddfdydy( y, nx, ky );
                            }
                        }
                        _set_node_slopes();

                        df = _node_vals[ kx + 1 ] - _node_vals[ kx ];
                        dx = _x_vals[ kx + 1 ] - _x_vals[ kx ];

                        X = ( x - _x_vals[ kx ] ) / dx;
                        A = _node_slopes[ kx ] * dx - df;
                        B = -_node_slopes[ kx + 1 ] * dx + df;

                        if (n1 + n2 == 0) {
                            return 2.0 * ( B - 2.0 * A + ( A - B ) * 3.0 * X )
                                 / std::pow( dx, 2 );
                        } else if (n1 + n2 == 1) {
                            return df / dx
                                 + ( 1.0 - 2.0 * X )
                                       * ( A * ( 1.0 - X ) + B * X ) / dx
                                 + X * ( 1.0 - X ) * ( B - A ) / dx;
                        } else {
                            return _node_vals[ kx ]
                                 + X
                                       * ( df
                                           + ( 1.0 - X )
                                                 * ( A * ( 1.0 - X )
                                                     + B * X ) );
                        }
                    }

                    FloatType _eval_dddf_2d( FloatType x, FloatType y,
                                             size_t n1, size_t n2,
                                             size_t n3 ) {
                        size_t kx, ky;
                        FloatType X, dx;
                        FloatType df, A, B;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();

                        kx = find_segment( x, _x_vals, _length_x,
                                           _accel[ 0 ] );
                        ky = find_segment( y, _y_vals, _length_y,
                                           _accel[ 1 ] );

                        size_t dimsum = n1 + n2 + n3;
                        for (size_t nx = 0; nx < _length_x; nx++) {
                            if (dimsum == 0) {
                                _node_vals[ nx ] = _eval_node_f( y, nx, ky );
                            } else if (dimsum == 1) {
                                _node_vals[ nx ]
                                    = _eval_node_dfdy( y, nx, ky );
                            } else if (dimsum == 2) {
                                _node_vals[ nx ]
                                    = _eval_node_ddfdydy( y, nx, ky );
                            } else {
                                _node_vals[ nx ]
                                    = _eval_node_dddfdydydy( y, nx, ky );
                            }
                        }
                        _set_node_slopes();
                        df = _node_vals[ kx + 1 ] - _node_vals[ kx ];
                        dx = _x_vals[ kx + 1 ] - _x_vals[ kx ];

                        X = ( x - _x_vals[ kx ] ) / dx;
                        A = _node_slopes[ kx ] * dx - df;
                        B = -_node_slopes[ kx + 1 ] * dx + df;

                        if (dimsum == 0) {
                            return 6.0 * ( A - B ) / std::pow( dx, 3 );
                        } else if (dimsum == 1) {
                            return 2.0 * ( B - 2.0 * A + ( A - B ) * 3.0 * X )
                                 / std::pow( dx, 2 );
                        } else if (dimsum == 2) {
                            return df / dx
                                 + ( 1.0 - 2.0 * X )
                                       * ( A * ( 1.0 - X ) + B * X ) / dx
                                 + X * ( 1.0 - X ) * ( B - A ) / dx;
                        } else {
                            return _node_vals[ kx ]
                                 + X
                                       * ( df
                                           + ( 1.0 - X )
                                                 * ( A * ( 1.0 - X )
                                                     + B * X ) );
                        }
                    }

                    bool _initialized() const {
                        return !( this->axes( 0 ).empty()
                                  || this->axes( 1 ).empty()
                                  || this->f().size() == 0
                                  || _f_slopes.size() == 0 );
                    }

                    void _make_ready() {
                        if (!_ready) {
                            this->ready();
                        }
                    }

                    FloatType _eval_node_f( FloatType y, size_t nx,
                                            size_t ny ) {
                        FloatType df, A, B;
                        FloatType dy, X;
                        FloatType *_y_vals = this->axes( 1 ).data();

                        df = this->f().at( nx, ny + 1 )
                           - this->f().at( nx, ny );
                        dy = _y_vals[ ny + 1 ] - _y_vals[ ny ];
                        X  = ( y - _y_vals[ ny ] ) / dy;
                        A  = _f_slopes.at( nx, ny ) * dy - df;
                        B  = -_f_slopes.at( nx, ny + 1 ) * dy + df;

                        return this->f().at( nx, ny )
                             + X
                                   * ( df
                                       + ( 1.0 - X )
                                             * ( A * ( 1.0 - X ) + B * X ) );
                    }

                    FloatType _eval_node_dfdy( FloatType y, size_t nx,
                                               size_t ny ) {
                        FloatType df, A, B;
                        FloatType dy, X;
                        FloatType *_y_vals = this->axes( 1 ).data();

                        df = this->f().at( nx, ny + 1 )
                           - this->f().at( nx, ny );
                        dy = _y_vals[ ny + 1 ] - _y_vals[ ny ];
                        X  = ( y - _y_vals[ ny ] ) / dy;
                        A  = _f_slopes.at( nx, ny ) * dy - df;
                        B  = -_f_slopes.at( nx, ny + 1 ) * dy + df;

                        return df / dy
                             + ( 1.0 - 2.0 * X ) * ( A * ( 1.0 - X ) + B * X )
                                   / dy
                             + X * ( 1.0 - X ) * ( B - A ) / dy;
                    }

                    FloatType _eval_node_ddfdydy( FloatType y, size_t nx,
                                                  size_t ny ) {
                        FloatType df, A, B;
                        FloatType dy, X;
                        FloatType *_y_vals = this->axes( 1 ).data();

                        df = this->f().at( nx, ny + 1 )
                           - this->f().at( nx, ny );
                        dy = _y_vals[ ny + 1 ] - _y_vals[ ny ];
                        X  = ( y - _y_vals[ ny ] ) / dy;
                        A  = _f_slopes.at( nx, ny ) * dy - df;
                        B  = -_f_slopes.at( nx, ny + 1 ) * dy + df;

                        return 2.0 * ( B - 2.0 * A + ( A - B ) * 3.0 * X )
                             / std::pow( dy, 2 );
                    }

                    FloatType _eval_node_dddfdydydy( FloatType y, size_t nx,
                                                     size_t ny ) {
                        FloatType df, A, B;
                        FloatType dy, X;
                        FloatType *_y_vals = this->axes( 1 ).data();

                        df = this->f().at( nx, ny + 1 )
                           - this->f().at( nx, ny );
                        dy = _y_vals[ ny + 1 ] - _y_vals[ ny ];

                        X = ( y - _y_vals[ ny ] ) / dy;
                        A = _f_slopes.at( nx, ny ) * dy - df;
                        B = -_f_slopes.at( nx, ny + 1 ) * dy + df;

                        return 6.0 * ( A - B ) / std::pow( dy, 3 );
                    }

                    void _set_node_slopes() {
                        FloatType dx1, dx2, ai, bi, ci;
                        FloatType di;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        size_t _length_x   = this->axes( 0 ).size();

                        bi = 2.0 / ( _x_vals[ 1 ] - _x_vals[ 0 ] );
                        ci = 1.0 / ( _x_vals[ 1 ] - _x_vals[ 0 ] );
                        di = 3.0 * ( _node_vals[ 1 ] - _node_vals[ 0 ] )
                           / std::pow( _x_vals[ 1 ] - _x_vals[ 0 ], 2 );

                        _new_c[ 0 ] = ci / bi;
                        _new_d[ 0 ] = di / bi;

                        for (size_t nx = 1; nx < _length_x - 1; nx++) {
                            dx1 = _x_vals[ nx ] - _x_vals[ nx - 1 ];
                            dx2 = _x_vals[ nx + 1 ] - _x_vals[ nx ];

                            ai = 1.0 / dx1;
                            bi = 2.0 * ( 1.0 / dx1 + 1.0 / dx2 );
                            ci = 1.0 / dx2;
                            di = 3.0
                               * ( ( _node_vals[ nx ] - _node_vals[ nx - 1 ] )
                                       / std::pow( dx1, 2 )
                                   + ( _node_vals[ nx + 1 ]
                                       - _node_vals[ nx ] )
                                         / std::pow( dx2, 2 ) );

                            _new_c[ nx ] = ci / ( bi - _new_c[ nx - 1 ] * ai );
                            _new_d[ nx ] = ( di - _new_d[ nx - 1 ] * ai )
                                         / ( bi - _new_c[ nx - 1 ] * ai );
                        }

                        ai = 1.0
                           / ( _x_vals[ _length_x - 1 ]
                               - _x_vals[ _length_x - 2 ] );
                        bi = 2.0
                           / ( _x_vals[ _length_x - 1 ]
                               - _x_vals[ _length_x - 2 ] );
                        di = 3.0
                           * ( _node_vals[ _length_x - 1 ]
                               - _node_vals[ _length_x - 2 ] )
                           / std::pow( _x_vals[ _length_x - 1 ]
                                           - _x_vals[ _length_x - 2 ],
                                       2 );

                        _new_d[ _length_x - 1 ]
                            = ( di - _new_d[ _length_x - 2 ] * ai )
                            / ( bi - _new_c[ _length_x - 2 ] * ai );

                        _node_slopes[ _length_x - 1 ]
                            = _new_d[ _length_x - 1 ];
                        for (int nx = static_cast<int>( _length_x ) - 2;
                             nx >= 0; nx--) {
                            _node_slopes[ nx ]
                                = _new_d[ nx ]
                                - _new_c[ nx ] * _node_slopes[ nx + 1 ];
                        }
                    }

                    int _accel[ 2 ] = { 0, 0 };
                    NCPA::arrays::SmartArray<2, FloatType> _f_slopes;
                    std::vector<FloatType> _new_c {}, _new_d {}, _node_vals {},
                        _node_slopes {};
                    bool _ready = false;
            };

        }  // namespace LANL
    }  // namespace interpolation
}  // namespace NCPA
#endif

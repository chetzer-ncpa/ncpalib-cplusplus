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
 * @file NCPA/interpolation/lanl/HybridSpline3D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief 3-D hybrid bicubic/natural-cubic spline engine implementing
 *        `spline3d<FloatType>` (LANL InfraGA algorithm).
 *
 * Uses natural cubic splines along the vertical (`z`, axis 2) dimension and
 * bicubic interpolation across the horizontal (`x`, `y`, axes 0 and 1) plane.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 *
 * using namespace NCPA::interpolation;
 *
 * Interpolator<double> interp3d( interpolator_type_t::LANL_HYBRID_3D );
 * interp3d.fill( x_axis, y_axis, z_axis, f_grid_3d );
 * interp3d.ready();
 * double val  = interp3d.eval_f( 1.2, 2.3, 3.4 );
 * double dfdz = interp3d.eval_df( 1.2, 2.3, 3.4, 2 );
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
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace NCPA {
    namespace interpolation {
        namespace LANL {

            /**
             * @brief 3-D hybrid bicubic/natural-cubic spline engine adapted
             *        from LANL InfraGA.
             *
             * Combines natural cubic splines along the vertical axis (`z`,
             * axis 2) with local bicubic Hermite interpolation across the
             * horizontal `(x, y)` plane (axes 0 and 1). Supports function
             * values plus first and second partial derivatives; third
             * derivatives throw `UnsupportedDerivative`.
             *
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class HybridSpline3D
                : public NCPA::Cloneable<HybridSpline3D<FloatType>,
                                         spline3d<FloatType>> {
                    using parent_t
                        = NCPA::Cloneable<HybridSpline3D<FloatType>,
                                          spline3d<FloatType>>;
                    using clone_t = spline3d<FloatType>;

                public:
                    using clone_t::init;

                    /** @brief Default constructor. */
                    HybridSpline3D() = default;

                    /** @brief Default virtual destructor. */
                    ~HybridSpline3D() override = default;

                    /**
                     * @brief Copy constructor.
                     * @param other Spline to copy.
                     */
                    HybridSpline3D( const HybridSpline3D<FloatType>& other )
                        = default;

                    /**
                     * @brief Move constructor.
                     * @param source Spline to move from.
                     */
                    HybridSpline3D(
                        HybridSpline3D<FloatType>&& source ) noexcept
                        = default;

                    /**
                     * @brief Swap two `HybridSpline3D` instances.
                     * @param a First spline.
                     * @param b Second spline.
                     */
                    friend void swap(
                        HybridSpline3D<FloatType>& a,
                        HybridSpline3D<FloatType>& b ) noexcept {
                        using std::swap;
                        swap( static_cast<clone_t&>( a ),
                              static_cast<clone_t&>( b ) );
                        swap( a._accel, b._accel );
                        swap( a._f_slopes, b._f_slopes );
                        swap( a._dfdx_slopes, b._dfdx_slopes );
                        swap( a._dfdy_slopes, b._dfdy_slopes );
                        swap( a._ready, b._ready );
                    }

                    /**
                     * @brief Copy-and-swap assignment operator.
                     * @param other Spline to assign from.
                     * @return Reference to `*this`.
                     */
                    HybridSpline3D<FloatType>& operator=(
                        HybridSpline3D<FloatType> other ) {
                        swap( *this, other );
                        return *this;
                    }

                    /**
                     * @brief Return `interpolator_type_t::LANL_HYBRID_3D`.
                     * @return `interpolator_type_t::LANL_HYBRID_3D`.
                     */
                    interpolator_type_t interptype() const override {
                        return interpolator_type_t::LANL_HYBRID_3D;
                    }

                    /**
                     * @brief Allocate 3-D grid and vertical slope arrays.
                     * @param dims Three-element vector `{nx, ny, nz}`.
                     * @throws DimensionsDoNotMatch if `dims.size() != 3`.
                     */
                    void init( std::vector<size_t> dims ) override {
                        this->_check_dimensions( dims );
                        size_t nx = dims.at( 0 );
                        size_t ny = dims.at( 1 );
                        size_t nz = dims.at( 2 );
                        this->clear();
                        clone_t::init( { nx, ny, nz } );
                        if (nx > 0 && ny > 0 && nz > 0) {
                            _f_slopes.resize( nx, ny, nz );
                            _dfdx_slopes.resize( nx, ny, nz );
                            _dfdy_slopes.resize( nx, ny, nz );
                        }
                    }

                    /** @brief Clear grid data, vertical slope arrays, and segment accelerators. */
                    void clear() override {
                        clone_t::clear();
                        _f_slopes.clear();
                        _dfdx_slopes.clear();
                        _dfdy_slopes.clear();
                        _accel[ 0 ] = 0;
                        _accel[ 1 ] = 0;
                        _accel[ 2 ] = 0;
                        _ready      = false;
                    }

                    /**
                     * @brief Precompute vertical natural cubic spline slopes
                     *        for `f`, `df/dx`, and `df/dy` at every horizontal
                     *        grid column.
                     * @throws InterpolatorNotReady if any axis has fewer than
                     *         2 points.
                     */
                    void ready() override {
                        const size_t _length_x = this->axes( 0 ).size();
                        const size_t _length_y = this->axes( 1 ).size();
                        const size_t _length_z = this->axes( 2 ).size();
                        if (_length_x < 2 || _length_y < 2 || _length_z < 2) {
                            throw InterpolatorNotReady(
                                "HybridSpline3D requires at least 2 points "
                                "per axis" );
                        }

                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        FloatType *_z_vals = this->axes( 2 ).data();

                        FloatType dz1, dz2, ai, bi, ci;
                        FloatType di;
                        std::vector<FloatType> new_c( _length_z - 1,
                                                      FloatType { 0 } );
                        std::vector<FloatType> new_d( _length_z,
                                                      FloatType { 0 } );

                        for (size_t mx = 0; mx < _length_x; mx++) {
                            for (size_t my = 0; my < _length_y; my++) {
                                bi = 2.0 / ( _z_vals[ 1 ] - _z_vals[ 0 ] );
                                ci = 1.0 / ( _z_vals[ 1 ] - _z_vals[ 0 ] );
                                di = 3.0
                                   * ( this->f().at( mx, my, 1 )
                                       - this->f().at( mx, my, 0 ) )
                                   / std::pow( _z_vals[ 1 ] - _z_vals[ 0 ],
                                               2.0 );

                                new_c[ 0 ] = ci / bi;
                                new_d[ 0 ] = di / bi;

                                for (size_t i = 1; i < _length_z - 1; i++) {
                                    dz1 = _z_vals[ i ] - _z_vals[ i - 1 ];
                                    dz2 = _z_vals[ i + 1 ] - _z_vals[ i ];

                                    ai = 1.0 / dz1;
                                    bi = 2.0 * ( 1.0 / dz1 + 1.0 / dz2 );
                                    ci = 1.0 / dz2;
                                    di = 3.0
                                       * ( ( this->f().at( mx, my, i )
                                             - this->f().at( mx, my, i - 1 ) )
                                               / std::pow( dz1, 2.0 )
                                           + ( this->f().at( mx, my, i + 1 )
                                               - this->f().at( mx, my, i ) )
                                                 / std::pow( dz2, 2.0 ) );

                                    new_c[ i ]
                                        = ci / ( bi - new_c[ i - 1 ] * ai );
                                    new_d[ i ] = ( di - new_d[ i - 1 ] * ai )
                                               / ( bi - new_c[ i - 1 ] * ai );
                                }

                                ai = 1.0
                                   / ( _z_vals[ _length_z - 1 ]
                                       - _z_vals[ _length_z - 2 ] );
                                bi = 2.0
                                   / ( _z_vals[ _length_z - 1 ]
                                       - _z_vals[ _length_z - 2 ] );
                                di = 3.0
                                   * ( this->f().at( mx, my, _length_z - 1 )
                                       - this->f().at( mx, my,
                                                       _length_z - 2 ) )
                                   / std::pow( _z_vals[ _length_z - 1 ]
                                                   - _z_vals[ _length_z - 2 ],
                                               2.0 );

                                new_d[ _length_z - 1 ]
                                    = ( di - new_d[ _length_z - 2 ] * ai )
                                    / ( bi - new_c[ _length_z - 2 ] * ai );

                                _f_slopes.at( mx, my, _length_z - 1 )
                                    = new_d[ _length_z - 1 ];
                                for (int i = static_cast<int>( _length_z ) - 2;
                                     i >= 0; i--) {
                                    _f_slopes.at( mx, my,
                                                  static_cast<size_t>( i ) )
                                        = new_d[ i ]
                                        - new_c[ i ]
                                              * _f_slopes.at(
                                                  mx, my,
                                                  static_cast<size_t>(
                                                      i + 1 ) );
                                }
                            }
                        }

                        size_t mx_up, mx_dn, my_up, my_dn;
                        NCPA::arrays::SmartArray<3, FloatType> dfdx(
                            _length_x, _length_y, _length_z );
                        NCPA::arrays::SmartArray<3, FloatType> dfdy(
                            _length_x, _length_y, _length_z );

                        for (size_t mx = 0; mx < _length_x; mx++) {
                            for (size_t my = 0; my < _length_y; my++) {
                                for (size_t mz = 0; mz < _length_z; mz++) {
                                    mx_up = std::min( mx + 1, _length_x - 1 );
                                    my_up = std::min( my + 1, _length_y - 1 );
                                    mx_dn = ( mx > 1 ? mx - 1 : 0 );
                                    my_dn = ( my > 1 ? my - 1 : 0 );

                                    dfdx.at( mx, my, mz )
                                        = ( this->f().at( mx_up, my, mz )
                                            - this->f().at( mx_dn, my, mz ) )
                                        / ( _x_vals[ mx_up ]
                                            - _x_vals[ mx_dn ] );
                                    dfdy.at( mx, my, mz )
                                        = ( this->f().at( mx, my_up, mz )
                                            - this->f().at( mx, my_dn, mz ) )
                                        / ( _y_vals[ my_up ]
                                            - _y_vals[ my_dn ] );
                                }
                            }
                        }

                        for (size_t mx = 0; mx < _length_x; mx++) {
                            for (size_t my = 0; my < _length_y; my++) {
                                bi = 2.0 / ( _z_vals[ 1 ] - _z_vals[ 0 ] );
                                ci = 1.0 / ( _z_vals[ 1 ] - _z_vals[ 0 ] );
                                di = 3.0
                                   * ( dfdx.at( mx, my, 1 )
                                       - dfdx.at( mx, my, 0 ) )
                                   / std::pow( _z_vals[ 1 ] - _z_vals[ 0 ],
                                               2 );

                                new_c[ 0 ] = ci / bi;
                                new_d[ 0 ] = di / bi;

                                for (size_t i = 1; i < _length_z - 1; i++) {
                                    dz1 = _z_vals[ i ] - _z_vals[ i - 1 ];
                                    dz2 = _z_vals[ i + 1 ] - _z_vals[ i ];

                                    ai = 1.0 / dz1;
                                    bi = 2.0 * ( 1.0 / dz1 + 1.0 / dz2 );
                                    ci = 1.0 / dz2;
                                    di = 3.0
                                       * ( ( dfdx.at( mx, my, i )
                                             - dfdx.at( mx, my, i - 1 ) )
                                               / std::pow( dz1, 2 )
                                           + ( dfdx.at( mx, my, i + 1 )
                                               - dfdx.at( mx, my, i ) )
                                                 / std::pow( dz2, 2 ) );

                                    new_c[ i ]
                                        = ci / ( bi - new_c[ i - 1 ] * ai );
                                    new_d[ i ] = ( di - new_d[ i - 1 ] * ai )
                                               / ( bi - new_c[ i - 1 ] * ai );
                                }

                                ai = 1.0
                                   / ( _z_vals[ _length_z - 1 ]
                                       - _z_vals[ _length_z - 2 ] );
                                bi = 2.0
                                   / ( _z_vals[ _length_z - 1 ]
                                       - _z_vals[ _length_z - 2 ] );
                                di = 3.0
                                   * ( dfdx.at( mx, my, _length_z - 1 )
                                       - dfdx.at( mx, my, _length_z - 2 ) )
                                   / std::pow( _z_vals[ _length_z - 1 ]
                                                   - _z_vals[ _length_z - 2 ],
                                               2.0 );

                                new_d[ _length_z - 1 ]
                                    = ( di - new_d[ _length_z - 2 ] * ai )
                                    / ( bi - new_c[ _length_z - 2 ] * ai );
                                _dfdx_slopes.at( mx, my, _length_z - 1 )
                                    = new_d[ _length_z - 1 ];
                                for (int i = static_cast<int>( _length_z ) - 2;
                                     i >= 0; i--) {
                                    _dfdx_slopes.at( mx, my,
                                                     static_cast<size_t>( i ) )
                                        = new_d[ i ]
                                        - new_c[ i ]
                                              * _dfdx_slopes.at(
                                                  mx, my,
                                                  static_cast<size_t>(
                                                      i + 1 ) );
                                }
                            }
                        }

                        for (size_t mx = 0; mx < _length_x; mx++) {
                            for (size_t my = 0; my < _length_y; my++) {
                                bi = 2.0 / ( _z_vals[ 1 ] - _z_vals[ 0 ] );
                                ci = 1.0 / ( _z_vals[ 1 ] - _z_vals[ 0 ] );
                                di = 3.0
                                   * ( dfdy.at( mx, my, 1 )
                                       - dfdy.at( mx, my, 0 ) )
                                   / std::pow( _z_vals[ 1 ] - _z_vals[ 0 ],
                                               2 );

                                new_c[ 0 ] = ci / bi;
                                new_d[ 0 ] = di / bi;

                                for (size_t i = 1; i < _length_z - 1; i++) {
                                    dz1 = _z_vals[ i ] - _z_vals[ i - 1 ];
                                    dz2 = _z_vals[ i + 1 ] - _z_vals[ i ];

                                    ai = 1.0 / dz1;
                                    bi = 2.0 * ( 1.0 / dz1 + 1.0 / dz2 );
                                    ci = 1.0 / dz2;
                                    di = 3.0
                                       * ( ( dfdy.at( mx, my, i )
                                             - dfdy.at( mx, my, i - 1 ) )
                                               / std::pow( dz1, 2 )
                                           + ( dfdy.at( mx, my, i + 1 )
                                               - dfdy.at( mx, my, i ) )
                                                 / std::pow( dz2, 2 ) );

                                    new_c[ i ]
                                        = ci / ( bi - new_c[ i - 1 ] * ai );
                                    new_d[ i ] = ( di - new_d[ i - 1 ] * ai )
                                               / ( bi - new_c[ i - 1 ] * ai );
                                }

                                ai = 1.0
                                   / ( _z_vals[ _length_z - 1 ]
                                       - _z_vals[ _length_z - 2 ] );
                                bi = 2.0
                                   / ( _z_vals[ _length_z - 1 ]
                                       - _z_vals[ _length_z - 2 ] );
                                di = 3.0
                                   * ( dfdy.at( mx, my, _length_z - 1 )
                                       - dfdy.at( mx, my, _length_z - 2 ) )
                                   / std::pow( _z_vals[ _length_z - 1 ]
                                                   - _z_vals[ _length_z - 2 ],
                                               2.0 );

                                new_d[ _length_z - 1 ]
                                    = ( di - new_d[ _length_z - 2 ] * ai )
                                    / ( bi - new_c[ _length_z - 2 ] * ai );
                                _dfdy_slopes.at( mx, my, _length_z - 1 )
                                    = new_d[ _length_z - 1 ];
                                for (int i = static_cast<int>( _length_z ) - 2;
                                     i >= 0; i--) {
                                    _dfdy_slopes.at( mx, my,
                                                     static_cast<size_t>( i ) )
                                        = new_d[ i ]
                                        - new_c[ i ]
                                              * _dfdy_slopes.at(
                                                  mx, my,
                                                  static_cast<size_t>(
                                                      i + 1 ) );
                                }
                            }
                        }
                        _ready = true;
                    }

                protected:
                    FloatType _eval_f( const FloatType *coords ) override {
                        _make_ready();
                        return _eval_f_3d( coords[ 0 ], coords[ 1 ],
                                           coords[ 2 ] );
                    }

                    FloatType _eval_df( const FloatType *coords,
                                        size_t wrt ) override {
                        _make_ready();
                        return _eval_df_3d( coords[ 0 ], coords[ 1 ],
                                            coords[ 2 ], wrt );
                    }

                    FloatType _eval_ddf( const FloatType *coords, size_t wrt1,
                                         size_t wrt2 ) override {
                        _make_ready();
                        return _eval_ddf_3d( coords[ 0 ], coords[ 1 ],
                                             coords[ 2 ], wrt1, wrt2 );
                    }

                    FloatType _eval_dddf( const FloatType *, size_t, size_t,
                                          size_t ) override {
                        throw UnsupportedDerivative(
                            "3rd derivatives not defined for hybrid 3-D "
                            "interpolators." );
                    }

                    void _make_ready() {
                        if (!_ready) {
                            this->ready();
                        }
                    }

                    FloatType _eval_f_3d( FloatType x, FloatType y,
                                          FloatType z ) {
                        size_t kx, ky, kz;
                        FloatType dx, dy, x_scaled, y_scaled;
                        FloatType result, X_vec[ 16 ], A_vec[ 16 ];
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        FloatType *_z_vals = this->axes( 2 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t _length_z   = this->axes( 2 ).size();

                        kx = find_segment( x, _x_vals, _length_x,
                                           _accel[ 0 ] );
                        ky = find_segment( y, _y_vals, _length_y,
                                           _accel[ 1 ] );
                        kz = find_segment( z, _z_vals, _length_z,
                                           _accel[ 2 ] );

                        dx       = _x_vals[ kx + 1 ] - _x_vals[ kx ];
                        x_scaled = ( x - _x_vals[ kx ] ) / dx;
                        dy       = _y_vals[ ky + 1 ] - _y_vals[ ky ];
                        y_scaled = ( y - _y_vals[ ky ] ) / dy;

                        X_vec[ 0 ] = _eval_node_f( z, kx, ky, kz );
                        X_vec[ 8 ] = _finite_diff_dfdy( z, kx, ky, kz ) * dy;
                        X_vec[ 1 ] = _eval_node_f( z, kx + 1, ky, kz );
                        X_vec[ 9 ]
                            = _finite_diff_dfdy( z, kx + 1, ky, kz ) * dy;
                        X_vec[ 2 ] = _eval_node_f( z, kx, ky + 1, kz );
                        X_vec[ 10 ]
                            = _finite_diff_dfdy( z, kx, ky + 1, kz ) * dy;
                        X_vec[ 3 ] = _eval_node_f( z, kx + 1, ky + 1, kz );
                        X_vec[ 11 ]
                            = _finite_diff_dfdy( z, kx + 1, ky + 1, kz ) * dy;

                        X_vec[ 4 ] = _finite_diff_dfdx( z, kx, ky, kz ) * dx;
                        X_vec[ 12 ]
                            = _finite_diff_ddfdxdy( z, kx, ky, kz ) * dx * dy;
                        X_vec[ 5 ]
                            = _finite_diff_dfdx( z, kx + 1, ky, kz ) * dx;
                        X_vec[ 13 ] = _finite_diff_ddfdxdy( z, kx + 1, ky, kz )
                                    * dx * dy;
                        X_vec[ 6 ]
                            = _finite_diff_dfdx( z, kx, ky + 1, kz ) * dx;
                        X_vec[ 14 ] = _finite_diff_ddfdxdy( z, kx, ky + 1, kz )
                                    * dx * dy;
                        X_vec[ 7 ]
                            = _finite_diff_dfdx( z, kx + 1, ky + 1, kz ) * dx;
                        X_vec[ 15 ]
                            = _finite_diff_ddfdxdy( z, kx + 1, ky + 1, kz )
                            * dx * dy;

                        for (size_t j = 0; j < 16; j++) {
                            A_vec[ j ] = 0.0;
                            for (size_t k = 0; k < 16; k++) {
                                A_vec[ j ]
                                    += constants<FloatType>::
                                           bicubic_conversion_matrix[ j ][ k ]
                                     * X_vec[ k ];
                            }
                        }

                        result = 0.0;
                        for (size_t k1 = 0; k1 < 4; k1++) {
                            for (size_t k2 = 0; k2 < 4; k2++) {
                                result += A_vec[ k2 * 4 + k1 ]
                                        * std::pow( x_scaled, k1 )
                                        * std::pow( y_scaled, k2 );
                            }
                        }

                        return result;
                    }

                    FloatType _eval_df_3d( FloatType x, FloatType y,
                                           FloatType z, size_t n ) {
                        size_t kx, ky, kz;
                        FloatType dx, dy, x_scaled, y_scaled;
                        FloatType X_vec[ 16 ], A_vec[ 16 ], result;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        FloatType *_z_vals = this->axes( 2 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t _length_z   = this->axes( 2 ).size();

                        kx = find_segment( x, _x_vals, _length_x,
                                           _accel[ 0 ] );
                        ky = find_segment( y, _y_vals, _length_y,
                                           _accel[ 1 ] );
                        kz = find_segment( z, _z_vals, _length_z,
                                           _accel[ 2 ] );

                        dx       = _x_vals[ kx + 1 ] - _x_vals[ kx ];
                        x_scaled = ( x - _x_vals[ kx ] ) / dx;
                        dy       = _y_vals[ ky + 1 ] - _y_vals[ ky ];
                        y_scaled = ( y - _y_vals[ ky ] ) / dy;

                        if (n == 0 || n == 1) {
                            X_vec[ 0 ] = _eval_node_f( z, kx, ky, kz );
                            X_vec[ 8 ]
                                = _finite_diff_dfdy( z, kx, ky, kz ) * dy;
                            X_vec[ 1 ] = _eval_node_f( z, kx + 1, ky, kz );
                            X_vec[ 9 ]
                                = _finite_diff_dfdy( z, kx + 1, ky, kz ) * dy;
                            X_vec[ 2 ] = _eval_node_f( z, kx, ky + 1, kz );
                            X_vec[ 10 ]
                                = _finite_diff_dfdy( z, kx, ky + 1, kz ) * dy;
                            X_vec[ 3 ] = _eval_node_f( z, kx + 1, ky + 1, kz );
                            X_vec[ 11 ]
                                = _finite_diff_dfdy( z, kx + 1, ky + 1, kz )
                                * dy;

                            X_vec[ 4 ]
                                = _finite_diff_dfdx( z, kx, ky, kz ) * dx;
                            X_vec[ 12 ] = _finite_diff_ddfdxdy( z, kx, ky, kz )
                                        * dx * dy;
                            X_vec[ 5 ]
                                = _finite_diff_dfdx( z, kx + 1, ky, kz ) * dx;
                            X_vec[ 13 ]
                                = _finite_diff_ddfdxdy( z, kx + 1, ky, kz )
                                * dx * dy;
                            X_vec[ 6 ]
                                = _finite_diff_dfdx( z, kx, ky + 1, kz ) * dx;
                            X_vec[ 14 ]
                                = _finite_diff_ddfdxdy( z, kx, ky + 1, kz )
                                * dx * dy;
                            X_vec[ 7 ]
                                = _finite_diff_dfdx( z, kx + 1, ky + 1, kz )
                                * dx;
                            X_vec[ 15 ]
                                = _finite_diff_ddfdxdy( z, kx + 1, ky + 1, kz )
                                * dx * dy;
                        } else {
                            X_vec[ 0 ] = _eval_node_dfdz( z, kx, ky, kz );
                            X_vec[ 8 ]
                                = _finite_diff_ddfdydz( z, kx, ky, kz ) * dy;
                            X_vec[ 1 ] = _eval_node_dfdz( z, kx + 1, ky, kz );
                            X_vec[ 9 ]
                                = _finite_diff_ddfdydz( z, kx + 1, ky, kz )
                                * dy;
                            X_vec[ 2 ] = _eval_node_dfdz( z, kx, ky + 1, kz );
                            X_vec[ 10 ]
                                = _finite_diff_ddfdydz( z, kx, ky + 1, kz )
                                * dy;
                            X_vec[ 3 ]
                                = _eval_node_dfdz( z, kx + 1, ky + 1, kz );
                            X_vec[ 11 ]
                                = _finite_diff_ddfdydz( z, kx + 1, ky + 1, kz )
                                * dy;

                            X_vec[ 4 ]
                                = _finite_diff_ddfdxdz( z, kx, ky, kz ) * dx;
                            X_vec[ 12 ]
                                = _finite_diff_dddfdxdydz( z, kx, ky, kz ) * dx
                                * dy;
                            X_vec[ 5 ]
                                = _finite_diff_ddfdxdz( z, kx + 1, ky, kz )
                                * dx;
                            X_vec[ 13 ]
                                = _finite_diff_dddfdxdydz( z, kx + 1, ky, kz )
                                * dx * dy;
                            X_vec[ 6 ]
                                = _finite_diff_ddfdxdz( z, kx, ky + 1, kz )
                                * dx;
                            X_vec[ 14 ]
                                = _finite_diff_dddfdxdydz( z, kx, ky + 1, kz )
                                * dx * dy;
                            X_vec[ 7 ]
                                = _finite_diff_ddfdxdz( z, kx + 1, ky + 1, kz )
                                * dx;
                            X_vec[ 15 ] = _finite_diff_dddfdxdydz( z, kx + 1,
                                                                   ky + 1, kz )
                                        * dx * dy;
                        }

                        for (size_t j = 0; j < 16; j++) {
                            A_vec[ j ] = 0;
                            for (size_t k = 0; k < 16; k++) {
                                A_vec[ j ]
                                    += constants<FloatType>::
                                           bicubic_conversion_matrix[ j ][ k ]
                                     * X_vec[ k ];
                            }
                        }

                        result = 0.0;
                        if (n == 0) {
                            for (size_t k1 = 1; k1 < 4; k1++) {
                                for (size_t k2 = 0; k2 < 4; k2++) {
                                    result += A_vec[ k2 * 4 + k1 ]
                                            * std::pow( x_scaled, k1 - 1 )
                                            * std::pow( y_scaled, k2 )
                                            * (FloatType)( k1 ) / dx;
                                }
                            }
                        } else if (n == 1) {
                            for (size_t k1 = 0; k1 < 4; k1++) {
                                for (size_t k2 = 1; k2 < 4; k2++) {
                                    result += A_vec[ k2 * 4 + k1 ]
                                            * std::pow( x_scaled, k1 )
                                            * std::pow( y_scaled, k2 - 1 )
                                            * (FloatType)( k2 ) / dy;
                                }
                            }
                        } else {
                            for (size_t k1 = 0; k1 < 4; k1++) {
                                for (size_t k2 = 0; k2 < 4; k2++) {
                                    result += A_vec[ k2 * 4 + k1 ]
                                            * std::pow( x_scaled, k1 )
                                            * std::pow( y_scaled, k2 );
                                }
                            }
                        }

                        return result;
                    }

                    FloatType _eval_ddf_3d( FloatType x, FloatType y,
                                            FloatType z, size_t n1,
                                            size_t n2 ) {
                        size_t kx, ky, kz;
                        FloatType dx, dy, x_scaled, y_scaled;
                        FloatType X_vec[ 16 ], A_vec[ 16 ], result;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        FloatType *_z_vals = this->axes( 2 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t _length_z   = this->axes( 2 ).size();

                        kx = find_segment( x, _x_vals, _length_x,
                                           _accel[ 0 ] );
                        ky = find_segment( y, _y_vals, _length_y,
                                           _accel[ 1 ] );
                        kz = find_segment( z, _z_vals, _length_z,
                                           _accel[ 2 ] );

                        dx       = _x_vals[ kx + 1 ] - _x_vals[ kx ];
                        x_scaled = ( x - _x_vals[ kx ] ) / dx;
                        dy       = _y_vals[ ky + 1 ] - _y_vals[ ky ];
                        y_scaled = ( y - _y_vals[ ky ] ) / dy;

                        if (n1 == 0 && n2 == 0) {
                            X_vec[ 0 ] = _eval_node_dfdx( z, kx, ky, kz );
                            X_vec[ 8 ]
                                = _finite_diff_ddfdxdy( z, kx, ky, kz ) * dy;
                            X_vec[ 1 ] = _eval_node_dfdx( z, kx + 1, ky, kz );
                            X_vec[ 9 ]
                                = _finite_diff_ddfdxdy( z, kx + 1, ky, kz )
                                * dy;
                            X_vec[ 2 ] = _eval_node_dfdx( z, kx, ky + 1, kz );
                            X_vec[ 10 ]
                                = _finite_diff_ddfdxdy( z, kx, ky + 1, kz )
                                * dy;
                            X_vec[ 3 ]
                                = _eval_node_dfdx( z, kx + 1, ky + 1, kz );
                            X_vec[ 11 ]
                                = _finite_diff_ddfdxdy( z, kx + 1, ky + 1, kz )
                                * dy;

                            X_vec[ 4 ]
                                = _finite_diff_ddfdxdx( z, kx, ky, kz ) * dx;
                            X_vec[ 12 ]
                                = _finite_diff_dddfdxdxdy( z, kx, ky, kz ) * dx
                                * dy;
                            X_vec[ 5 ]
                                = _finite_diff_ddfdxdx( z, kx + 1, ky, kz )
                                * dx;
                            X_vec[ 13 ]
                                = _finite_diff_dddfdxdxdy( z, kx + 1, ky, kz )
                                * dx * dy;
                            X_vec[ 6 ]
                                = _finite_diff_ddfdxdx( z, kx, ky + 1, kz )
                                * dx;
                            X_vec[ 14 ]
                                = _finite_diff_dddfdxdxdy( z, kx, ky + 1, kz )
                                * dx * dy;
                            X_vec[ 7 ]
                                = _finite_diff_ddfdxdx( z, kx + 1, ky + 1, kz )
                                * dx;
                            X_vec[ 15 ] = _finite_diff_dddfdxdxdy( z, kx + 1,
                                                                   ky + 1, kz )
                                        * dx * dy;
                        } else if (n1 == 1 && n2 == 1) {
                            X_vec[ 0 ] = _eval_node_dfdy( z, kx, ky, kz );
                            X_vec[ 8 ]
                                = _finite_diff_ddfdydy( z, kx, ky, kz ) * dy;
                            X_vec[ 1 ] = _eval_node_dfdy( z, kx + 1, ky, kz );
                            X_vec[ 9 ]
                                = _finite_diff_ddfdydy( z, kx + 1, ky, kz )
                                * dy;
                            X_vec[ 2 ] = _eval_node_dfdy( z, kx, ky + 1, kz );
                            X_vec[ 10 ]
                                = _finite_diff_ddfdydy( z, kx, ky + 1, kz )
                                * dy;
                            X_vec[ 3 ]
                                = _eval_node_dfdy( z, kx + 1, ky + 1, kz );
                            X_vec[ 11 ]
                                = _finite_diff_ddfdydy( z, kx + 1, ky + 1, kz )
                                * dy;

                            X_vec[ 4 ]
                                = _finite_diff_ddfdxdy( z, kx, ky, kz ) * dx;
                            X_vec[ 12 ]
                                = _finite_diff_dddfdxdydy( z, kx, ky, kz ) * dx
                                * dy;
                            X_vec[ 5 ]
                                = _finite_diff_ddfdxdy( z, kx + 1, ky, kz )
                                * dx;
                            X_vec[ 13 ]
                                = _finite_diff_dddfdxdydy( z, kx + 1, ky, kz )
                                * dx * dy;
                            X_vec[ 6 ]
                                = _finite_diff_ddfdxdy( z, kx, ky + 1, kz )
                                * dx;
                            X_vec[ 14 ]
                                = _finite_diff_dddfdxdydy( z, kx, ky + 1, kz )
                                * dx * dy;
                            X_vec[ 7 ]
                                = _finite_diff_ddfdxdy( z, kx + 1, ky + 1, kz )
                                * dx;
                            X_vec[ 15 ] = _finite_diff_dddfdxdydy( z, kx + 1,
                                                                   ky + 1, kz )
                                        * dx * dy;
                        } else if (n1 == 2 && n2 == 2) {
                            X_vec[ 0 ] = _eval_node_ddfdzdz( z, kx, ky, kz );
                            X_vec[ 8 ]
                                = _finite_diff_dddfdydzdz( z, kx, ky, kz )
                                * dy;
                            X_vec[ 1 ]
                                = _eval_node_ddfdzdz( z, kx + 1, ky, kz );
                            X_vec[ 9 ]
                                = _finite_diff_dddfdydzdz( z, kx + 1, ky, kz )
                                * dy;
                            X_vec[ 2 ]
                                = _eval_node_ddfdzdz( z, kx, ky + 1, kz );
                            X_vec[ 10 ]
                                = _finite_diff_dddfdydzdz( z, kx, ky + 1, kz )
                                * dy;
                            X_vec[ 3 ]
                                = _eval_node_ddfdzdz( z, kx + 1, ky + 1, kz );
                            X_vec[ 11 ] = _finite_diff_dddfdydzdz( z, kx + 1,
                                                                   ky + 1, kz )
                                        * dy;

                            X_vec[ 4 ]
                                = _finite_diff_dddfdxdzdz( z, kx, ky, kz )
                                * dx;
                            X_vec[ 12 ]
                                = _finite_diff_ddddfdxdydzdz( z, kx, ky, kz )
                                * dx * dy;
                            X_vec[ 5 ]
                                = _finite_diff_dddfdxdzdz( z, kx + 1, ky, kz )
                                * dx;
                            X_vec[ 13 ] = _finite_diff_ddddfdxdydzdz(
                                              z, kx + 1, ky, kz )
                                        * dx * dy;
                            X_vec[ 6 ]
                                = _finite_diff_dddfdxdzdz( z, kx, ky + 1, kz )
                                * dx;
                            X_vec[ 14 ] = _finite_diff_ddddfdxdydzdz(
                                              z, kx, ky + 1, kz )
                                        * dx * dy;
                            X_vec[ 7 ] = _finite_diff_dddfdxdzdz( z, kx + 1,
                                                                  ky + 1, kz )
                                       * dx;
                            X_vec[ 15 ] = _finite_diff_ddddfdxdydzdz(
                                              z, kx + 1, ky + 1, kz )
                                        * dx * dy;
                        } else if (( n1 == 0 && n2 == 1 )
                                   || ( n1 == 1 && n2 == 0 )) {
                            X_vec[ 0 ] = _eval_node_f( z, kx, ky, kz );
                            X_vec[ 8 ]
                                = _finite_diff_dfdy( z, kx, ky, kz ) * dy;
                            X_vec[ 1 ] = _eval_node_f( z, kx + 1, ky, kz );
                            X_vec[ 9 ]
                                = _finite_diff_dfdy( z, kx + 1, ky, kz ) * dy;
                            X_vec[ 2 ] = _eval_node_f( z, kx, ky + 1, kz );
                            X_vec[ 10 ]
                                = _finite_diff_dfdy( z, kx, ky + 1, kz ) * dy;
                            X_vec[ 3 ] = _eval_node_f( z, kx + 1, ky + 1, kz );
                            X_vec[ 11 ]
                                = _finite_diff_dfdy( z, kx + 1, ky + 1, kz )
                                * dy;

                            X_vec[ 4 ]
                                = _finite_diff_dfdx( z, kx, ky, kz ) * dx;
                            X_vec[ 12 ] = _finite_diff_ddfdxdy( z, kx, ky, kz )
                                        * dx * dy;
                            X_vec[ 5 ]
                                = _finite_diff_dfdx( z, kx + 1, ky, kz ) * dx;
                            X_vec[ 13 ]
                                = _finite_diff_ddfdxdy( z, kx + 1, ky, kz )
                                * dx * dy;
                            X_vec[ 6 ]
                                = _finite_diff_dfdx( z, kx, ky + 1, kz ) * dx;
                            X_vec[ 14 ]
                                = _finite_diff_ddfdxdy( z, kx, ky + 1, kz )
                                * dx * dy;
                            X_vec[ 7 ]
                                = _finite_diff_dfdx( z, kx + 1, ky + 1, kz )
                                * dx;
                            X_vec[ 15 ]
                                = _finite_diff_ddfdxdy( z, kx + 1, ky + 1, kz )
                                * dx * dy;
                        } else if (( n1 == 0 && n2 == 2 )
                                   || ( n1 == 2 && n2 == 0 )
                                   || ( n1 == 1 && n2 == 2 )
                                   || ( n1 == 2 && n2 == 1 )) {
                            X_vec[ 0 ] = _eval_node_dfdz( z, kx, ky, kz );
                            X_vec[ 8 ]
                                = _finite_diff_ddfdydz( z, kx, ky, kz ) * dy;
                            X_vec[ 1 ] = _eval_node_dfdz( z, kx + 1, ky, kz );
                            X_vec[ 9 ]
                                = _finite_diff_ddfdydz( z, kx + 1, ky, kz )
                                * dy;
                            X_vec[ 2 ] = _eval_node_dfdz( z, kx, ky + 1, kz );
                            X_vec[ 10 ]
                                = _finite_diff_ddfdydz( z, kx, ky + 1, kz )
                                * dy;
                            X_vec[ 3 ]
                                = _eval_node_dfdz( z, kx + 1, ky + 1, kz );
                            X_vec[ 11 ]
                                = _finite_diff_ddfdydz( z, kx + 1, ky + 1, kz )
                                * dy;

                            X_vec[ 4 ]
                                = _finite_diff_ddfdxdz( z, kx, ky, kz ) * dx;
                            X_vec[ 12 ]
                                = _finite_diff_dddfdxdydz( z, kx, ky, kz ) * dx
                                * dy;
                            X_vec[ 5 ]
                                = _finite_diff_ddfdxdz( z, kx + 1, ky, kz )
                                * dx;
                            X_vec[ 13 ]
                                = _finite_diff_dddfdxdydz( z, kx + 1, ky, kz )
                                * dx * dy;
                            X_vec[ 6 ]
                                = _finite_diff_ddfdxdz( z, kx, ky + 1, kz )
                                * dx;
                            X_vec[ 14 ]
                                = _finite_diff_dddfdxdydz( z, kx, ky + 1, kz )
                                * dx * dy;
                            X_vec[ 7 ]
                                = _finite_diff_ddfdxdz( z, kx + 1, ky + 1, kz )
                                * dx;
                            X_vec[ 15 ] = _finite_diff_dddfdxdydz( z, kx + 1,
                                                                   ky + 1, kz )
                                        * dx * dy;
                        }

                        for (size_t j = 0; j < 16; j++) {
                            A_vec[ j ] = 0.0;
                            for (size_t k = 0; k < 16; k++) {
                                A_vec[ j ]
                                    += constants<FloatType>::
                                           bicubic_conversion_matrix[ j ][ k ]
                                     * X_vec[ k ];
                            }
                        }

                        result = 0.0;
                        if (n1 == 2 && n2 == 2) {
                            for (size_t k1 = 0; k1 < 4; k1++) {
                                for (size_t k2 = 0; k2 < 4; k2++) {
                                    result += A_vec[ k2 * 4 + k1 ]
                                            * std::pow( x_scaled, k1 )
                                            * std::pow( y_scaled, k2 );
                                }
                            }
                        } else if (( n1 == 0 && n2 == 0 )
                                   || ( n1 == 0 && n2 == 2 )
                                   || ( n1 == 2 && n2 == 0 )) {
                            for (size_t k1 = 1; k1 < 4; k1++) {
                                for (size_t k2 = 0; k2 < 4; k2++) {
                                    result += A_vec[ k2 * 4 + k1 ]
                                            * std::pow( x_scaled, k1 - 1 )
                                            * std::pow( y_scaled, k2 )
                                            * (FloatType)( k1 ) / dx;
                                }
                            }
                        } else if (( n1 == 1 && n2 == 1 )
                                   || ( n1 == 1 && n2 == 2 )
                                   || ( n1 == 2 && n2 == 1 )) {
                            for (size_t k1 = 0; k1 < 4; k1++) {
                                for (size_t k2 = 1; k2 < 4; k2++) {
                                    result += A_vec[ k2 * 4 + k1 ]
                                            * std::pow( x_scaled, k1 )
                                            * std::pow( y_scaled, k2 - 1 )
                                            * (FloatType)( k2 ) / dy;
                                }
                            }
                        } else {
                            for (size_t k1 = 1; k1 < 4; k1++) {
                                for (size_t k2 = 1; k2 < 4; k2++) {
                                    result += A_vec[ k2 * 4 + k1 ]
                                            * std::pow( x_scaled, k1 - 1 )
                                            * std::pow( y_scaled, k2 - 1 )
                                            * (FloatType)( k1 * k2 )
                                            / ( dx * dy );
                                }
                            }
                        }

                        return result;
                    }

                    FloatType _eval_node_f( FloatType z, size_t kx, size_t ky,
                                            size_t kz ) {
                        FloatType dz, X;
                        FloatType df, A, B;
                        FloatType *_z_vals = this->axes( 2 ).data();

                        dz = _z_vals[ kz + 1 ] - _z_vals[ kz ];
                        X  = ( z - _z_vals[ kz ] ) / dz;

                        df = this->f().at( kx, ky, kz + 1 )
                           - this->f().at( kx, ky, kz );
                        A = _f_slopes.at( kx, ky, kz ) * dz - df;
                        B = -_f_slopes.at( kx, ky, kz + 1 ) * dz + df;

                        return this->f().at( kx, ky, kz )
                             + X
                                   * ( df
                                       + ( 1.0 - X )
                                             * ( A * ( 1.0 - X ) + B * X ) );
                    }

                    FloatType _eval_node_dfdx( FloatType z, size_t kx,
                                               size_t ky, size_t kz ) {
                        size_t kx_up, kx_dn;
                        FloatType dfdx_kz, dfdx_kzp1, df, A, B;
                        FloatType dz, X;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_z_vals = this->axes( 2 ).data();
                        size_t _length_x   = this->axes( 0 ).size();

                        kx_up = std::min( kx + 1, _length_x - 1 );
                        kx_dn = ( kx > 0 ? kx - 1 : 0 );

                        dfdx_kz = ( this->f().at( kx_up, ky, kz )
                                    - this->f().at( kx_dn, ky, kz ) )
                                / ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] );
                        dfdx_kzp1 = ( this->f().at( kx_up, ky, kz + 1 )
                                      - this->f().at( kx_dn, ky, kz + 1 ) )
                                  / ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] );

                        dz = _z_vals[ kz + 1 ] - _z_vals[ kz ];
                        X  = ( z - _z_vals[ kz ] ) / dz;

                        df = dfdx_kzp1 - dfdx_kz;
                        A  = _dfdx_slopes.at( kx, ky, kz ) * dz - df;
                        B  = -_dfdx_slopes.at( kx, ky, kz + 1 ) * dz + df;

                        return dfdx_kz
                             + X
                                   * ( df
                                       + ( 1.0 - X )
                                             * ( A * ( 1.0 - X ) + B * X ) );
                    }

                    FloatType _eval_node_dfdy( FloatType z, size_t kx,
                                               size_t ky, size_t kz ) {
                        size_t ky_up, ky_dn;
                        FloatType dfdy_kz, dfdy_kzp1, df, A, B;
                        FloatType dz, X;
                        FloatType *_y_vals = this->axes( 1 ).data();
                        FloatType *_z_vals = this->axes( 2 ).data();
                        size_t _length_y   = this->axes( 1 ).size();

                        ky_up = std::min( ky + 1, _length_y - 1 );
                        ky_dn = ( ky > 1 ? ky - 1 : 0 );

                        dfdy_kz = ( this->f().at( kx, ky_up, kz )
                                    - this->f().at( kx, ky_dn, kz ) )
                                / ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] );
                        dfdy_kzp1 = ( this->f().at( kx, ky_up, kz + 1 )
                                      - this->f().at( kx, ky_dn, kz + 1 ) )
                                  / ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] );

                        dz = _z_vals[ kz + 1 ] - _z_vals[ kz ];
                        X  = ( z - _z_vals[ kz ] ) / dz;

                        // MODIFIED FROM UPSTREAM LANL InfraGA:
                        // Use _dfdy_slopes (the vertical cubic slopes of
                        // df/dy computed in ready()) instead of _dfdx_slopes.
                        df = dfdy_kzp1 - dfdy_kz;
                        A  = _dfdy_slopes.at( kx, ky, kz ) * dz - df;
                        B  = -_dfdy_slopes.at( kx, ky, kz + 1 ) * dz + df;

                        return dfdy_kz
                             + X
                                   * ( df
                                       + ( 1.0 - X )
                                             * ( A * ( 1.0 - X ) + B * X ) );
                    }

                    FloatType _eval_node_dfdz( FloatType z, size_t kx,
                                               size_t ky, size_t kz ) {
                        FloatType dz, X;
                        FloatType df, A, B;
                        FloatType *_z_vals = this->axes( 2 ).data();

                        dz = _z_vals[ kz + 1 ] - _z_vals[ kz ];
                        X  = ( z - _z_vals[ kz ] ) / dz;

                        df = this->f().at( kx, ky, kz + 1 )
                           - this->f().at( kx, ky, kz );
                        A = _f_slopes.at( kx, ky, kz ) * dz - df;
                        B = -_f_slopes.at( kx, ky, kz + 1 ) * dz + df;

                        return df / dz
                             + ( 1.0 - 2.0 * X ) * ( A * ( 1.0 - X ) + B * X )
                                   / dz
                             + X * ( 1.0 - X ) * ( B - A ) / dz;
                    }

                    FloatType _eval_node_ddfdxdz( FloatType z, size_t kx,
                                                  size_t ky, size_t kz ) {
                        size_t kx_up, kx_dn;
                        FloatType dfdx_kz, dfdx_kzp1, df, A, B;
                        FloatType dz, X;
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_z_vals = this->axes( 2 ).data();
                        size_t _length_x   = this->axes( 0 ).size();

                        kx_up = std::min( kx + 1, _length_x - 1 );
                        kx_dn = ( kx > 0 ? kx - 1 : 0 );

                        dfdx_kz = ( this->f().at( kx_up, ky, kz )
                                    - this->f().at( kx_dn, ky, kz ) )
                                / ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] );
                        dfdx_kzp1 = ( this->f().at( kx_up, ky, kz + 1 )
                                      - this->f().at( kx_dn, ky, kz + 1 ) )
                                  / ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] );

                        dz = _z_vals[ kz + 1 ] - _z_vals[ kz ];
                        X  = ( z - _z_vals[ kz ] ) / dz;

                        df = dfdx_kzp1 - dfdx_kz;
                        A  = _dfdx_slopes.at( kx, ky, kz ) * dz - df;
                        B  = -_dfdx_slopes.at( kx, ky, kz + 1 ) * dz + df;

                        return df / dz
                             + ( 1.0 - 2.0 * X ) * ( A * ( 1.0 - X ) + B * X )
                                   / dz
                             + X * ( 1.0 - X ) * ( B - A ) / dz;
                    }

                    FloatType _eval_node_ddfdydz( FloatType z, size_t kx,
                                                  size_t ky, size_t kz ) {
                        size_t ky_up, ky_dn;
                        FloatType dfdy_kz, dfdy_kzp1, df, A, B;
                        FloatType dz, X;
                        FloatType *_y_vals = this->axes( 1 ).data();
                        FloatType *_z_vals = this->axes( 2 ).data();
                        size_t _length_y   = this->axes( 1 ).size();

                        ky_up = std::min( ky + 1, _length_y - 1 );
                        ky_dn = ( ky > 0 ? ky - 1 : 0 );

                        dfdy_kz = ( this->f().at( kx, ky_up, kz )
                                    - this->f().at( kx, ky_dn, kz ) )
                                / ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] );
                        dfdy_kzp1 = ( this->f().at( kx, ky_up, kz + 1 )
                                      - this->f().at( kx, ky_dn, kz + 1 ) )
                                  / ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] );

                        dz = _z_vals[ kz + 1 ] - _z_vals[ kz ];
                        X  = ( z - _z_vals[ kz ] ) / dz;

                        // MODIFIED FROM UPSTREAM LANL InfraGA:
                        // Use _dfdy_slopes (the vertical cubic slopes of
                        // df/dy computed in ready()) instead of _dfdx_slopes.
                        df = dfdy_kzp1 - dfdy_kz;
                        A  = _dfdy_slopes.at( kx, ky, kz ) * dz - df;
                        B  = -_dfdy_slopes.at( kx, ky, kz + 1 ) * dz + df;

                        return df / dz
                             + ( 1.0 - 2.0 * X ) * ( A * ( 1.0 - X ) + B * X )
                                   / dz
                             + X * ( 1.0 - X ) * ( B - A ) / dz;
                    }

                    FloatType _eval_node_ddfdzdz( FloatType z, size_t kx,
                                                  size_t ky, size_t kz ) {
                        FloatType df, A, B;
                        FloatType X, dz;
                        FloatType *_z_vals = this->axes( 2 ).data();

                        dz = _z_vals[ kz + 1 ] - _z_vals[ kz ];
                        X  = ( z - _z_vals[ kz ] ) / dz;

                        df = this->f().at( kx, ky, kz + 1 )
                           - this->f().at( kx, ky, kz );
                        A = _f_slopes.at( kx, ky, kz ) * dz - df;
                        B = -_f_slopes.at( kx, ky, kz + 1 ) * dz + df;

                        return 2.0 * ( B - 2.0 * A + ( A - B ) * 3.0 * X )
                             / std::pow( dz, 2 );
                    }

                    FloatType _finite_diff_dfdx( FloatType z, size_t kx,
                                                 size_t ky, size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );

                        return ( _eval_node_f( z, kx_up, ky, kz )
                                 - _eval_node_f( z, kx_dn, ky, kz ) )
                             / ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] );
                    }

                    FloatType _finite_diff_dfdy( FloatType z, size_t kx,
                                                 size_t ky, size_t kz ) {
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_f( z, kx, ky_up, kz )
                                 - _eval_node_f( z, kx, ky_dn, kz ) )
                             / ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] );
                    }

                    FloatType _finite_diff_ddfdxdx( FloatType z, size_t kx,
                                                    size_t ky, size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );

                        return ( _eval_node_dfdx( z, kx_up, ky, kz )
                                 - _eval_node_dfdx( z, kx_dn, ky, kz ) )
                             / ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] );
                    }

                    FloatType _finite_diff_ddfdydy( FloatType z, size_t kx,
                                                    size_t ky, size_t kz ) {
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_dfdy( z, kx, ky_up, kz )
                                 - _eval_node_dfdy( z, kx, ky_dn, kz ) )
                             / ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] );
                    }

                    FloatType _finite_diff_ddfdxdy( FloatType z, size_t kx,
                                                    size_t ky, size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_f( z, kx_up, ky_up, kz )
                                 - _eval_node_f( z, kx_up, ky_dn, kz )
                                 - _eval_node_f( z, kx_dn, ky_up, kz )
                                 + _eval_node_f( z, kx_dn, ky_dn, kz ) )
                             / ( ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] )
                                 * ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] ) );
                    }

                    FloatType _finite_diff_ddfdxdz( FloatType z, size_t kx,
                                                    size_t ky, size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );

                        return ( _eval_node_dfdz( z, kx_up, ky, kz )
                                 - _eval_node_dfdz( z, kx_dn, ky, kz ) )
                             / ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] );
                    }

                    FloatType _finite_diff_ddfdydz( FloatType z, size_t kx,
                                                    size_t ky, size_t kz ) {
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_dfdz( z, kx, ky_up, kz )
                                 - _eval_node_dfdz( z, kx, ky_dn, kz ) )
                             / ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] );
                    }

                    FloatType _finite_diff_dddfdxdxdy( FloatType z, size_t kx,
                                                       size_t ky, size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_dfdx( z, kx_up, ky_up, kz )
                                 - _eval_node_dfdx( z, kx_up, ky_dn, kz )
                                 - _eval_node_dfdx( z, kx_dn, ky_up, kz )
                                 + _eval_node_dfdx( z, kx_dn, ky_dn, kz ) )
                             / ( ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] )
                                 * ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] ) );
                    }

                    FloatType _finite_diff_dddfdxdydy( FloatType z, size_t kx,
                                                       size_t ky, size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_dfdy( z, kx_up, ky_up, kz )
                                 - _eval_node_dfdy( z, kx_up, ky_dn, kz )
                                 - _eval_node_dfdy( z, kx_dn, ky_up, kz )
                                 + _eval_node_dfdy( z, kx_dn, ky_dn, kz ) )
                             / ( ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] )
                                 * ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] ) );
                    }

                    FloatType _finite_diff_dddfdxdydz( FloatType z, size_t kx,
                                                       size_t ky, size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_dfdz( z, kx_up, ky_up, kz )
                                 - _eval_node_dfdz( z, kx_up, ky_dn, kz )
                                 - _eval_node_dfdz( z, kx_dn, ky_up, kz )
                                 + _eval_node_dfdz( z, kx_dn, ky_dn, kz ) )
                             / ( ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] )
                                 * ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] ) );
                    }

                    FloatType _finite_diff_dddfdxdzdz( FloatType z, size_t kx,
                                                       size_t ky, size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );

                        return ( _eval_node_ddfdzdz( z, kx_up, ky, kz )
                                 - _eval_node_ddfdzdz( z, kx_dn, ky, kz ) )
                             / ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] );
                    }

                    FloatType _finite_diff_dddfdydzdz( FloatType z, size_t kx,
                                                       size_t ky, size_t kz ) {
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_ddfdzdz( z, kx, ky_up, kz )
                                 - _eval_node_ddfdzdz( z, kx, ky_dn, kz ) )
                             / ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] );
                    }

                    FloatType _finite_diff_ddddfdxdydzdz( FloatType z,
                                                          size_t kx, size_t ky,
                                                          size_t kz ) {
                        FloatType *_x_vals = this->axes( 0 ).data();
                        FloatType *_y_vals = this->axes( 1 ).data();
                        size_t _length_x   = this->axes( 0 ).size();
                        size_t _length_y   = this->axes( 1 ).size();
                        size_t kx_up       = std::min( kx + 1, _length_x - 1 );
                        size_t ky_up       = std::min( ky + 1, _length_y - 1 );
                        size_t kx_dn       = ( kx > 0 ? kx - 1 : 0 );
                        size_t ky_dn       = ( ky > 0 ? ky - 1 : 0 );

                        return ( _eval_node_ddfdzdz( z, kx_up, ky_up, kz )
                                 - _eval_node_ddfdzdz( z, kx_up, ky_dn, kz )
                                 - _eval_node_ddfdzdz( z, kx_dn, ky_up, kz )
                                 + _eval_node_ddfdzdz( z, kx_dn, ky_dn, kz ) )
                             / ( ( _x_vals[ kx_up ] - _x_vals[ kx_dn ] )
                                 * ( _y_vals[ ky_up ] - _y_vals[ ky_dn ] ) );
                    }

                    int _accel[ 3 ] = { 0, 0, 0 };
                    NCPA::arrays::SmartArray<3, FloatType> _f_slopes;
                    NCPA::arrays::SmartArray<3, FloatType> _dfdx_slopes;
                    NCPA::arrays::SmartArray<3, FloatType> _dfdy_slopes;
                    bool _ready = false;
            };

        }  // namespace LANL
    }  // namespace interpolation
}  // namespace NCPA
#endif

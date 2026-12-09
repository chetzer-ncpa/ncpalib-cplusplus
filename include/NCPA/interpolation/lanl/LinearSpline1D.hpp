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
 * @file NCPA/interpolation/lanl/LinearSpline1D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief 1-D piecewise linear spline engine (LANL InfraGA algorithm).
 *
 * Defines `NCPA::interpolation::LANL::LinearSpline1D<FloatType>`, performing
 * piecewise linear interpolation in 1-D with constant per-interval first
 * derivatives and zero higher-order derivatives.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 * #include <vector>
 *
 * #if NCPA_ENABLE_LANL
 * using namespace NCPA::interpolation;
 * Interpolator<double> interp( interpolator_type_t::LANL_LINEAR );
 * interp.fill( std::vector<double>{ 0.0, 1.0, 2.0 },
 *              std::vector<double>{ 0.0, 3.0, 6.0 } );
 * interp.ready();
 * double val   = interp.eval_f( 0.5 );  // 1.5
 * double slope = interp.eval_df( 0.5 ); // 3.0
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
#include "NCPA/interpolation/lanl/Spline1D.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <cstddef>
#include <utility>

namespace NCPA {
    namespace interpolation {
        namespace LANL {
            /**
             * @brief 1-D piecewise linear interpolation engine adapted from
             *        LANL InfraGA.
             *
             * Computes per-interval secant slopes in `ready()`, evaluates
             * linear interpolation in `eval_f()`, piecewise-constant slopes in
             * `eval_df()`, and `0` for second and third derivatives.
             *
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class LinearSpline1D
                : public NCPA::Cloneable<LinearSpline1D<FloatType>,
                                         LANLSpline1D<FloatType>> {
                    using parent_t
                        = NCPA::Cloneable<LinearSpline1D<FloatType>,
                                          LANLSpline1D<FloatType>>;

                public:
                    using parent_t::init;

                    /** @brief Default constructor. */
                    LinearSpline1D() = default;
                    /** @brief Default virtual destructor. */
                    ~LinearSpline1D() override = default;

                    /**
                     * @brief Copy constructor.
                     * @param other Spline to copy.
                     */
                    LinearSpline1D(
                        const LinearSpline1D<FloatType>& other ) = default;

                    /**
                     * @brief Move constructor.
                     * @param source Spline to move from.
                     */
                    LinearSpline1D(
                        LinearSpline1D<FloatType>&& source ) noexcept
                        = default;

                    /**
                     * @brief Swap two `LinearSpline1D` instances.
                     * @param a First spline.
                     * @param b Second spline.
                     */
                    friend void swap(
                        LinearSpline1D<FloatType>& a,
                        LinearSpline1D<FloatType>& b ) noexcept {
                        using std::swap;
                        swap( static_cast<LANLSpline1D<FloatType>&>( a ),
                              static_cast<LANLSpline1D<FloatType>&>( b ) );
                    }

                    /**
                     * @brief Copy-and-swap assignment operator.
                     * @param other Spline to assign from.
                     * @return Reference to `*this`.
                     */
                    LinearSpline1D<FloatType>& operator=(
                        LinearSpline1D<FloatType> other ) {
                        swap( *this, other );
                        return *this;
                    }

                    /**
                     * @brief Compute piecewise linear slopes for all grid
                     *        intervals.
                     * @throws InterpolatorNotReady if fewer than 2 grid points
                     *         have been populated.
                     */
                    void ready() override {
                        if (this->_get_length() < 2) {
                            throw InterpolatorNotReady(
                                "LinearSpline1D requires at least 2 points" );
                        }
                        FloatType *slopes = this->_get_slopes();
                        FloatType *x_vals = this->_get_x_vals();
                        FloatType *f_vals = this->_get_f_vals();
                        for (size_t i = 0; i < this->_get_length() - 1; i++) {
                            slopes[ i ] = ( f_vals[ i + 1 ] - f_vals[ i ] )
                                        / ( x_vals[ i + 1 ] - x_vals[ i ] );
                        }
                        slopes[ this->_get_length() - 1 ]
                            = slopes[ this->_get_length() - 2 ];
                        this->_ready = true;
                    }

                    /**
                     * @brief Return `interpolator_type_t::LANL_LINEAR`.
                     * @return `interpolator_type_t::LANL_LINEAR`.
                     */
                    interpolator_type_t interptype() const override {
                        return interpolator_type_t::LANL_LINEAR;
                    }

                protected:
                    FloatType _eval_f( const FloatType *x ) override {
                        this->_make_ready();
                        FloatType *f_vals = this->_get_f_vals();
                        FloatType *x_vals = this->_get_x_vals();
                        FloatType *slopes = this->_get_slopes();
                        size_t k          = find_segment( x[ 0 ], x_vals,
                                                          this->_get_length(),
                                                          this->_get_accel() );
                        return f_vals[ k ]
                             + ( x[ 0 ] - x_vals[ k ] ) * slopes[ k ];
                    }

                    FloatType _eval_df( const FloatType *x, size_t ) override {
                        this->_make_ready();
                        FloatType *x_vals = this->_get_x_vals();
                        FloatType *slopes = this->_get_slopes();
                        size_t k          = find_segment( x[ 0 ], x_vals,
                                                          this->_get_length(),
                                                          this->_get_accel() );
                        return slopes[ k ];
                    }

                    FloatType _eval_ddf( const FloatType *, size_t,
                                         size_t ) override {
                        this->_make_ready();
                        return FloatType { 0 };
                    }

                    FloatType _eval_dddf( const FloatType *, size_t, size_t,
                                          size_t ) override {
                        this->_make_ready();
                        return FloatType { 0 };
                    }
            };
        }  // namespace LANL
    }  // namespace interpolation
}  // namespace NCPA
#endif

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
 * @file NCPA/interpolation/lanl/Spline1D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Common base class for 1-D LANL InfraGA spline engines
 *        (`LinearSpline1D`, `NaturalCubicSpline1D`).
 *
 * Defines `NCPA::interpolation::LANL::LANLSpline1D<FloatType>`, extending
 * `spline1d<FloatType>` with slope storage, a segment-search accelerator, and
 * lazy readiness tracking shared by 1-D LANL spline implementations.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation/lanl/LinearSpline1D.hpp"
 * #include <vector>
 *
 * #if NCPA_ENABLE_LANL
 * using namespace NCPA::interpolation::LANL;
 * LinearSpline1D<double> spline;
 * spline.fill( std::vector<double>{ 0.0, 1.0, 2.0 },
 *              std::vector<double>{ 0.0, 2.0, 4.0 } );
 * spline.ready();
 * double v = spline.eval_f( 0.5 );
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

#include <cstddef>
#include <utility>
#include <vector>

namespace NCPA {
    namespace interpolation {
        namespace LANL {
            /**
             * @brief Abstract 1-D base class for LANL InfraGA spline engines.
             *
             * Extends `spline1d<FloatType>` with cached segment acceleration
             * (`_accel`), per-node slope storage (`_slopes`), and a readiness
             * flag (`_ready`) used by derived 1-D LANL splines.
             *
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class LANLSpline1D : public spline1d<FloatType> {
                    using parent_t = spline1d<FloatType>;

                public:
                    using parent_t::init;

                    /** @brief Default constructor. */
                    LANLSpline1D() : _accel { 0 }, _slopes {}, _ready { false } {}

                    /** @brief Default virtual destructor. */
                    ~LANLSpline1D() override = default;

                    /**
                     * @brief Copy constructor.
                     * @param other Spline to copy.
                     */
                    LANLSpline1D( const LANLSpline1D<FloatType>& other )
                        = default;

                    /**
                     * @brief Move constructor.
                     * @param source Spline to move from.
                     */
                    LANLSpline1D(
                        LANLSpline1D<FloatType>&& source ) noexcept
                        = default;

                    /** @brief Default copy assignment operator. */
                    LANLSpline1D& operator=( const LANLSpline1D& ) = default;
                    /** @brief Default move assignment operator. */
                    LANLSpline1D& operator=( LANLSpline1D&& ) noexcept
                        = default;

                    /**
                     * @brief Swap two `LANLSpline1D` instances.
                     * @param a First spline.
                     * @param b Second spline.
                     */
                    friend void swap(
                        LANLSpline1D<FloatType>& a,
                        LANLSpline1D<FloatType>& b ) noexcept {
                        using std::swap;
                        swap( static_cast<parent_t&>( a ),
                              static_cast<parent_t&>( b ) );
                        swap( a._accel, b._accel );
                        swap( a._slopes, b._slopes );
                        swap( a._ready, b._ready );
                    }

                    /** @brief Clear slopes, reset accelerator/readiness state, and clear base storage. */
                    void clear() override {
                        _slopes.clear();
                        _accel = 0;
                        _ready = false;
                        parent_t::clear();
                    }

                    /**
                     * @brief Allocate 1-D axis, value, and slope storage.
                     * @param N Single-element vector containing the number of
                     *        grid points.
                     * @throws DimensionsDoNotMatch if `N.size() != 1`.
                     */
                    void init( std::vector<size_t> N ) override {
                        this->_check_dimensions( N );
                        clear();
                        _accel = 0;
                        _slopes.resize( N.front(), FloatType { 0 } );
                        parent_t::init( std::move( N ) );
                    }

                protected:
                    size_t _get_length() const {
                        return this->axes( 0 ).size();
                    }

                    int& _get_accel() { return _accel; }

                    const int& _get_accel() const { return _accel; }

                    FloatType *_get_x_vals() { return this->axes( 0 ).data(); }

                    const FloatType *_get_x_vals() const {
                        return this->axes( 0 ).data();
                    }

                    FloatType *_get_f_vals() { return this->f().data(); }

                    const FloatType *_get_f_vals() const {
                        return this->f().data();
                    }

                    FloatType *_get_slopes() { return _slopes.data(); }

                    const FloatType *_get_slopes() const {
                        return _slopes.data();
                    }

                    bool _initialized() const {
                        return !( this->axes( 0 ).empty() || this->f().empty()
                                  || _slopes.empty() );
                    }

                    void _make_ready() {
                        if (!_ready) {
                            this->ready();
                        }
                    }

                    int _accel = 0;
                    std::vector<FloatType> _slopes;
                    bool _ready = false;
            };

        }  // namespace LANL
    }  // namespace interpolation
}  // namespace NCPA
#endif

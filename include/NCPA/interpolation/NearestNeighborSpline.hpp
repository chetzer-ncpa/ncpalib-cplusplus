/**
 * @file NearestNeighborSpline.hpp
 * @brief 1-D nearest-neighbor interpolator implementing `spline1d<FloatType>`.
 *
 * Evaluates `f(x)` at the grid point closest to `x`, estimates `df/dx` via the
 * local secant slope between bracketing grid points, and returns `0` for
 * higher derivatives.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 *
 * using namespace NCPA::interpolation;
 *
 * Interpolator<double> nn( interpolator_type_t::NEAREST_NEIGHBOR );
 * nn.fill( std::vector<double>{ 0.0, 1.0, 2.0 },
 *          std::vector<double>{ 10.0, 20.0, 30.0 } );
 * nn.ready();
 * double v = nn.eval_f( 1.2 );  // 20.0
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/math.hpp"

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <utility>

namespace NCPA {
    namespace interpolation {
        template<typename FloatType>
        class NearestNeighborSpline
            : public NCPA::Cloneable<NearestNeighborSpline<FloatType>,
                                     spline1d<FloatType>> {
                using parent_type
                    = NCPA::Cloneable<NearestNeighborSpline<FloatType>,
                                      spline1d<FloatType>>;

            public:
                using parent_type::init;

                NearestNeighborSpline() = default;
                NearestNeighborSpline(
                    const NearestNeighborSpline<FloatType>& other ) = default;
                NearestNeighborSpline(
                    NearestNeighborSpline<FloatType>&& other ) noexcept
                    = default;
                ~NearestNeighborSpline() override = default;

                NearestNeighborSpline<FloatType>& operator=(
                    NearestNeighborSpline<FloatType> other ) {
                    swap( *this, other );
                    return *this;
                }

                friend void swap(
                    NearestNeighborSpline<FloatType>& a,
                    NearestNeighborSpline<FloatType>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<spline1d<FloatType>&>( a ),
                          static_cast<spline1d<FloatType>&>( b ) );
                }

                interpolator_type_t interptype() const override {
                    return interpolator_type_t::NEAREST_NEIGHBOR;
                }

                void ready() override {
                    if (this->axes( 0 ).empty() || this->f().empty()) {
                        throw InterpolatorNotReady(
                            "Interpolator has not been set up" );
                    }
                }

            protected:
                FloatType _eval_f( const FloatType *x ) override {
                    this->ready();
                    return this->f().at( NCPA::math::find_closest_index(
                        this->axes( 0 ).begin(), this->axes( 0 ).end(),
                        x[ 0 ] ) );
                }

                FloatType _eval_df( const FloatType *x, size_t ) override {
                    this->ready();
                    const auto& ax = this->axes( 0 );
                    auto upper
                        = std::lower_bound( ax.begin(), ax.end(), x[ 0 ] );
                    if (upper == ax.begin() || upper == ax.end()) {
                        return FloatType { 0 };
                    }
                    auto lower  = std::prev( upper );
                    size_t ind1 = static_cast<size_t>(
                        std::distance( ax.begin(), upper ) );
                    size_t ind0 = ind1 - 1;
                    return ( this->f().at( ind1 ) - this->f().at( ind0 ) )
                         / ( *upper - *lower );
                }

                FloatType _eval_ddf( const FloatType *, size_t,
                                     size_t ) override {
                    this->ready();
                    return FloatType { 0 };
                }

                FloatType _eval_dddf( const FloatType *, size_t, size_t,
                                      size_t ) override {
                    this->ready();
                    return FloatType { 0 };
                }
        };
    }  // namespace interpolation
}  // namespace NCPA

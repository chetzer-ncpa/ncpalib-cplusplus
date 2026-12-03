/**
 * @file NearestNeighborSpline2D.hpp
 * @brief 2-D nearest-neighbor interpolator implementing `spline2d<FloatType>`.
 *
 * Evaluates `f(x, y)` at the nearest rectilinear grid node `(x_i, y_j)` and
 * returns `0` for partial derivatives.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 *
 * using namespace NCPA::interpolation;
 *
 * Interpolator<double> nn2d( interpolator_type_t::NEAREST_NEIGHBOR_2D );
 * nn2d.fill( x_axis, y_axis, f_grid_2d );
 * nn2d.ready();
 * double v = nn2d.eval_f( 1.2, 2.7 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/math.hpp"

#include <cstddef>
#include <utility>

namespace NCPA {
    namespace interpolation {
        template<typename FloatType>
        class NearestNeighborSpline2D
            : public NCPA::Cloneable<NearestNeighborSpline2D<FloatType>,
                                     spline2d<FloatType>> {
                using parent_t
                    = NCPA::Cloneable<NearestNeighborSpline2D<FloatType>,
                                      spline2d<FloatType>>;

            public:
                using parent_t::init;

                NearestNeighborSpline2D() = default;
                NearestNeighborSpline2D(
                    const NearestNeighborSpline2D<FloatType>& other )
                    = default;
                NearestNeighborSpline2D(
                    NearestNeighborSpline2D<FloatType>&& other ) noexcept
                    = default;
                ~NearestNeighborSpline2D() override = default;

                NearestNeighborSpline2D<FloatType>& operator=(
                    NearestNeighborSpline2D<FloatType> other ) {
                    swap( *this, other );
                    return *this;
                }

                friend void swap(
                    NearestNeighborSpline2D<FloatType>& a,
                    NearestNeighborSpline2D<FloatType>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<spline2d<FloatType>&>( a ),
                          static_cast<spline2d<FloatType>&>( b ) );
                }

                interpolator_type_t interptype() const override {
                    return interpolator_type_t::NEAREST_NEIGHBOR_2D;
                }

                void ready() override {
                    if (this->axes( 0 ).empty() || this->axes( 1 ).empty()
                        || this->f().size() == 0) {
                        throw InterpolatorNotReady(
                            "Interpolator has not been set up" );
                    }
                }

            protected:
                FloatType _eval_f( const FloatType *x ) override {
                    this->ready();
                    std::pair<size_t, size_t> coord
                        = NCPA::math::find_closest_point(
                            this->axes( 0 ), this->axes( 1 ), x[ 0 ], x[ 1 ] );
                    return this->f().at( coord.first, coord.second );
                }

                FloatType _eval_df( const FloatType *, size_t ) override {
                    this->ready();
                    return FloatType { 0 };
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

/**
 * @file NCPA/interpolation/NearestNeighborSpline2D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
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
        /**
         * @brief 2-D nearest-neighbor interpolation engine.
         *
         * Evaluates `eval_f()` at the closest rectilinear grid node
         * `(x_i, y_j)` and returns `0` for all partial derivatives.
         *
         * @tparam FloatType Floating-point scalar type.
         */
        template<typename FloatType>
        class NearestNeighborSpline2D
            : public NCPA::Cloneable<NearestNeighborSpline2D<FloatType>,
                                     spline2d<FloatType>> {
                using parent_t
                    = NCPA::Cloneable<NearestNeighborSpline2D<FloatType>,
                                      spline2d<FloatType>>;

            public:
                using parent_t::init;

                /** @brief Default constructor. */
                NearestNeighborSpline2D() = default;
                /**
                 * @brief Copy constructor.
                 * @param other Spline to copy.
                 */
                NearestNeighborSpline2D(
                    const NearestNeighborSpline2D<FloatType>& other )
                    = default;
                /**
                 * @brief Move constructor.
                 * @param other Spline to move from.
                 */
                NearestNeighborSpline2D(
                    NearestNeighborSpline2D<FloatType>&& other ) noexcept
                    = default;
                /** @brief Default virtual destructor. */
                ~NearestNeighborSpline2D() override = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Spline to assign from.
                 * @return Reference to `*this`.
                 */
                NearestNeighborSpline2D<FloatType>& operator=(
                    NearestNeighborSpline2D<FloatType> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Swap two `NearestNeighborSpline2D` instances.
                 * @param a First spline.
                 * @param b Second spline.
                 */
                friend void swap(
                    NearestNeighborSpline2D<FloatType>& a,
                    NearestNeighborSpline2D<FloatType>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<spline2d<FloatType>&>( a ),
                          static_cast<spline2d<FloatType>&>( b ) );
                }

                /**
                 * @brief Return `interpolator_type_t::NEAREST_NEIGHBOR_2D`.
                 * @return `interpolator_type_t::NEAREST_NEIGHBOR_2D`.
                 */
                interpolator_type_t interptype() const override {
                    return interpolator_type_t::NEAREST_NEIGHBOR_2D;
                }

                /**
                 * @brief Verify that both axes and the 2-D function grid have
                 *        been populated.
                 * @throws InterpolatorNotReady if either axis or the grid is
                 *         empty.
                 */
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

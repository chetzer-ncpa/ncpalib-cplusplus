/**
 * @file NCPA/interpolation/DelaunayCloughTocherSpline2D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief 2-D Delaunay / Clough-Tocher spline interpolator class.
 *
 * Defines `NCPA::interpolation::DelaunayCloughTocherSpline2D`, a 2-D
 * `spline2d` subclass for piecewise-cubic Clough-Tocher interpolation over a
 * Delaunay triangulation.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation/DelaunayCloughTocherSpline2D.hpp"
 *
 * NCPA::interpolation::DelaunayCloughTocherSpline2D<double> spline;
 * @endcode
 */
#pragma once

#include "NCPA/interpolation/Interpolator.hpp"
#include "NCPA/cloneable.hpp"

namespace NCPA {
    namespace interpolation {

        /**
         * @brief 2-D piecewise-cubic Clough-Tocher interpolator over a
         *        Delaunay triangulation.
         * @tparam FloatType Floating-point scalar type (e.g., `double`).
         */
        template<typename FloatType>
        class DelaunayCloughTocherSpline2D 
            : public NCPA::Cloneable<DelaunayCloughTocherSpline2D<FloatType>,
                                     spline2d<FloatType>> {
                using parent_t
                    = NCPA::Cloneable<DelaunayCloughTocherSpline2D<FloatType>,
                                      spline2d<FloatType>>;

                                        public:
                using parent_t::init;

                /** @brief Default constructor. */
                DelaunayCloughTocherSpline2D() = default;
                /**
                 * @brief Copy constructor.
                 * @param other Spline to copy.
                 */
                DelaunayCloughTocherSpline2D(
                    const DelaunayCloughTocherSpline2D<FloatType>& other )
                    = default;
                /**
                 * @brief Move constructor.
                 * @param other Spline to move from.
                 */
                DelaunayCloughTocherSpline2D(
                    DelaunayCloughTocherSpline2D<FloatType>&& other ) noexcept
                    = default;
                /** @brief Default virtual destructor. */
                ~DelaunayCloughTocherSpline2D() override = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Spline to assign from.
                 * @return Reference to `*this`.
                 */
                DelaunayCloughTocherSpline2D<FloatType>& operator=(
                    DelaunayCloughTocherSpline2D<FloatType> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Swap two `DelaunayCloughTocherSpline2D` instances.
                 * @param a First spline.
                 * @param b Second spline.
                 */
                friend void swap(
                    DelaunayCloughTocherSpline2D<FloatType>& a,
                    DelaunayCloughTocherSpline2D<FloatType>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<spline2d<FloatType>&>( a ),
                          static_cast<spline2d<FloatType>&>( b ) );
                }

                /**
                 * @brief Return `interpolator_type_t::DELAUNAY_CLOUGH_TOCHER_2D`.
                 * @return `interpolator_type_t::DELAUNAY_CLOUGH_TOCHER_2D`.
                 */
                interpolator_type_t interptype() const override {
                    return interpolator_type_t::DELAUNAY_CLOUGH_TOCHER_2D;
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


                                     };
    }}
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/math.hpp"

namespace NCPA {
    namespace interpolation {
        template<typename FloatType>
        class NearestNeighborSpline
            : public Cloneable<
                  NearestNeighborSpline<FloatType>,
                  spline1d<FloatType>> {
                    using parent_type = Cloneable<
                  NearestNeighborSpline<FloatType>,
                  spline1d<FloatType>>;

            public:
                using parent_type::eval_dddf;
                using parent_type::eval_ddf;
                using parent_type::eval_df;
                using parent_type::eval_f;
                using parent_type::init;

                NearestNeighborSpline() = default;
                NearestNeighborSpline(
                    const NearestNeighborSpline<FloatType>& other ) = default;
                NearestNeighborSpline(
                    NearestNeighborSpline<FloatType>&& other ) noexcept
                    = default;
                virtual ~NearestNeighborSpline() = default;

                NearestNeighborSpline<FloatType>& operator=(
                    NearestNeighborSpline<FloatType> other ) {
                    swap( *this, other );
                    return *this;
                }

                void clear() override { parent_type::clear(); }

                FloatType eval_f( const std::vector<FloatType>& x ) override {
                    this->_check_dimensions( x );
                    return this->f().at( NCPA::math::find_closest_index(
                        this->axes(0).begin(), this->axes(0).end(),
                        x.front() ) );
                }

                FloatType eval_df( const std::vector<FloatType>& x,
                                   size_t wrt ) override {
                    this->_check_dimensions( x );
                    this->_check_wrt( wrt );
                    auto upper
                        = std::lower_bound( this->axes(0).begin(),
                                            this->axes(0).end(), x.front() );
                    if (upper == this->axes(0).begin()
                        || upper == this->axes(0).end()) {
                        return 0.0;
                    }
                    auto lower = std::prev( upper );
                    size_t ind1
                        = std::distance( this->axes(0).begin(), upper );
                    size_t ind0 = ind1 - 1;
                    return ( this->f().at( ind1 ) - this->f().at( ind0 ) )
                         / ( *upper - *lower );
                }

                FloatType eval_ddf( const std::vector<FloatType>& x,
                                    size_t wrt1, size_t wrt2 ) override {
                    this->_check_dimensions( x );
                    this->_check_wrt( wrt1 );
                    this->_check_wrt( wrt2 );
                    return 0.0;
                }

                FloatType eval_dddf( const std::vector<FloatType>& x,
                                     size_t wrt1, size_t wrt2,
                                     size_t wrt3 ) override {
                    this->_check_dimensions( x );
                    this->_check_wrt( wrt1 );
                    this->_check_wrt( wrt2 );
                    this->_check_wrt( wrt3 );
                    return 0.0;
                }

                interpolator_type_t interptype() const override {
                    return interpolator_type_t::NEAREST_NEIGHBOR;
                }

                void ready() override {
                    if (this->axes(0).size() == 0 || this->f().size() == 0) {
                        throw InterpolatorNotReady(
                            "Interpolator has not been set up" );
                    }
                }
        };
    }  // namespace interpolation
}  // namespace NCPA

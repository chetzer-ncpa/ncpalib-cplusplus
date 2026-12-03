/**
 * @file GSLSpline.hpp
 * @brief 1-D GNU Scientific Library (GSL) spline engine implementing
 *        `spline1d<FloatType>`.
 *
 * Wraps `gsl_spline` and `gsl_interp_accel` with proper RAII lifecycle and
 * deep-copy semantics (re-initializing GSL resources on copy so clones never
 * double-free). Supports linear, polynomial, cubic, periodic cubic, Akima,
 * periodic Akima, and Steffen splines (GSL >= 2) for any floating-point
 * `FloatType`.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation.hpp"
 *
 * using namespace NCPA::interpolation;
 *
 * Interpolator<double> interp( interpolator_type_t::GSL_CUBIC );
 * interp.fill( x, f );
 * interp.ready();
 * double y  = interp.eval_f( 1.5 );
 * double dy = interp.eval_df( 1.5 );
 * @endcode
 */
#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_GSL
#  include "gsl/gsl_spline.h"
#  include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/interpolation/abstract_spline.hpp"
#include "NCPA/interpolation/declarations.hpp"
#include "NCPA/interpolation/exceptions.hpp"
#include "NCPA/interpolation/gsl/functions.hpp"
#include "NCPA/math.hpp"

#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace interpolation {
        namespace GSL {
            template<typename FloatType>
            class GSLSpline
                : public NCPA::Cloneable<GSLSpline<FloatType>,
                                         spline1d<FloatType>> {
                    using clone_t  = spline1d<FloatType>;
                    using parent_t = NCPA::Cloneable<GSLSpline<FloatType>,
                                                     spline1d<FloatType>>;

                public:
                    using parent_t::init;

                    GSLSpline() = default;

                    explicit GSLSpline( const gsl_interp_type *gsl_type ) :
                        parent_t(), _interp_type { gsl_type } {}

                    GSLSpline( const GSLSpline& other ) :
                        parent_t( other ),
                        _interp_type { other._interp_type },
                        _spline { nullptr },
                        _accel { nullptr },
                        _allocated { false },
                        _ready { false } {
                        if (other._ready && this->size() > 0) {
                            this->ready();
                        }
                    }

                    GSLSpline( GSLSpline&& other ) noexcept :
                        parent_t( std::move( other ) ),
                        _interp_type { other._interp_type },
                        _spline { other._spline },
                        _accel { other._accel },
                        _allocated { other._allocated },
                        _ready { other._ready } {
                        other._spline    = nullptr;
                        other._accel     = nullptr;
                        other._allocated = false;
                        other._ready     = false;
                    }

                    ~GSLSpline() override { _free_spline(); }

                    GSLSpline& operator=( GSLSpline other ) {
                        swap( *this, other );
                        return *this;
                    }

                    friend void swap( GSLSpline<FloatType>& a,
                                      GSLSpline<FloatType>& b ) noexcept {
                        using std::swap;
                        swap( static_cast<clone_t&>( a ),
                              static_cast<clone_t&>( b ) );
                        swap( a._interp_type, b._interp_type );
                        swap( a._spline, b._spline );
                        swap( a._accel, b._accel );
                        swap( a._allocated, b._allocated );
                        swap( a._ready, b._ready );
                    }

                    void clear() override {
                        _free_spline();
                        clone_t::clear();
                    }

                    void init( std::vector<size_t> dims ) override {
                        _free_spline();
                        clone_t::init( std::move( dims ) );
                    }

                    interpolator_type_t interptype() const override {
                        return interpolator_type( _interp_type );
                    }

                    void ready() override {
                        if (this->size() == 0) {
                            throw InterpolatorNotReady(
                                "Input data not set." );
                        }
                        if (!_allocated) {
                            _allocate_spline( this->size() );
                        }
                        if (!_ready) {
                            _finalize_spline();
                        }
                    }

                protected:
                    const gsl_interp_type *_interp_type = nullptr;
                    gsl_spline *_spline                 = nullptr;
                    gsl_interp_accel *_accel            = nullptr;
                    bool _allocated                     = false;
                    bool _ready                         = false;

                    FloatType _eval_f( const FloatType *x ) override {
                        this->ready();
                        return static_cast<FloatType>( gsl_spline_eval(
                            _spline, static_cast<double>( x[ 0 ] ), _accel ) );
                    }

                    FloatType _eval_df( const FloatType *x, size_t ) override {
                        this->ready();
                        return static_cast<FloatType>( gsl_spline_eval_deriv(
                            _spline, static_cast<double>( x[ 0 ] ), _accel ) );
                    }

                    FloatType _eval_ddf( const FloatType *x, size_t,
                                         size_t ) override {
                        this->ready();
                        return static_cast<FloatType>( gsl_spline_eval_deriv2(
                            _spline, static_cast<double>( x[ 0 ] ), _accel ) );
                    }

                    FloatType _eval_dddf( const FloatType *, size_t, size_t,
                                          size_t ) override {
                        throw UnsupportedDerivative(
                            "GSL splines do not support a third derivative" );
                    }

                    void _allocate_spline( size_t n ) {
                        _check_engine();
                        if (n < _interp_type->min_size) {
                            std::ostringstream oss;
                            oss << "GSL interpolation type "
                                << _interp_type->name << " requires at least "
                                << _interp_type->min_size << " points.";
                            throw BadInput( oss.str() );
                        }
                        _spline    = gsl_spline_alloc( _interp_type, n );
                        _accel     = gsl_interp_accel_alloc();
                        _allocated = true;
                    }

                    void _check_engine() const {
                        if (_interp_type == nullptr) {
                            throw std::logic_error(
                                "GSL Spline type has not been set!" );
                        }
                    }

                    void _finalize_spline() {
                        if (!( _allocated && this->size() > 0 )) {
                            throw InterpolatorNotReady(
                                "Spline has not been populated" );
                        }
                        if (!_ready) {
                            const auto& ax = this->axes( 0 );
                            const auto& fv = this->f();
                            if constexpr (std::is_same_v<FloatType, double>) {
                                gsl_spline_init( _spline, ax.data(), fv.data(),
                                                 ax.size() );
                            } else {
                                std::vector<double> dx( ax.begin(), ax.end() );
                                std::vector<double> df( fv.begin(), fv.end() );
                                gsl_spline_init( _spline, dx.data(), df.data(),
                                                 dx.size() );
                            }
                            _ready = true;
                        }
                    }

                    void _free_accel() {
                        if (_accel != nullptr) {
                            gsl_interp_accel_free( _accel );
                            _accel = nullptr;
                        }
                        _ready = false;
                    }

                    void _free_spline() {
                        if (_spline != nullptr) {
                            gsl_spline_free( _spline );
                            _spline = nullptr;
                        }
                        _free_accel();
                        _ready     = false;
                        _allocated = false;
                    }
            };
        }  // namespace GSL
    }  // namespace interpolation
}  // namespace NCPA
#endif

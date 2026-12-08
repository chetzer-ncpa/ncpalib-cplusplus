/**
 * @file NCPA/interpolation/gsl/GSLSpline.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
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
            /**
             * @brief 1-D spline engine wrapping GNU Scientific Library (GSL)
             *        interpolation routines.
             *
             * Manages `gsl_spline` and `gsl_interp_accel` handles with RAII
             * and deep-copy semantics. Supports function evaluation plus first
             * and second derivatives; requesting third derivatives throws
             * `UnsupportedDerivative`.
             *
             * @tparam FloatType Floating-point scalar type. Non-`double` types
             *         are converted to `double` internally when calling GSL.
             */
            template<typename FloatType>
            class GSLSpline
                : public NCPA::Cloneable<GSLSpline<FloatType>,
                                         spline1d<FloatType>> {
                    using clone_t  = spline1d<FloatType>;
                    using parent_t = NCPA::Cloneable<GSLSpline<FloatType>,
                                                     spline1d<FloatType>>;

                public:
                    using parent_t::init;

                    /** @brief Default constructor (creates an untyped GSL spline). */
                    GSLSpline() = default;

                    /**
                     * @brief Construct a GSL spline engine for the specified
                     *        GSL interpolation type.
                     * @param gsl_type Pointer to a GSL interpolation type
                     *        descriptor (e.g., `gsl_interp_cspline`).
                     */
                    explicit GSLSpline( const gsl_interp_type *gsl_type ) :
                        parent_t(), _interp_type { gsl_type } {}

                    /**
                     * @brief Deep-copy constructor (allocates independent GSL
                     *        resources if the source is ready).
                     * @param other Spline engine to copy.
                     */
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

                    /**
                     * @brief Move constructor (transfers ownership of GSL
                     *        handles).
                     * @param other Spline engine to move from.
                     */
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

                    /** @brief Destructor releasing any allocated GSL resources. */
                    ~GSLSpline() override { _free_spline(); }

                    /**
                     * @brief Copy-and-swap assignment operator.
                     * @param other Spline engine to assign from.
                     * @return Reference to `*this`.
                     */
                    GSLSpline& operator=( GSLSpline other ) {
                        swap( *this, other );
                        return *this;
                    }

                    /**
                     * @brief Swap two `GSLSpline` instances.
                     * @param a First spline.
                     * @param b Second spline.
                     */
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

                    /** @brief Free GSL handles and clear stored axis/value arrays. */
                    void clear() override {
                        _free_spline();
                        clone_t::clear();
                    }

                    /**
                     * @brief Free existing GSL resources and resize 1-D grid
                     *        storage.
                     * @param dims Single-element vector containing the grid
                     *        size.
                     */
                    void init( std::vector<size_t> dims ) override {
                        _free_spline();
                        clone_t::init( std::move( dims ) );
                    }

                    /**
                     * @brief Return the `interpolator_type_t` corresponding to
                     *        the configured GSL interpolation type.
                     * @return Enumerated `interpolator_type_t`.
                     * @throws UnsupportedInterpolator if the GSL type pointer
                     *         is null or unrecognized.
                     */
                    interpolator_type_t interptype() const override {
                        return interpolator_type( _interp_type );
                    }

                    /**
                     * @brief Allocate and initialize the underlying GSL spline
                     *        and lookup accelerator.
                     * @throws InterpolatorNotReady if input data have not been
                     *         populated.
                     * @throws BadInput if the number of points is smaller than
                     *         GSL's `min_size` for the selected spline type.
                     * @throws std::logic_error if the GSL interpolation type
                     *         was not set.
                     */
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

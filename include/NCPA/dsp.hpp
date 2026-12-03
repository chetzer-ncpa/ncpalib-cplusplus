#pragma once

#if __has_include( "fftw3.h" )
#  ifndef NCPA_HAVE_FFTW3
#    define NCPA_HAVE_FFTW3
#  endif
#  include "fftw3.h"
#endif

#if __has_include( "pocketfft_hdronly.h" )
#  ifndef NCPA_HAVE_POCKETFFT
#    define NCPA_HAVE_POCKETFFT
#  endif
#  include "pocketfft_hdronly.h"
#endif

#include "NCPA/cloneable.hpp"
#include "NCPA/constants.hpp"

#include <cmath>
#include <complex>
#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace NCPA {
    namespace dsp {

        /**
         * @brief Direction of a Fourier transform.
         *
         * FFT packages do not always agree as to whether a "forward" transform
         * uses a positive or negative exponential, and likewise for "inverse"
         * transforms.  We eliminate ambiguity by specifying the desired
         * sign, and leave any necessary translations to the implementation of
         * the interface.
         */
        enum class fft_sign_t { NEGATIVE, POSITIVE };

        /**
         * @brief Desired back-end package.
         */
        enum class fft_t { FFTW, FFTW3, POCKETFFT };

        /**
         * @brief Scaling to apply to transform output.
         *
         * @todo Make each interface smart enough to use its own default
         * scaling
         */
        enum class fft_scaling_t { NONE, HALF, FULL };

        /**
         * @class FFT
         * @brief Abstract base class interface for FFT calculators
         *
         * Provides a common interface for FFTW and PocketFFT backends.
         */
        class FFT : public CloneBase<FFT> {
            public:
                /**
                 * @brief Computes a complex-to-complex FFT.
                 *
                 * Calculates a complex FFT from complex input.
                 *
                 * @param in A pointer to the complex input data.
                 * @param out A pointer to write the output transform.
                 * @param NFFT The number of points to use for the transform.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 */
                virtual void compute( std::complex<double> *in,
                                      std::complex<double> *out, size_t NFFT,
                                      fft_sign_t sign,
                                      fft_scaling_t scaling
                                      = fft_scaling_t::NONE ) = 0;

                /**
                 * @brief Computes a real-to-complex FFT.
                 *
                 * Calculates a complex FFT from real input.
                 *
                 * @param in A pointer to the real input data.
                 * @param out A pointer to write the output transform.
                 * @param NFFT The number of points to use for the transform.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 */
                virtual void compute( double *in, std::complex<double> *out,
                                      size_t NFFT, fft_sign_t sign,
                                      fft_scaling_t scaling
                                      = fft_scaling_t::NONE ) = 0;

            public:
                /**
                 * @brief Default constructor.
                 */
                FFT() = default;

                /**
                 * @brief Complex input constructor.
                 *
                 * @param input Complex input data to store.
                 */
                FFT( const std::vector<std::complex<double>>& input ) {
                    this->set( input );
                }

                /**
                 * @brief Real input constructor.
                 *
                 * @param input Real input data to store.
                 */
                FFT( const std::vector<double>& input ) { this->set( input ); }

                /**
                 * @brief Copy constructor.
                 */
                FFT( const FFT& other ) = default;

                /**
                 * @brief Move constructor.
                 */
                FFT( FFT&& other ) noexcept = default;

                FFT& operator=( const FFT& other )     = default;
                FFT& operator=( FFT&& other ) noexcept = default;

                /**
                 * @brief Destructor.
                 */
                virtual ~FFT() = default;

                friend void swap( FFT& a, FFT& b ) noexcept {
                    using std::swap;
                    swap( a._input, b._input );
                }

                /**
                 * @brief Sets the internal stored input vector.
                 * @param in The vector to copy and store.
                 */
                virtual FFT& set(
                    const std::vector<std::complex<double>>& in ) {
                    _input = in;
                    return *this;
                }

                /**
                 * @brief Sets the internal stored input vector.
                 * @param in The vector to copy and store.
                 */
                virtual FFT& set( const std::vector<double>& in ) {
                    _input.resize( in.size() );
                    for (size_t i = 0; i < in.size(); ++i) {
                        _input[ i ] = { in[ i ], 0.0 };
                    }
                    return *this;
                }

                /**
                 * @brief Computes a complex-to-complex FFT.
                 *
                 * Calculates a complex FFT from complex input.
                 *
                 * @param in The complex input data, which is not stored.
                 * @param out The output transform.
                 * @param NFFT The number of points to use for the transform.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 */
                virtual void compute( std::vector<std::complex<double>>& in,
                                      std::vector<std::complex<double>>& out,
                                      fft_sign_t sign,
                                      fft_scaling_t scaling
                                      = fft_scaling_t::NONE ) {
                    out.resize( in.size() );
                    this->compute( in.data(), out.data(), in.size(), sign,
                                   scaling );
                }

                /**
                 * @brief Computes a real-to-complex FFT.
                 *
                 * Calculates a complex FFT from real input.
                 *
                 * @param in The real input data, which is not stored.
                 * @param out The output transform.
                 * @param NFFT The number of points to use for the transform.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 */
                virtual void compute( std::vector<double>& in,
                                      std::vector<std::complex<double>>& out,
                                      fft_sign_t sign,
                                      fft_scaling_t scaling
                                      = fft_scaling_t::NONE ) {
                    out.resize( in.size() );
                    this->compute( in.data(), out.data(), in.size(), sign,
                                   scaling );
                }

                /**
                 * @brief Computes and returns a complex-to-complex FFT using
                 * stored input data.
                 *
                 * Calculates a complex FFT from complex input stored
                 * previously.  NFFT is assumed to be the size of the input
                 * data.
                 *
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 * @return The complex transform.
                 */
                virtual std::vector<std::complex<double>> compute(
                    fft_sign_t sign,
                    fft_scaling_t scaling = fft_scaling_t::NONE ) {
                    std::vector<std::complex<double>> out( _input.size() );
                    this->compute( _input.data(), out.data(), _input.size(),
                                   sign, scaling );
                    return out;
                }

                /**
                 * @brief Computes and returns a complex-to-complex FFT.
                 *
                 * Calculates a complex FFT from complex input.  NFFT
                 * is assumed to be the size of the input data.
                 *
                 * @param in The complex input data, which is not stored.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 * @return The complex transform.
                 */
                virtual std::vector<std::complex<double>> compute(
                    std::vector<std::complex<double>>& in, fft_sign_t sign,
                    fft_scaling_t scaling = fft_scaling_t::NONE ) {
                    std::vector<std::complex<double>> out( in.size() );
                    this->compute( in.data(), out.data(), in.size(), sign,
                                   scaling );
                    return out;
                }

                /**
                 * @brief Computes and returns a real-to-complex FFT.
                 *
                 * Calculates a complex FFT from real input.  NFFT
                 * is assumed to be the size of the input data.
                 *
                 * @param in The real input data, which is not stored.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 * @return The complex transform.
                 */
                virtual std::vector<std::complex<double>> compute(
                    std::vector<double>& in, fft_sign_t sign,
                    fft_scaling_t scaling = fft_scaling_t::NONE ) {
                    std::vector<std::complex<double>> out( in.size() );
                    this->compute( in.data(), out.data(), in.size(), sign,
                                   scaling );
                    return out;
                }

                /**
                 * @brief Computes the scaling factor from the scaling type and
                 * transform size.
                 *
                 * @param scaling_type The type of scaling to be applied.
                 * @param NFFT The transform size from which to calculate
                 * scaling.
                 * @return The calculated scaling factor as a double.
                 */
                static double scaling_factor( fft_scaling_t scaling_type,
                                              size_t NFFT ) {
                    if (scaling_type == fft_scaling_t::NONE) {
                        return 1.0;
                    }
                    if (NFFT == 0) {
                        throw std::invalid_argument(
                            "FFT scaling_factor: NFFT must be non-zero" );
                    }
                    if (scaling_type == fft_scaling_t::FULL) {
                        return 1.0 / static_cast<double>( NFFT );
                    } else if (scaling_type == fft_scaling_t::HALF) {
                        return 2.0 / static_cast<double>( NFFT );
                    } else {
                        throw std::out_of_range( "Unrecognized or unsupported "
                                                 "scaling type requested" );
                    }
                }

                /**
                 * @brief Computes the mirrored (f > Nyquist) half of the input
                 * spectrum.
                 *
                 * Overwrites the second half (f > Nyquist) of the
                 * input spectrum with the conjugate of the mirrored first-half
                 * element.
                 *
                 * @param in The spectrum to mirror.  The second half will be
                 * overwritten.
                 */
                static void mirror( std::vector<std::complex<double>>& in ) {
                    mirror( in.data(), in.size() );
                }

                /**
                 * @brief Computes the mirrored (f > Nyquist) half of the input
                 * spectrum.
                 *
                 * Overwrites the second half (f > Nyquist) of the
                 * input spectrum with the conjugate of the mirrored first-half
                 * element.
                 *
                 * @param in The spectrum to mirror.  The second half will be
                 * overwritten.
                 */
                static void mirror( std::complex<double> *in, size_t nfft ) {
                    for (size_t i = 1; i < ( nfft + 1 ) / 2; ++i) {
                        in[ nfft - i ] = std::conj( in[ i ] );
                    }
                }

            protected:
                std::vector<std::complex<double>> _input;
        };

        using fft_ptr_t = std::unique_ptr<FFT>;

#ifdef NCPA_HAVE_POCKETFFT
        /**
         * @class PocketFFT
         * @brief Implementation of FFT interface for PocketFFT backend.
         */
        class PocketFFT : public Cloneable<PocketFFT, FFT> {
            public:
                using FFT::compute;

                /**
                 * @brief Default constructor.
                 */
                PocketFFT() = default;

                /**
                 * @brief Complex input constructor.
                 *
                 * @param input Complex input data to store.
                 */
                PocketFFT( const std::vector<std::complex<double>>& input ) {
                    set( input );
                }

                /**
                 * @brief Real input constructor.
                 *
                 * @param input Real input data to store.
                 */
                PocketFFT( const std::vector<double>& input ) { set( input ); }

                /**
                 * @brief Copy constructor.
                 */
                PocketFFT( const PocketFFT& other ) = default;

                /**
                 * @brief Move constructor.
                 */
                PocketFFT( PocketFFT&& other ) noexcept = default;

                PocketFFT& operator=( const PocketFFT& other )     = default;
                PocketFFT& operator=( PocketFFT&& other ) noexcept = default;

                /**
                 * @brief Destructor.
                 */
                virtual ~PocketFFT() = default;

                friend void swap( PocketFFT& a, PocketFFT& b ) noexcept {
                    using std::swap;
                    swap( static_cast<Cloneable<PocketFFT, FFT>&>( a ),
                          static_cast<Cloneable<PocketFFT, FFT>&>( b ) );
                }

                /**
                 * @brief Computes a complex-to-complex FFT.
                 *
                 * Calculates a complex FFT from complex input.
                 *
                 * @param in A pointer to the complex input data.
                 * @param out A pointer to write the output transform.
                 * @param NFFT The number of points to use for the transform.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 */
                void compute( std::complex<double> *in,
                              std::complex<double> *out, size_t NFFT,
                              fft_sign_t sign,
                              fft_scaling_t scaling
                              = fft_scaling_t::NONE ) override {
                    using namespace pocketfft;
                    bool forward = ( sign == fft_sign_t::NEGATIVE );
                    shape_t shape { NFFT };
                    stride_t stride { sizeof( std::complex<double> ) };
                    shape_t axes { 0 };
                    c2c( shape, stride, stride, axes, forward, in, out,
                         FFT::scaling_factor( scaling, NFFT ), 1 );
                }

                /**
                 * @brief Computes a real-to-complex FFT.
                 *
                 * Calculates a real FFT from complex input.
                 *
                 * @param in A pointer to the real input data.
                 * @param out A pointer to write the output transform.
                 * @param NFFT The number of points to use for the transform.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 */
                void compute( double *in, std::complex<double> *out,
                              size_t NFFT, fft_sign_t sign,
                              fft_scaling_t scaling
                              = fft_scaling_t::NONE ) override {
                    using namespace pocketfft;
                    bool forward = ( sign == fft_sign_t::NEGATIVE );
                    shape_t shape { NFFT };
                    stride_t stride_in { sizeof( double ) };
                    stride_t stride_out { sizeof( std::complex<double> ) };
                    shape_t axes { 0 };
                    r2c( shape, stride_in, stride_out, axes, forward, in, out,
                         FFT::scaling_factor( scaling, NFFT ), 1 );
                    FFT::mirror( out, NFFT );
                }
        };
#endif

#ifdef NCPA_HAVE_FFTW3

        class FFTW : public Cloneable<FFTW, FFT> {
            public:
                using FFT::compute;

                /**
                 * @brief Default constructor.
                 */
                FFTW() = default;

                /**
                 * @brief Complex input constructor.
                 *
                 * @param input Complex input data to store.
                 */
                FFTW( const std::vector<std::complex<double>>& input ) {
                    set( input );
                }

                /**
                 * @brief Real input constructor.
                 *
                 * @param input Real input data to store.
                 */
                FFTW( const std::vector<double>& input ) { set( input ); }

                /**
                 * @brief Copy constructor.
                 */
                FFTW( const FFTW& other ) = default;

                /**
                 * @brief Move constructor.
                 */
                FFTW( FFTW&& other ) noexcept = default;

                FFTW& operator=( const FFTW& other )     = default;
                FFTW& operator=( FFTW&& other ) noexcept = default;

                /**
                 * @brief Destructor.
                 */
                virtual ~FFTW() = default;

                friend void swap( FFTW& a, FFTW& b ) noexcept {
                    using std::swap;
                    swap( static_cast<Cloneable<FFTW, FFT>&>( a ),
                          static_cast<Cloneable<FFTW, FFT>&>( b ) );
                }

                /**
                 * @brief Computes a complex-to-complex FFT.
                 *
                 * Calculates a complex FFT from complex input.
                 *
                 * @param in A pointer to the complex input data.
                 * @param out A pointer to write the output transform.
                 * @param NFFT The number of points to use for the transform.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 */
                void compute( std::complex<double> *in,
                              std::complex<double> *out, size_t NFFT,
                              fft_sign_t sign,
                              fft_scaling_t scaling
                              = fft_scaling_t::NONE ) override {
                    // FORWARD in FFTW is negative sign
                    int fftwsign = ( sign == fft_sign_t::NEGATIVE ? -1 : 1 );
                    fftw_plan p  = fftw_plan_dft_1d(
                        (int)NFFT, reinterpret_cast<fftw_complex *>( in ),
                        reinterpret_cast<fftw_complex *>( out ), fftwsign,
                        FFTW_ESTIMATE );
                    fftw_execute( p );
                    fftw_destroy_plan( p );
                    if (scaling != fft_scaling_t::NONE) {
                        double scale = FFT::scaling_factor( scaling, NFFT );
                        for (size_t i = 0; i < NFFT; ++i) {
                            out[ i ] *= scale;
                        }
                    }
                }

                /**
                 * @brief Computes a real-to-complex FFT.
                 *
                 * Calculates a real FFT from complex input.
                 *
                 * @param in A pointer to the real input data.
                 * @param out A pointer to write the output transform.
                 * @param NFFT The number of points to use for the transform.
                 * @param sign The sign to use for the exponential in the
                 * transform.
                 * @param scaling Scaling to apply to the transform.
                 */
                virtual void compute( double *in, std::complex<double> *out,
                                      size_t NFFT, fft_sign_t sign,
                                      fft_scaling_t scaling
                                      = fft_scaling_t::NONE ) override {
                    fftw_plan p = fftw_plan_dft_r2c_1d(
                        static_cast<int>( NFFT ), in,
                        reinterpret_cast<fftw_complex *>( out ),
                        FFTW_ESTIMATE );
                    fftw_execute( p );
                    fftw_destroy_plan( p );
                    const double scale
                        = ( scaling != fft_scaling_t::NONE )
                            ? FFT::scaling_factor( scaling, NFFT )
                            : 1.0;
                    const bool conjugate = ( sign == fft_sign_t::POSITIVE );
                    if (conjugate || scaling != fft_scaling_t::NONE) {
                        for (size_t i = 0; i <= NFFT / 2; ++i) {
                            if (conjugate) {
                                out[ i ] = std::conj( out[ i ] );
                            }
                            if (scaling != fft_scaling_t::NONE) {
                                out[ i ] *= scale;
                            }
                        }
                    }
                    FFT::mirror( out, NFFT );
                }
        };
#endif

        /**
         * @class Builder class for FFT calculators.
         */
        class FFTFactory {
            public:
                /**
                 * @brief Returns a generic FFT pointer using the specified
                 * backend.
                 *
                 * @param fft_type The desired backend.
                 * @return A generic pointer to an instance using the desired
                 * backend.
                 * @throws std::out_of_range if the requested backend is
                 * unknown or unavailable.
                 */
                static fft_ptr_t build( fft_t fft_type ) {
                    switch (fft_type) {
#ifdef NCPA_HAVE_FFTW3
                        case fft_t::FFTW:
                        case fft_t::FFTW3:
                            return std::make_unique<FFTW>();
#endif
#ifdef NCPA_HAVE_POCKETFFT
                        case fft_t::POCKETFFT:
                            return std::make_unique<PocketFFT>();
#endif
                        default:
                            throw std::out_of_range(
                                "Unsupported or unavailable FFT type "
                                "requested" );
                    }
                }

                /**
                 * @brief Returns a generic FFT pointer using the specified
                 * backend, with input prepopulated.
                 *
                 * @param fft_type The desired backend.
                 * @return A generic pointer to an instance using the desired
                 * backend.
                 * @throws std::out_of_range if the requested backend is
                 * unknown or unavailable.
                 */
                static fft_ptr_t build(
                    fft_t fft_type,
                    const std::vector<std::complex<double>>& input ) {
                    fft_ptr_t fft = build( fft_type );
                    fft->set( input );
                    return fft;
                }

                /**
                 * @brief Returns a generic FFT pointer using the specified
                 * backend, with input prepopulated.
                 *
                 * @param fft_type The desired backend.
                 * @return A generic pointer to an instance using the desired
                 * backend.
                 * @throws std::out_of_range if the requested backend is
                 * unknown or unavailable.
                 */
                static fft_ptr_t build( fft_t fft_type,
                                        const std::vector<double>& input ) {
                    fft_ptr_t fft = build( fft_type );
                    fft->set( input );
                    return fft;
                }
        };

        template<typename T>
        class _window;

        template<typename T>
        std::vector<T>& operator*=( std::vector<T>& v, const _window<T>& w );

        template<typename T>
        class _window {
            public:
                _window() : _window( 0 ) {}

                _window( size_t n, const T& val = 1.0 ) { _init( n, val ); }

                _window( const _window<T>& other ) = default;

                _window( _window<T>&& other ) noexcept = default;

                _window<T>& operator=( const _window<T>& other )     = default;
                _window<T>& operator=( _window<T>&& other ) noexcept = default;

                virtual ~_window() = default;

                friend void swap( _window<T>& a, _window<T>& b ) noexcept {
                    using std::swap;
                    swap( a._vals, b._vals );
                }

                friend std::vector<T> operator*( const std::vector<T>& v,
                                                 const _window<T>& w ) {
                    if (v.size() != w.size()) {
                        throw std::range_error( "Incompatible vector sizes "
                                                "for window multiplication" );
                    }
                    std::vector<T> x  = v;
                    x                *= w;
                    return x;
                }

                friend std::vector<T> operator*( const _window<T>& w,
                                                 const std::vector<T>& v ) {
                    return v * w;
                }

                virtual T value( size_t winsize, size_t n ) const = 0;

                virtual const _window& apply( size_t winsize, size_t n,
                                              T& point ) const {
                    point *= this->value( winsize, n );
                    return *this;
                }

                virtual const _window& apply( size_t n, T& point ) const {
                    if (this->empty()) {
                        throw std::out_of_range( "No window size set!" );
                    }
                    if (this->size() <= n) {
                        throw std::out_of_range(
                            "Point " + std::to_string( n )
                            + " out of range for window of size "
                            + std::to_string( this->size() ) );
                    } else {
                        point *= _vals.at( n );
                        return *this;
                    }
                }

                virtual const _window& apply( std::vector<T>& signal ) const {
                    bool size_matches = ( signal.size() == this->size() );
                    for (size_t n = 0; n < signal.size(); ++n) {
                        if (size_matches) {
                            signal[ n ] *= _vals[ n ];
                        } else {
                            this->apply( signal.size(), n, signal[ n ] );
                        }
                    }
                    return *this;
                }

                virtual _window& build( size_t npts ) {
                    _vals.resize( npts );
                    for (size_t i = 0; i < npts; ++i) {
                        _vals[ i ] = this->value( npts, i );
                    }
                    return *this;
                }

                virtual bool empty() const { return _vals.empty(); }

                virtual size_t size() const { return _vals.size(); }

                T& operator[]( size_t n ) { return _vals[ n ]; }

                const T& operator[]( size_t n ) const { return _vals[ n ]; }

            protected:
                void _init( size_t npts, const T& val ) {
                    _vals.resize( npts, static_cast<T>( val ) );
                }

            private:
                std::vector<T> _vals;
        };

        template<typename T>
        std::vector<T>& operator*=( std::vector<T>& v, const _window<T>& w ) {
            if (v.size() != w.size()) {
                throw std::range_error(
                    "Incompatible vector sizes for window multiplication" );
            }
            for (size_t i = 0; i < v.size(); ++i) {
                v[ i ] *= w[ i ];
            }
            return v;
        }

        template<typename T>
        class CosineWindow : public _window<T> {
            public:
                CosineWindow() : _window<T>(), _a {} {}

                CosineWindow( size_t N, const std::vector<T>& a ) :
                    _window<T>( N ), _a { a } {
                    this->build( N );
                }

                CosineWindow( size_t N, std::initializer_list<T> a ) :
                    CosineWindow<T>( N, std::vector<T> { a } ) {}

                CosineWindow( const CosineWindow<T>& other )     = default;
                CosineWindow( CosineWindow<T>&& other ) noexcept = default;
                CosineWindow<T>& operator=( const CosineWindow<T>& other )
                    = default;
                CosineWindow<T>& operator=( CosineWindow<T>&& other ) noexcept
                    = default;

                virtual ~CosineWindow() = default;

                friend void swap( CosineWindow<T>& a,
                                  CosineWindow<T>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<_window<T>&>( a ),
                          static_cast<_window<T>&>( b ) );
                    swap( a._a, b._a );
                }

                virtual T value( size_t winsize, size_t n ) const override {
                    if (winsize <= 1) {
                        return T { 1 };
                    }
                    T w       = T { 0 };
                    T kfactor = T { 1 };
                    const double base_angle
                        = 2.0 * NCPA::constants::pi_v<double>
                        * static_cast<double>( n )
                        / static_cast<double>( winsize - 1 );
                    for (size_t k = 0; k < _a.size(); ++k) {
                        w += kfactor * _a[ k ]
                           * static_cast<T>( std::cos(
                               static_cast<double>( k ) * base_angle ) );
                        kfactor = -kfactor;
                    }
                    return w;
                }

            private:
                std::vector<T> _a;
        };

        template<typename T>
        class HannWindow : public CosineWindow<T> {
            public:
                HannWindow() : CosineWindow<T>( 0, { 0.5, 0.5 } ) {}

                HannWindow( size_t n ) : CosineWindow<T>( n, { 0.5, 0.5 } ) {}

                HannWindow( const HannWindow<T>& other )     = default;
                HannWindow( HannWindow<T>&& other ) noexcept = default;
                HannWindow<T>& operator=( const HannWindow<T>& other )
                    = default;
                HannWindow<T>& operator=( HannWindow<T>&& other ) noexcept
                    = default;

                virtual ~HannWindow() = default;

                friend void swap( HannWindow<T>& a,
                                  HannWindow<T>& b ) noexcept {
                    swap( static_cast<CosineWindow<T>&>( a ),
                          static_cast<CosineWindow<T>&>( b ) );
                }
        };

        template<typename T>
        using HanningWindow = HannWindow<T>;

        template<typename T>
        class HammingWindow : public CosineWindow<T> {
            public:
                HammingWindow() : CosineWindow<T>( 0, { 0.54, 0.46 } ) {}

                HammingWindow( size_t n ) :
                    CosineWindow<T>( n, { 0.54, 0.46 } ) {}

                HammingWindow( const HammingWindow<T>& other )     = default;
                HammingWindow( HammingWindow<T>&& other ) noexcept = default;
                HammingWindow<T>& operator=( const HammingWindow<T>& other )
                    = default;
                HammingWindow<T>& operator=( HammingWindow<T>&& other ) noexcept
                    = default;

                virtual ~HammingWindow() = default;

                friend void swap( HammingWindow<T>& a,
                                  HammingWindow<T>& b ) noexcept {
                    swap( static_cast<CosineWindow<T>&>( a ),
                          static_cast<CosineWindow<T>&>( b ) );
                }
        };
    }  // namespace dsp
}  // namespace NCPA

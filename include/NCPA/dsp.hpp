/**
 * @file NCPA/dsp.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical
 * Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @version 1.0.0
 * @brief Digital signal processing utilities including FFT wrappers and window
 * functions.
 *
 * Provides a backend-agnostic Fast Fourier Transform (FFT) interface
 * supporting PocketFFT and FFTW3 backends through @ref NCPA::dsp::FFT and
 * @ref NCPA::dsp::FFTFactory, along with cosine-sum taper window classes
 * (@ref NCPA::dsp::CosineWindow, @ref NCPA::dsp::HannWindow, and
 * @ref NCPA::dsp::HammingWindow).
 *
 * @code{.cpp}
 * #include "NCPA/dsp.hpp"
 * #include <complex>
 * #include <vector>
 *
 * std::vector<double> signal( 256, 1.0 );
 * NCPA::dsp::HannWindow<double> win( signal.size() );
 * win.apply( signal );
 *
 * auto fft = NCPA::dsp::FFTFactory::build( NCPA::dsp::fft_t::POCKETFFT );
 * std::vector<std::complex<double>> spectrum
 *     = fft->compute( signal, NCPA::dsp::fft_sign_t::NEGATIVE,
 *                     NCPA::dsp::fft_scaling_t::FULL );
 * @endcode
 */
#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_FFTW3
#  include "fftw3.h"
#endif

#if NCPA_ENABLE_POCKETFFT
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
    /**
     * @namespace NCPA::dsp
     * @brief Digital signal processing utilities including FFT interfaces and
     * window functions.
     */
    namespace dsp {

        /**
         * @brief Direction (exponential sign) of a Fourier transform.
         *
         * FFT packages do not always agree as to whether a "forward" transform
         * uses a positive or negative exponential, and likewise for "inverse"
         * transforms. We eliminate ambiguity by specifying the desired sign
         * directly and leaving any necessary translations to the backend
         * implementation.
         */
        enum class fft_sign_t {
            NEGATIVE,  ///< Negative exponential sign (\f$e^{-i \omega t}\f$).
            POSITIVE   ///< Positive exponential sign (\f$e^{+i \omega t}\f$).
        };

        /**
         * @brief Desired FFT backend package.
         */
        enum class fft_t {
            FFTW,      ///< FFTW backend (alias for FFTW3).
            FFTW3,     ///< FFTW3 backend.
            POCKETFFT  ///< PocketFFT header-only backend.
        };

/**
 * @def NCPA_DEFAULT_FFT_T
 * @brief Default @ref NCPA::dsp::fft_t backend selected at compile time
 *        (`FFTW3` when enabled, otherwise `POCKETFFT`).
 */
#if NCPA_ENABLE_FFTW3
#  define NCPA_DEFAULT_FFT_T NCPA::dsp::fft_t::FFTW3
#else
#  define NCPA_DEFAULT_FFT_T NCPA::dsp::fft_t::POCKETFFT
#endif

        /**
         * @brief Scaling to apply to transform output.
         *
         * @todo Make each interface smart enough to use its own default
         * scaling.
         */
        enum class fft_scaling_t {
            NONE,  ///< Unscaled output (factor of 1).
            HALF,  ///< Half-spectrum scaling (factor of \f$2 / N\f$).
            FULL   ///< Full-spectrum scaling (factor of \f$1 / N\f$).
        };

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
                 * @param other The FFT instance to copy from.
                 */
                FFT( const FFT& other ) = default;

                /**
                 * @brief Move constructor.
                 * @param other The FFT instance to move from.
                 */
                FFT( FFT&& other ) noexcept = default;

                /**
                 * @brief Copy assignment operator.
                 * @param other The FFT instance to copy from.
                 * @return Reference to this FFT object.
                 */
                FFT& operator=( const FFT& other ) = default;

                /**
                 * @brief Move assignment operator.
                 * @param other The FFT instance to move from.
                 * @return Reference to this FFT object.
                 */
                FFT& operator=( FFT&& other ) noexcept = default;

                /**
                 * @brief Destructor.
                 */
                virtual ~FFT() = default;

                /**
                 * @brief Swaps the stored input data of two FFT instances.
                 * @param a First FFT instance.
                 * @param b Second FFT instance.
                 */
                friend void swap( FFT& a, FFT& b ) noexcept {
                    using std::swap;
                    swap( a._input, b._input );
                }

                /**
                 * @brief Sets the internal stored input vector from complex
                 * data.
                 * @param in The complex vector to copy and store.
                 * @return Reference to this FFT object.
                 */
                virtual FFT& set(
                    const std::vector<std::complex<double>>& in ) {
                    _input = in;
                    return *this;
                }

                /**
                 * @brief Sets the internal stored input vector from real data.
                 * @param in The real vector to convert to complex and store.
                 * @return Reference to this FFT object.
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
                 * Calculates a complex FFT from complex input, resizing @p out
                 * to match the size of @p in.
                 *
                 * @param in The complex input data, which is not stored.
                 * @param out The output transform vector.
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
                 * Calculates a complex FFT from real input, resizing @p out
                 * to match the size of @p in.
                 *
                 * @param in The real input data, which is not stored.
                 * @param out The output transform vector.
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
                [[nodiscard]]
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
                [[nodiscard]]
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
                [[nodiscard]]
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
                 * @throws std::invalid_argument if @p scaling_type is not
                 * @ref fft_scaling_t::NONE and @p NFFT is zero.
                 * @throws std::out_of_range if @p scaling_type is unrecognized
                 * or unsupported.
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
                 * @param in The spectrum to mirror. The second half will be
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
                 * @param in Pointer to the spectrum array to mirror. The
                 * second half will be overwritten.
                 * @param nfft Total number of points in the spectrum.
                 */
                static void mirror( std::complex<double> *in, size_t nfft ) {
                    for (size_t i = 1; i < ( nfft + 1 ) / 2; ++i) {
                        in[ nfft - i ] = std::conj( in[ i ] );
                    }
                }

            protected:
                std::vector<std::complex<double>> _input;
        };

        /**
         * @brief Owning smart pointer to a polymorphic @ref FFT instance.
         */
        using fft_ptr_t = std::unique_ptr<FFT>;

#if NCPA_ENABLE_POCKETFFT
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
                 * @param other The PocketFFT instance to copy from.
                 */
                PocketFFT( const PocketFFT& other ) = default;

                /**
                 * @brief Move constructor.
                 * @param other The PocketFFT instance to move from.
                 */
                PocketFFT( PocketFFT&& other ) noexcept = default;

                /**
                 * @brief Copy assignment operator.
                 * @param other The PocketFFT instance to copy from.
                 * @return Reference to this PocketFFT object.
                 */
                PocketFFT& operator=( const PocketFFT& other ) = default;

                /**
                 * @brief Move assignment operator.
                 * @param other The PocketFFT instance to move from.
                 * @return Reference to this PocketFFT object.
                 */
                PocketFFT& operator=( PocketFFT&& other ) noexcept = default;

                /**
                 * @brief Destructor.
                 */
                virtual ~PocketFFT() = default;

                /**
                 * @brief Swaps two PocketFFT instances.
                 * @param a First PocketFFT instance.
                 * @param b Second PocketFFT instance.
                 */
                friend void swap( PocketFFT& a, PocketFFT& b ) noexcept {
                    using std::swap;
                    swap( static_cast<Cloneable<PocketFFT, FFT>&>( a ),
                          static_cast<Cloneable<PocketFFT, FFT>&>( b ) );
                }

                /**
                 * @brief Computes a complex-to-complex FFT.
                 *
                 * Calculates a complex FFT from complex input using PocketFFT.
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
                 * Calculates a full conjugate-symmetric complex FFT from real
                 * input using PocketFFT.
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

#if NCPA_ENABLE_FFTW3
        /**
         * @class FFTW
         * @brief Implementation of the @ref FFT interface using the FFTW3
         * backend.
         */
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
                 * @param other The FFTW instance to copy from.
                 */
                FFTW( const FFTW& other ) = default;

                /**
                 * @brief Move constructor.
                 * @param other The FFTW instance to move from.
                 */
                FFTW( FFTW&& other ) noexcept = default;

                /**
                 * @brief Copy assignment operator.
                 * @param other The FFTW instance to copy from.
                 * @return Reference to this FFTW object.
                 */
                FFTW& operator=( const FFTW& other ) = default;

                /**
                 * @brief Move assignment operator.
                 * @param other The FFTW instance to move from.
                 * @return Reference to this FFTW object.
                 */
                FFTW& operator=( FFTW&& other ) noexcept = default;

                /**
                 * @brief Destructor.
                 */
                virtual ~FFTW() = default;

                /**
                 * @brief Swaps two FFTW instances.
                 * @param a First FFTW instance.
                 * @param b Second FFTW instance.
                 */
                friend void swap( FFTW& a, FFTW& b ) noexcept {
                    using std::swap;
                    swap( static_cast<Cloneable<FFTW, FFT>&>( a ),
                          static_cast<Cloneable<FFTW, FFT>&>( b ) );
                }

                /**
                 * @brief Computes a complex-to-complex FFT.
                 *
                 * Calculates a complex FFT from complex input using FFTW3.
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
                 * Calculates a full conjugate-symmetric complex FFT from real
                 * input using FFTW3.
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
         * @class FFTFactory
         * @brief Factory class for constructing backend-specific @ref FFT
         * calculators.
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
#if NCPA_ENABLE_FFTW3
                        case fft_t::FFTW:
                        case fft_t::FFTW3:
                            return std::make_unique<FFTW>();
#endif
#if NCPA_ENABLE_POCKETFFT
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
                 * backend, with complex input prepopulated.
                 *
                 * @param fft_type The desired backend.
                 * @param input Complex input data to store in the FFT object.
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
                 * backend, with real input prepopulated.
                 *
                 * @param fft_type The desired backend.
                 * @param input Real input data to store in the FFT object.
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

        /**
         * @class _window
         * @brief Abstract base class for 1-D signal-processing taper windows.
         *
         * Stores precomputed window weights and provides methods and operators
         * for applying the window to scalar points or signal vectors.
         *
         * @tparam T Floating-point element type of the window weights.
         */
        template<typename T>
        class _window {
            public:
                /**
                 * @brief Default constructor creating an empty window.
                 */
                _window() : _window( 0 ) {}

                /**
                 * @brief Constructs a window of @p n points initialized to @p
                 * val.
                 * @param n Number of points in the window.
                 * @param val Initial weight value for every point.
                 */
                _window( size_t n, const T& val = 1.0 ) { _init( n, val ); }

                /**
                 * @brief Copy constructor.
                 * @param other The window to copy from.
                 */
                _window( const _window<T>& other ) = default;

                /**
                 * @brief Move constructor.
                 * @param other The window to move from.
                 */
                _window( _window<T>&& other ) noexcept = default;

                /**
                 * @brief Copy assignment operator.
                 * @param other The window to copy from.
                 * @return Reference to this window.
                 */
                _window<T>& operator=( const _window<T>& other ) = default;

                /**
                 * @brief Move assignment operator.
                 * @param other The window to move from.
                 * @return Reference to this window.
                 */
                _window<T>& operator=( _window<T>&& other ) noexcept = default;

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~_window() = default;

                /**
                 * @brief Swaps the contents of two windows.
                 * @param a First window.
                 * @param b Second window.
                 */
                friend void swap( _window<T>& a, _window<T>& b ) noexcept {
                    using std::swap;
                    swap( a._vals, b._vals );
                }

                /**
                 * @brief Multiplies a signal vector element-wise by a window.
                 * @param v Input signal vector.
                 * @param w Window to apply.
                 * @return A new vector containing the windowed signal.
                 * @throws std::range_error if @p v and @p w have different
                 * sizes.
                 */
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

                /**
                 * @brief Multiplies a window element-wise by a signal vector.
                 * @param w Window to apply.
                 * @param v Input signal vector.
                 * @return A new vector containing the windowed signal.
                 * @throws std::range_error if @p w and @p v have different
                 * sizes.
                 */
                friend std::vector<T> operator*( const _window<T>& w,
                                                 const std::vector<T>& v ) {
                    return v * w;
                }

                /**
                 * @brief Computes the window value at a given sample index.
                 * @param winsize Total number of samples in the window.
                 * @param n Zero-based sample index.
                 * @return Window weight at index @p n for a window of length
                 * @p winsize.
                 */
                virtual T value( size_t winsize, size_t n ) const = 0;

                /**
                 * @brief Applies the window weight for a specified window
                 * length to a single sample in place.
                 * @param winsize Total number of samples in the window.
                 * @param n Zero-based sample index.
                 * @param point Sample value to scale in place.
                 * @return Const reference to this window.
                 */
                virtual const _window& apply( size_t winsize, size_t n,
                                              T& point ) const {
                    point *= this->value( winsize, n );
                    return *this;
                }

                /**
                 * @brief Applies the precomputed window weight at index @p n
                 * to a single sample in place.
                 * @param n Zero-based sample index.
                 * @param point Sample value to scale in place.
                 * @return Const reference to this window.
                 * @throws std::out_of_range if the window is empty or @p n is
                 * out of bounds.
                 */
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

                /**
                 * @brief Applies the window to an entire signal vector in
                 * place.
                 *
                 * Uses cached window weights if @p signal matches the window's
                 * precomputed size; otherwise evaluates @ref value on the fly
                 * for each sample.
                 *
                 * @param signal Signal vector to scale in place.
                 * @return Const reference to this window.
                 */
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

                /**
                 * @brief Precomputes and stores window weights for a given
                 * length.
                 * @param npts Number of samples in the window.
                 * @return Reference to this window.
                 */
                virtual _window& build( size_t npts ) {
                    _vals.resize( npts );
                    for (size_t i = 0; i < npts; ++i) {
                        _vals[ i ] = this->value( npts, i );
                    }
                    return *this;
                }

                /**
                 * @brief Checks whether the window has no precomputed weights.
                 * @return @c true if the window size is zero, @c false
                 * otherwise.
                 */
                virtual bool empty() const { return _vals.empty(); }

                /**
                 * @brief Returns the number of precomputed weights in the
                 * window.
                 * @return Number of points in the window.
                 */
                virtual size_t size() const { return _vals.size(); }

                /**
                 * @brief Accesses the precomputed window weight at index @p n.
                 * @param n Zero-based sample index.
                 * @return Mutable reference to the weight at index @p n.
                 */
                T& operator[]( size_t n ) { return _vals[ n ]; }

                /**
                 * @brief Accesses the precomputed window weight at index @p n.
                 * @param n Zero-based sample index.
                 * @return Const reference to the weight at index @p n.
                 */
                const T& operator[]( size_t n ) const { return _vals[ n ]; }

            protected:
                void _init( size_t npts, const T& val ) {
                    _vals.resize( npts, static_cast<T>( val ) );
                }

            private:
                std::vector<T> _vals;
        };

        /**
         * @brief Multiplies a signal vector element-wise by a window in place.
         * @tparam T Element type of the signal and window.
         * @param v Signal vector to scale in place.
         * @param w Window whose weights are multiplied into @p v.
         * @return Reference to the modified signal vector @p v.
         * @throws std::range_error if @p v and @p w have different sizes.
         */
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

        /**
         * @class CosineWindow
         * @brief General cosine-sum taper window.
         *
         * Computes weights of the form
         * \f$w[n] = \sum_{k=0}^{K-1} (-1)^k a_k \cos\left(\frac{2 \pi k n}{N -
         * 1}\right)\f$ for coefficients \f$a_k\f$.
         *
         * @tparam T Floating-point element type of the window weights and
         * coefficients.
         */
        template<typename T>
        class CosineWindow : public _window<T> {
            public:
                /**
                 * @brief Default constructor creating an empty cosine window
                 * with no coefficients.
                 */
                CosineWindow() : _window<T>(), _a {} {}

                /**
                 * @brief Constructs and builds a cosine-sum window from a
                 * vector of coefficients.
                 * @param N Number of samples in the window.
                 * @param a Vector of cosine-sum coefficients \f$a_k\f$.
                 */
                CosineWindow( size_t N, const std::vector<T>& a ) :
                    _window<T>( N ), _a { a } {
                    this->build( N );
                }

                /**
                 * @brief Constructs and builds a cosine-sum window from an
                 * initializer list of coefficients.
                 * @param N Number of samples in the window.
                 * @param a Initializer list of cosine-sum coefficients
                 * \f$a_k\f$.
                 */
                CosineWindow( size_t N, std::initializer_list<T> a ) :
                    CosineWindow<T>( N, std::vector<T> { a } ) {}

                /**
                 * @brief Copy constructor.
                 * @param other The CosineWindow to copy from.
                 */
                CosineWindow( const CosineWindow<T>& other ) = default;

                /**
                 * @brief Move constructor.
                 * @param other The CosineWindow to move from.
                 */
                CosineWindow( CosineWindow<T>&& other ) noexcept = default;

                /**
                 * @brief Copy assignment operator.
                 * @param other The CosineWindow to copy from.
                 * @return Reference to this CosineWindow.
                 */
                CosineWindow<T>& operator=( const CosineWindow<T>& other )
                    = default;

                /**
                 * @brief Move assignment operator.
                 * @param other The CosineWindow to move from.
                 * @return Reference to this CosineWindow.
                 */
                CosineWindow<T>& operator=( CosineWindow<T>&& other ) noexcept
                    = default;

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~CosineWindow() = default;

                /**
                 * @brief Swaps two CosineWindow instances.
                 * @param a First CosineWindow.
                 * @param b Second CosineWindow.
                 */
                friend void swap( CosineWindow<T>& a,
                                  CosineWindow<T>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<_window<T>&>( a ),
                          static_cast<_window<T>&>( b ) );
                    swap( a._a, b._a );
                }

                /**
                 * @brief Evaluates the cosine-sum window at sample index @p n.
                 * @param winsize Total number of samples in the window.
                 * Returns 1 if @p winsize <= 1.
                 * @param n Zero-based sample index.
                 * @return Window weight at index @p n.
                 */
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
                           * static_cast<T>( std::cos( static_cast<double>( k )
                                                       * base_angle ) );
                        kfactor = -kfactor;
                    }
                    return w;
                }

            private:
                std::vector<T> _a;
        };

        /**
         * @class HannWindow
         * @brief Raised-cosine Hann taper window with coefficients {0.5, 0.5}.
         * @tparam T Floating-point element type of the window weights.
         */
        template<typename T>
        class HannWindow : public CosineWindow<T> {
            public:
                /**
                 * @brief Default constructor creating an empty Hann window.
                 */
                HannWindow() : CosineWindow<T>( 0, { 0.5, 0.5 } ) {}

                /**
                 * @brief Constructs and builds a Hann window of length @p n.
                 * @param n Number of samples in the window.
                 */
                HannWindow( size_t n ) : CosineWindow<T>( n, { 0.5, 0.5 } ) {}

                /**
                 * @brief Copy constructor.
                 * @param other The HannWindow to copy from.
                 */
                HannWindow( const HannWindow<T>& other ) = default;

                /**
                 * @brief Move constructor.
                 * @param other The HannWindow to move from.
                 */
                HannWindow( HannWindow<T>&& other ) noexcept = default;

                /**
                 * @brief Copy assignment operator.
                 * @param other The HannWindow to copy from.
                 * @return Reference to this HannWindow.
                 */
                HannWindow<T>& operator=( const HannWindow<T>& other )
                    = default;

                /**
                 * @brief Move assignment operator.
                 * @param other The HannWindow to move from.
                 * @return Reference to this HannWindow.
                 */
                HannWindow<T>& operator=( HannWindow<T>&& other ) noexcept
                    = default;

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~HannWindow() = default;

                /**
                 * @brief Swaps two HannWindow instances.
                 * @param a First HannWindow.
                 * @param b Second HannWindow.
                 */
                friend void swap( HannWindow<T>& a,
                                  HannWindow<T>& b ) noexcept {
                    swap( static_cast<CosineWindow<T>&>( a ),
                          static_cast<CosineWindow<T>&>( b ) );
                }
        };

        /**
         * @brief Alias for @ref HannWindow.
         * @tparam T Floating-point element type of the window weights.
         */
        template<typename T>
        using HanningWindow = HannWindow<T>;

        /**
         * @class HammingWindow
         * @brief Hamming taper window with coefficients {0.54, 0.46}.
         * @tparam T Floating-point element type of the window weights.
         */
        template<typename T>
        class HammingWindow : public CosineWindow<T> {
            public:
                /**
                 * @brief Default constructor creating an empty Hamming window.
                 */
                HammingWindow() : CosineWindow<T>( 0, { 0.54, 0.46 } ) {}

                /**
                 * @brief Constructs and builds a Hamming window of length @p
                 * n.
                 * @param n Number of samples in the window.
                 */
                HammingWindow( size_t n ) :
                    CosineWindow<T>( n, { 0.54, 0.46 } ) {}

                /**
                 * @brief Copy constructor.
                 * @param other The HammingWindow to copy from.
                 */
                HammingWindow( const HammingWindow<T>& other ) = default;

                /**
                 * @brief Move constructor.
                 * @param other The HammingWindow to move from.
                 */
                HammingWindow( HammingWindow<T>&& other ) noexcept = default;

                /**
                 * @brief Copy assignment operator.
                 * @param other The HammingWindow to copy from.
                 * @return Reference to this HammingWindow.
                 */
                HammingWindow<T>& operator=( const HammingWindow<T>& other )
                    = default;

                /**
                 * @brief Move assignment operator.
                 * @param other The HammingWindow to move from.
                 * @return Reference to this HammingWindow.
                 */
                HammingWindow<T>& operator=(
                    HammingWindow<T>&& other ) noexcept = default;

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~HammingWindow() = default;

                /**
                 * @brief Swaps two HammingWindow instances.
                 * @param a First HammingWindow.
                 * @param b Second HammingWindow.
                 */
                friend void swap( HammingWindow<T>& a,
                                  HammingWindow<T>& b ) noexcept {
                    swap( static_cast<CosineWindow<T>&>( a ),
                          static_cast<CosineWindow<T>&>( b ) );
                }
        };
    }  // namespace dsp
}  // namespace NCPA

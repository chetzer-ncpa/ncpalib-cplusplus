/**
 * @file NCPA/propagation/gaussian_starter.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Gaussian analytical starter fields for parabolic equation models.
 *
 * Defines `NCPA::propagation::gaussian_starter`, implementing narrow-angle and
 * wide-angle (orders 1–3) Gaussian PE starters satisfying a rigid ground
 * boundary condition and referenced to a unit source at 1 km.
 *
 * @code{.cpp}
 * #include "NCPA/propagation/gaussian_starter.hpp"
 *
 * std::vector<double> z = NCPA::math::linspace( 0.0, 20000.0, 401 );
 * NCPA::propagation::gaussian_starter starter;
 * starter.build( NCPA::propagation::starter_t::GAUSSIAN_WIDE1, z, 0.0, k0 );
 * @endcode
 */
#pragma once

#include "NCPA/propagation/declarations.hpp"
#include "NCPA/propagation/generic_starter.hpp"

#include <complex>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace propagation {

        /**
         * @brief Analytical Gaussian starter engine for parabolic equation
         *        propagation models.
         *
         * Supports `starter_t::GAUSSIAN_NARROW`, `GAUSSIAN_WIDE1`,
         * `GAUSSIAN_WIDE2`, and `GAUSSIAN_WIDE3` formulations with image-source
         * reflection for a rigid ground boundary condition.
         */
        class gaussian_starter
            : public Cloneable<gaussian_starter, generic_starter> {
            public:
                /// @brief Complex scalar element type.
                using complex_t = std::complex<double>;

                /// @brief Default constructor.
                gaussian_starter() = default;

                /// @brief Virtual destructor.
                virtual ~gaussian_starter() = default;

                /**
                 * @brief Populates the Gaussian starter across one or more
                 *        azimuth slices, each with its own source altitude.
                 * @param flavor Gaussian starter variant (`GAUSSIAN_NARROW`,
                 *        `GAUSSIAN_WIDE1`, `GAUSSIAN_WIDE2`, or
                 *        `GAUSSIAN_WIDE3`).
                 * @param z Altitude grid vector (m).
                 * @param zs Source height for each azimuth slice (m); length
                 *        determines `ntheta()`.
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @return Reference to `*this` for method chaining.
                 * @throws std::range_error If @p flavor is not a supported
                 *         Gaussian starter type.
                 */
                gaussian_starter& build( starter_t flavor,
                                         const std::vector<double>& z,
                                         const std::vector<double>& zs,
                                         double k0 ) {
                    _type   = flavor;
                    _ntheta = zs.size();
                    _z      = z;
                    _starter.clear();
                    _starter.resize( z.size() * zs.size() );
                    for (size_t j = 0; j < _ntheta; ++j) {
                        _build_segment( z, zs[ j ], k0, j * z.size() );
                    }
                    return *this;
                }

                /**
                 * @brief Populates the Gaussian starter with a single source
                 *        altitude replicated across @p ntheta azimuth slices.
                 * @param flavor Gaussian starter variant.
                 * @param z Altitude grid vector (m).
                 * @param zs Source height (m).
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @param ntheta Number of azimuth slices (defaults to `1`).
                 * @return Reference to `*this` for method chaining.
                 * @throws std::range_error If @p flavor is not a supported
                 *         Gaussian starter type.
                 */
                gaussian_starter& build( starter_t flavor,
                                         const std::vector<double>& z,
                                         double zs, double k0,
                                         size_t ntheta = 1 ) {
                    return this->build(
                        flavor, z, std::vector<double>( ntheta, zs ), k0 );
                }

                /**
                 * @brief Evaluates the narrow-angle Gaussian starter at a
                 *        single altitude.
                 * @param z Receiver altitude (m).
                 * @param zs Source altitude (m).
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @return Complex starter field value referenced to 1 km.
                 */
                static complex_t narrow_value( double z, double zs,
                                               double k0 ) {
                    double fac = 2.0;
                    double dzm = z - zs;
                    double dzp = z + zs;
                    complex_t cup( 0.0, k0 );
                    //  Reference to a unit charge at 1km.
                    cup = 1000.0 * std::sqrt( cup );
                    complex_t tempval( -( k0 * k0 / fac ) * dzm * dzm, 0.0 );
                    complex_t tempval_image( -( k0 * k0 / fac ) * dzp * dzp,
                                             0.0 );
                    tempval
                        = cup
                        * ( std::exp( tempval ) + std::exp( tempval_image ) );
                    return tempval;
                }

                /**
                 * @brief Evaluates the first-order wide-angle Gaussian starter
                 *        at a single altitude.
                 * @param z Receiver altitude (m).
                 * @param zs Source altitude (m).
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @return Complex starter field value referenced to 1 km.
                 */
                static complex_t wide1_value( double z, double zs,
                                              double k0 ) {
                    double fac = 3.0;
                    complex_t cup( 0.0, k0 );
                    cup                = 1000.0 * std::sqrt( cup );
                    double dzm         = z - zs;
                    double dzp         = z + zs;
                    double k02         = k0 * k0;
                    complex_t tempval  = -( k02 / fac ) * dzm * dzm;
                    complex_t tempval2 = -( k02 / fac ) * dzp * dzp;
                    tempval            = ( 1.3717 - 0.3701 * k02 * dzm * dzm )
                                       * std::exp( tempval );
                    tempval += cup * ( 1.3717 - 0.3701 * k02 * dzp * dzp )
                             * std::exp( tempval2 );
                    return tempval;
                    //  Reference to a unit charge at 1km.
                }

                /**
                 * @brief Evaluates the second-order wide-angle Gaussian
                 *        starter at a single altitude.
                 * @param z Receiver altitude (m).
                 * @param zs Source altitude (m).
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @return Complex starter field value referenced to 1 km.
                 */
                static complex_t wide2_value( double z, double zs,
                                              double k0 ) {
                    complex_t cup( 0.0, k0 );
                    cup        = 1000.0 * std::sqrt( cup );
                    double fac = 3.0;

                    double k02  = k0 * k0;
                    double k04  = k02 * k02;
                    double dzm  = z - zs;
                    double dzm2 = dzm * dzm;
                    double dzm4 = dzm2 * dzm2;
                    double dzp  = z + zs;
                    double dzp2 = dzp * dzp;
                    double dzp4 = dzp2 * dzp2;

                    complex_t tempval( -( k02 / fac ) * dzm2, 0.0 );
                    complex_t tempval2( -( k02 / fac ) * dzp2, 0.0 );

                    complex_t prefac1( 1.9705 - 1.1685 * k02 * dzm2
                                           + 0.0887 * k04 * dzm4,
                                       0.0 );
                    complex_t prefac2( 1.9705 - 1.1685 * k02 * dzp2
                                           + 0.0887 * k04 * dzp4,
                                       0.0 );
                    tempval  = cup * prefac1 * std::exp( tempval );
                    tempval += cup * prefac2 * std::exp( tempval2 );
                    return tempval;
                    //  Reference to a unit charge at 1km.
                }

                /**
                 * @brief Evaluates the third-order wide-angle Gaussian starter
                 *        at a single altitude.
                 * @param z Receiver altitude (m).
                 * @param zs Source altitude (m).
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @return Complex starter field value referenced to 1 km.
                 */
                static complex_t wide3_value( double z, double zs,
                                              double k0 ) {
                    complex_t cup( 0.0, k0 );
                    cup        = 1000.0 * std::sqrt( cup );
                    double fac = 3.0;

                    double k02  = k0 * k0;
                    double k04  = k02 * k02;
                    double k06  = k04 * k02;
                    double k08  = k04 * k04;
                    double dzm  = z - zs;
                    double dzm2 = dzm * dzm;
                    double dzm4 = dzm2 * dzm2;
                    double dzm6 = dzm4 * dzm2;
                    double dzm8 = dzm4 * dzm4;
                    double dzp  = z + zs;
                    double dzp2 = dzp * dzp;
                    double dzp4 = dzp2 * dzp2;
                    double dzp6 = dzp4 * dzp2;
                    double dzp8 = dzp4 * dzp4;

                    complex_t tempval( -( k02 / fac ) * dzm * dzm, 0.0 );
                    complex_t tempval2( -( k02 / fac ) * dzp * dzp, 0.0 );
                    // complex_t ik0( 0.0, k0 );
                    complex_t prefac1(
                        9.6982 - 20.3785 * k02 * dzm2 + 6.0191 * k04 * dzm4
                            - 0.4846 * k06 * dzm6 + 0.0105 * k08 * dzm8,
                        0.0 );
                    complex_t prefac2(
                        9.6982 - 20.3785 * k02 * dzp2 + 6.0191 * k04 * dzp4
                            - 0.4846 * k06 * dzp6 + 0.0105 * k08 * dzp8,
                        0.0 );
                    tempval  = cup * prefac1 * std::exp( tempval );
                    tempval += cup * prefac2 * std::exp( tempval2 );
                    return tempval;
                    //  Reference to a unit charge at 1km.
                }

            protected:
                /**
                 * @brief Populates one altitude slice of `_starter` starting
                 *        at offset @p startind.
                 * @param z Altitude grid vector (m).
                 * @param zs Source altitude for this slice (m).
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @param startind Starting index within `_starter`.
                 * @throws std::range_error If `_type` is not a supported
                 *         Gaussian starter variant.
                 */
                void _build_segment( const std::vector<double>& z, double zs,
                                     double k0, size_t startind = 0 ) {
                    for (size_t i = 0; i < z.size(); ++i) {
                        switch (_type) {
                            case starter_t::GAUSSIAN_NARROW:
                                _starter.at( i + startind )
                                    = narrow_value( z[ i ], zs, k0 );
                                break;
                            case starter_t::GAUSSIAN_WIDE1:
                                _starter.at( i + startind )
                                    = wide1_value( z[ i ], zs, k0 );
                                break;
                            case starter_t::GAUSSIAN_WIDE2:
                                _starter.at( i + startind )
                                    = wide2_value( z[ i ], zs, k0 );
                                break;
                            case starter_t::GAUSSIAN_WIDE3:
                                _starter.at( i + startind )
                                    = wide3_value( z[ i ], zs, k0 );
                                break;
                            default:
                                throw std::range_error(
                                    "PadePEGaussianStarter: Unsupported "
                                    "starter "
                                    "flavor requested" );
                        }
                    }
                }
        };

    }  // namespace propagation
}  // namespace NCPA


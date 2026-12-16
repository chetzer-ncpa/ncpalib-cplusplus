/**
 * @file NCPA/atmosphere/calculations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical
 * Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @version 1.0.0
 * @brief Acoustic and thermodynamic atmospheric property calculations.
 *
 * Provides unit-aware helpers for converting between temperature, pressure,
 * density, sound speed, horizontal wind components, wind speed/direction,
 * projected wind component, and Sutherland-Bass atmospheric attenuation.
 *
 * All primary overloads accept `NCPA::units::WithUnits<double>` and
 * `NCPA::units::WithUnits<Container>` for any iterable container such as
 * `std::vector<double>`, `NCPA::arrays::SmartVector<double>`, or
 * `NCPA::arrays::SmartArray<N, double>`.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere/calculations.hpp"
 *
 * using namespace NCPA::atmos;
 * using NCPA::units::WithUnits;
 *
 * auto c   = t2c( WithUnits<double>( 288.15, "K" ) );       // ~340.29 m/s
 * auto rho = tp2d( WithUnits<double>( 288.15, "K" ),
 *                  WithUnits<double>( 101325.0, "Pa" ) );   // ~1.225 kg/m3
 * auto ws  = uv2ws( WithUnits<double>( 3.0, "m/s" ),
 *                   WithUnits<double>( 4.0, "m/s" ) );      // 5.0 m/s
 * auto alp = attenuation_sutherland_bass(
 *                WithUnits<double>( 10.0, "km" ),
 *                WithUnits<double>( 223.25, "K" ),
 *                WithUnits<double>( 26500.0, "Pa" ),
 *                WithUnits<double>( 0.4135, "kg/m3" ), 1.0 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/geographic.hpp"
#include "NCPA/math.hpp"
#include "NCPA/units.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

// Units for tp2d calculations
#define NCPA_ATMOS_TP2D_T_UNITS_STR "K"
#define NCPA_ATMOS_TP2D_P_UNITS_STR "Pa"
#define NCPA_ATMOS_TP2D_D_UNITS_STR "kg/m3"
#define NCPA_ATMOS_TP2D_T_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_TP2D_T_UNITS_STR )
#define NCPA_ATMOS_TP2D_P_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_TP2D_P_UNITS_STR )
#define NCPA_ATMOS_TP2D_D_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_TP2D_D_UNITS_STR )

// Units for t2c() calculations
#define NCPA_ATMOS_T2C_T_UNITS_STR "K"
#define NCPA_ATMOS_T2C_C_UNITS_STR "m/s"
#define NCPA_ATMOS_T2C_T_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_T2C_T_UNITS_STR )
#define NCPA_ATMOS_T2C_C_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_T2C_C_UNITS_STR )

// Units for c2t() calculations
#define NCPA_ATMOS_C2T_T_UNITS_STR "K"
#define NCPA_ATMOS_C2T_C_UNITS_STR "m/s"
#define NCPA_ATMOS_C2T_T_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_C2T_T_UNITS_STR )
#define NCPA_ATMOS_C2T_C_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_C2T_C_UNITS_STR )

// Units for pd2c() calculations
#define NCPA_ATMOS_PD2C_P_UNITS_STR "Pa"
#define NCPA_ATMOS_PD2C_D_UNITS_STR "kg/m3"
#define NCPA_ATMOS_PD2C_C_UNITS_STR "m/s"
#define NCPA_ATMOS_PD2C_P_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_PD2C_P_UNITS_STR )
#define NCPA_ATMOS_PD2C_D_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_PD2C_D_UNITS_STR )
#define NCPA_ATMOS_PD2C_C_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_PD2C_C_UNITS_STR )

// Units for uv2wd() calculations
#define NCPA_ATMOS_UV2WD_WD_UNITS_STR "deg"
#define NCPA_ATMOS_UV2WD_WD_UNITS \
    NCPA::units::Units::from_string( NCPA_ATMOS_UV2WD_WD_UNITS_STR )

// Units for attenuation_sutherland_bass() calculations
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_P_UNITS_STR     "Pa"
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_D_UNITS_STR     "kg/m3"
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_T_UNITS_STR     "K"
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_Z_UNITS_STR     "km"
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS_STR "np/m"
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_P_UNITS \
    NCPA::units::Units::from_string(                   \
        NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_P_UNITS_STR )
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_D_UNITS \
    NCPA::units::Units::from_string(                   \
        NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_D_UNITS_STR )
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_T_UNITS \
    NCPA::units::Units::from_string(                   \
        NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_T_UNITS_STR )
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_Z_UNITS \
    NCPA::units::Units::from_string(                   \
        NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_Z_UNITS_STR )
#define NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS \
    NCPA::units::Units::from_string(                       \
        NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS_STR )

namespace NCPA {
    namespace atmos {

        namespace detail {
            inline double sutherland_bass_scalar_si( double z_km, double T_K,
                                                     double P_Pa,
                                                     double D_kgm3,
                                                     double freq_Hz ) {
                constexpr double mu_o
                    = 18.192e-6;  // Reference viscosity [kg/(m*s)]
                constexpr double T_o = 293.15;    // Reference temperature [K]
                constexpr double P_o = 101325.0;  // Reference pressure [Pa]
                constexpr double S   = 117.0;     // Sutherland constant [K]
                constexpr double pi  = NCPA::constants::pi_v<double>;

                // Heat capacity at constant volume/pressure & characteristic
                // temperature for O2, N2, CO2, and O3
                constexpr double Cv_R[ 4 ] = { 2.5, 2.5, 3.0, 3.0 };
                constexpr double Cp_R[ 4 ] = { 3.5, 3.5, 4.0, 4.0 };
                constexpr double theta[ 4 ]
                    = { 2239.1, 3352.0, 915.0, 1037.0 };

                const double c_snd_z
                    = std::sqrt( constants::GAMMA() * P_Pa / D_kgm3 );
                const double mu = mu_o * std::sqrt( T_K / T_o )
                                * ( ( 1.0 + S / T_o ) / ( 1.0 + S / T_K ) );
                const double nu = ( 8.0 * pi * freq_Hz * mu ) / ( 3.0 * P_Pa );

                const double z  = z_km;
                const double z2 = z * z;
                const double z3 = z2 * z;
                const double z4 = z3 * z;
                const double z5 = z4 * z;

                double X[ 7 ];
                // O2 profile
                if (z > 90.0) {
                    X[ 0 ]
                        = std::pow( 10.0, 49.296 - 1.5524 * z + 1.8714e-2 * z2
                                              - 1.1069e-4 * z3 + 3.199e-7 * z4
                                              - 3.6211e-10 * z5 );
                } else {
                    X[ 0 ] = std::pow( 10.0, -0.67887 );
                }

                // N2 profile
                if (z > 76.0) {
                    X[ 1 ] = std::pow( 10.0, 1.3972e-1 - 5.6269e-3 * z
                                                 + 3.9407e-5 * z2
                                                 - 1.0737e-7 * z3 );
                } else {
                    X[ 1 ] = std::pow( 10.0, -0.10744 );
                }

                // CO2 profile
                X[ 2 ] = std::pow( 10.0, -3.3979 );

                // O3 profile
                if (z > 80.0) {
                    X[ 3 ] = std::pow( 10.0, -4.234 - 3.0975e-2 * z );
                } else {
                    X[ 3 ]
                        = std::pow( 10.0, -19.027 + 1.3093 * z - 4.6496e-2 * z2
                                              + 7.8543e-4 * z3 - 6.5169e-6 * z4
                                              + 2.1343e-8 * z5 );
                }

                // O profile
                if (z > 95.0) {
                    X[ 4 ] = std::pow( 10.0, -3.2456 + 4.6642e-2 * z
                                                 - 2.6894e-4 * z2
                                                 + 5.264e-7 * z3 );
                } else {
                    X[ 4 ] = std::pow( 10.0, -11.195 + 1.5408e-1 * z
                                                 - 1.4348e-3 * z2
                                                 + 1.0166e-5 * z3 );
                }

                // N profile
                X[ 5 ] = std::pow( 10.0, -53.746 + 1.5439 * z - 1.8824e-2 * z2
                                             + 1.1587e-4 * z3 - 3.5399e-7 * z4
                                             + 4.2609e-10 * z5 );

                // H2O profile (check z > 100 before z > 30 so upper-atmosphere
                // branch is reachable)
                if (z > 100.0) {
                    X[ 6 ] = std::pow( 10.0, -0.62534 - 8.3665e-2 * z );
                } else if (z > 30.0) {
                    X[ 6 ] = std::pow( 10.0,
                                       -4.2563 + 7.6245e-2 * z - 2.1824e-3 * z2
                                           - 2.3010e-6 * z3 + 2.4265e-7 * z4
                                           - 1.2500e-9 * z5 );
                } else {
                    X[ 6 ] = std::pow( 10.0,
                                       -1.7491 + 4.4986e-2 * z - 6.8549e-2 * z2
                                           + 5.4639e-3 * z3 - 1.5539e-4 * z4
                                           + 1.5063e-6 * z5 );
                }

                const double X_ON = ( X[ 0 ] + X[ 1 ] ) / 0.9903;

                // Rotational collision number
                const double T_m13   = std::pow( T_K, -1.0 / 3.0 );
                const double Z_rot_0 = 54.1 * std::exp( -17.3 * T_m13 );
                const double Z_rot_1 = 63.3 * std::exp( -16.7 * T_m13 );
                const double Z_rot_
                    = 1.0 / ( ( X[ 1 ] / Z_rot_1 ) + ( X[ 0 ] / Z_rot_0 ) );

                // Nondimensional atmospheric quantities
                const double sigma = 5.0 / std::sqrt( 21.0 );
                const double nn
                    = ( 4.0 / 5.0 ) * std::sqrt( 3.0 / 7.0 ) * Z_rot_;
                const double chi  = 3.0 * nn * nu / 4.0;
                const double cchi = 2.36 * chi;

                // Classical + rotational loss/dispersion
                const double nu2   = nu * nu;
                const double cchi2 = cchi * cchi;
                const double a_cl
                    = ( 2.0 * pi * freq_Hz / c_snd_z )
                    * std::sqrt(
                          0.5 * ( std::sqrt( 1.0 + nu2 ) - 1.0 )
                          * ( 1.0 + cchi2 )
                          / ( ( 1.0 + nu2 )
                              * ( 1.0
                                  + ( sigma * cchi ) * ( sigma * cchi ) ) ) );
                const double a_rot
                    = ( 2.0 * pi * freq_Hz / c_snd_z ) * X_ON
                    * ( ( sigma * sigma - 1.0 ) * chi / ( 2.0 * sigma ) )
                    * std::sqrt( 0.5 * ( std::sqrt( 1.0 + nu2 ) + 1.0 )
                                 / ( ( 1.0 + nu2 ) * ( 1.0 + cchi2 ) ) );
                const double a_diff = 0.003 * a_cl;

                // Vibrational relaxation
                const double Tr = std::pow( T_K / T_o, -1.0 / 3.0 ) - 1.0;
                const double A1
                    = ( X[ 0 ] + X[ 1 ] ) * 24.0 * std::exp( -9.16 * Tr );
                const double A2   = ( X[ 4 ] + X[ 5 ] ) * 2400.0;
                const double B    = 40400.0 * std::exp( 10.0 * Tr );
                const double C    = 0.02 * std::exp( -11.2 * Tr );
                const double D    = 0.391 * std::exp( 8.41 * Tr );
                const double E    = 9.0 * std::exp( -19.9 * Tr );
                const double F    = 60000.0;
                const double G    = 28000.0 * std::exp( -4.17 * Tr );
                const double H    = 22000.0 * std::exp( -7.68 * Tr );
                const double I    = 15100.0 * std::exp( -10.4 * Tr );
                const double J    = 11500.0 * std::exp( -9.17 * Tr );
                const double K    = 8.48e8 * std::exp( 9.17 * Tr );
                const double L    = std::exp( -7.72 * Tr );
                const double ZZ   = H * X[ 2 ] + I * ( X[ 0 ] + 0.5 * X[ 4 ] )
                                  + J * ( X[ 1 ] + 0.5 * X[ 5 ] )
                                  + K * ( X[ 6 ] + X[ 3 ] );
                const double hu   = 100.0 * ( X[ 3 ] + X[ 6 ] );
                const double pref = ( P_Pa / P_o ) * ( mu_o / mu );
                const double f_vib[ 4 ]
                    = { pref * ( A1 + A2 + B * hu * ( C + hu ) * ( D + hu ) ),
                        pref * ( E + F * X[ 3 ] + G * X[ 6 ] ), pref * ZZ,
                        pref * 1.2e5 * L };

                double a_vib = 0.0;
                for (size_t m = 0; m < 4; ++m) {
                    const double ratio = theta[ m ] / T_K;
                    const double exp_r = std::exp( -ratio );
                    const double denom = 1.0 - exp_r;
                    const double C_R
                        = ( ratio * ratio * exp_r ) / ( denom * denom );
                    const double A_max = ( X[ m ] * ( pi * 0.5 ) * C_R )
                                       / ( Cp_R[ m ] * ( Cv_R[ m ] + C_R ) );
                    const double fr    = freq_Hz / f_vib[ m ];
                    a_vib += ( A_max / c_snd_z )
                           * ( ( 2.0 * freq_Hz * freq_Hz / f_vib[ m ] )
                               / ( 1.0 + fr * fr ) );
                }
                return a_cl + a_rot + a_diff + a_vib;
            }
        }  // namespace detail

        namespace detail {
            template<typename C, typename = void>
            struct has_shape : std::false_type {};

            template<typename C>
            struct has_shape<
                C, std::void_t<decltype( std::declval<const C&>().shape() )>>
                : std::true_type {};

            template<typename Container>
            inline void assert_same_shape( const Container& a,
                                           const Container& b,
                                           const char *fn ) {
                if constexpr (has_shape<Container>::value) {
                    if (a.shape() != b.shape()) {
                        throw std::invalid_argument(
                            std::string( fn )
                            + ": array shapes do not match" );
                    }
                } else {
                    if (a.size() != b.size()) {
                        throw std::invalid_argument(
                            std::string( fn )
                            + ": container sizes do not match" );
                    }
                }
            }
        }  // namespace detail

        // =====================================================================
        // Modern C++17 overloads using NCPA::units::WithUnits & any iterable
        // container (std::vector<double>, SmartVector<double>,
        // SmartArray<N,double>)
        // =====================================================================

        // --- Temperature & Pressure -> Density (ideal gas: rho = P / (R * T))
        /**
         * @brief Computes air density from scalar temperature and pressure
         *        using the ideal gas law (\f$\rho = P / (R T)\f$).
         * @param t Temperature with units.
         * @param p Pressure with units.
         * @param units_out Desired output density units (defaults to
         *        `"kg/m3"`; if null, returns `"kg/m3"`).
         * @return Density with the requested output units.
         */
        inline NCPA::units::WithUnits<double> tp2d(
            const NCPA::units::WithUnits<double>& t,
            const NCPA::units::WithUnits<double>& p,
            const units_ptr_t units_out = NCPA_ATMOS_TP2D_D_UNITS ) {
            const double rho_si
                = p.get_as( NCPA_ATMOS_TP2D_P_UNITS )
                / ( constants::R() * t.get_as( NCPA_ATMOS_TP2D_T_UNITS ) );
            NCPA::units::WithUnits<double> res( rho_si,
                                                NCPA_ATMOS_TP2D_D_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        /**
         * @brief Computes element-wise air density from temperature and
         *        pressure containers using the ideal gas law.
         * @tparam Container Iterable container type (e.g.,
         * `std::vector<double>`, `SmartVector<double>`, or `SmartArray<N,
         * double>`).
         * @param t Temperature values with units.
         * @param p Pressure values with units (must have the same shape/size
         * as @p t).
         * @param units_out Desired output density units (defaults to
         *        `"kg/m3"`; if null, returns `"kg/m3"`).
         * @return Container of density values with the requested output units.
         * @throws std::invalid_argument If @p t and @p p shapes or sizes do
         * not match.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> tp2d(
            const NCPA::units::WithUnits<Container>& t,
            const NCPA::units::WithUnits<Container>& p,
            const units_ptr_t units_out = NCPA_ATMOS_TP2D_D_UNITS ) {
            detail::assert_same_shape( t.get(), p.get(), "tp2d" );
            const auto t_si = t.as( NCPA_ATMOS_TP2D_T_UNITS );
            const auto p_si = p.as( NCPA_ATMOS_TP2D_P_UNITS );
            Container out   = t.get();
            auto it_t       = t_si.begin();
            auto it_p       = p_si.begin();
            for (auto it_o = out.begin(); it_o != out.end();
                 ++it_o, ++it_t, ++it_p) {
                *it_o = *it_p / ( constants::R() * ( *it_t ) );
            }
            NCPA::units::WithUnits<Container> res( std::move( out ),
                                                   NCPA_ATMOS_TP2D_D_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        // --- Temperature -> Sound Speed
        /**
         * @brief Computes adiabatic sound speed from scalar temperature
         *        (\f$c = \sqrt{\gamma R T}\f$).
         * @param t Temperature with units.
         * @param units_out Desired output speed units (defaults to `"m/s"`;
         *        if null, returns `"m/s"`).
         * @return Sound speed with the requested output units.
         */
        inline NCPA::units::WithUnits<double> t2c(
            const NCPA::units::WithUnits<double>& t,
            const units_ptr_t units_out = NCPA_ATMOS_T2C_C_UNITS ) {
            NCPA::units::WithUnits<double> res(
                std::sqrt( t.get_as( NCPA_ATMOS_T2C_T_UNITS )
                           * constants::GAMMA() * constants::R() ),
                NCPA_ATMOS_T2C_C_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        /**
         * @brief Computes element-wise adiabatic sound speed from a container
         *        of temperatures.
         * @tparam Container Iterable container type.
         * @param t Temperature values with units.
         * @param units_out Desired output speed units (defaults to `"m/s"`;
         *        if null, returns `"m/s"`).
         * @return Container of sound speeds with the requested output units.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> t2c(
            const NCPA::units::WithUnits<Container>& t,
            const units_ptr_t units_out = NCPA_ATMOS_T2C_C_UNITS ) {
            const auto t_si = t.as( NCPA_ATMOS_T2C_T_UNITS );
            Container out   = t.get();
            auto it_t       = t_si.begin();
            for (auto it_o = out.begin(); it_o != out.end(); ++it_o, ++it_t) {
                *it_o = std::sqrt( ( *it_t ) * constants::GAMMA()
                                   * constants::R() );
            }
            NCPA::units::WithUnits<Container> res( std::move( out ),
                                                   NCPA_ATMOS_T2C_C_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        // --- Sound Speed -> Temperature
        /**
         * @brief Computes temperature from scalar adiabatic sound speed
         *        (\f$T = c^2 / (\gamma R)\f$).
         * @param c Sound speed with units.
         * @param units_out Desired output temperature units (defaults to
         * `"K"`; if null, returns `"K"`).
         * @return Temperature with the requested output units.
         */
        inline NCPA::units::WithUnits<double> c2t(
            const NCPA::units::WithUnits<double>& c,
            const units_ptr_t units_out = NCPA_ATMOS_C2T_T_UNITS ) {
            const double cmps = c.get_as( NCPA_ATMOS_C2T_C_UNITS );
            NCPA::units::WithUnits<double> res(
                cmps * cmps / ( constants::GAMMA() * constants::R() ),
                NCPA_ATMOS_C2T_T_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        /**
         * @brief Computes element-wise temperature from a container of sound
         *        speeds.
         * @tparam Container Iterable container type.
         * @param c Sound speed values with units.
         * @param units_out Desired output temperature units (defaults to
         * `"K"`; if null, returns `"K"`).
         * @return Container of temperatures with the requested output units.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> c2t(
            const NCPA::units::WithUnits<Container>& c,
            const units_ptr_t units_out = NCPA_ATMOS_C2T_T_UNITS ) {
            const auto c_si = c.as( NCPA_ATMOS_C2T_C_UNITS );
            Container out   = c.get();
            auto it_c       = c_si.begin();
            for (auto it_o = out.begin(); it_o != out.end(); ++it_o, ++it_c) {
                *it_o = ( *it_c ) * ( *it_c )
                      / ( constants::GAMMA() * constants::R() );
            }
            NCPA::units::WithUnits<Container> res( std::move( out ),
                                                   NCPA_ATMOS_C2T_T_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        // --- Pressure & Density -> Sound Speed
        /**
         * @brief Computes adiabatic sound speed from scalar pressure and
         *        density (\f$c = \sqrt{\gamma P / \rho}\f$).
         * @param p Pressure with units.
         * @param d Density with units.
         * @param units_out Desired output speed units (defaults to `"m/s"`;
         *        if null, returns `"m/s"`).
         * @return Sound speed with the requested output units.
         */
        inline NCPA::units::WithUnits<double> pd2c(
            const NCPA::units::WithUnits<double>& p,
            const NCPA::units::WithUnits<double>& d,
            const units_ptr_t units_out = NCPA_ATMOS_PD2C_C_UNITS ) {
            NCPA::units::WithUnits<double> res(
                std::sqrt( constants::GAMMA()
                           * p.get_as( NCPA_ATMOS_PD2C_P_UNITS )
                           / d.get_as( NCPA_ATMOS_PD2C_D_UNITS ) ),
                NCPA_ATMOS_PD2C_C_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        /**
         * @brief Computes element-wise adiabatic sound speed from pressure and
         *        density containers.
         * @tparam Container Iterable container type.
         * @param p Pressure values with units.
         * @param d Density values with units (must have the same shape/size as
         * @p p).
         * @param units_out Desired output speed units (defaults to `"m/s"`;
         *        if null, returns `"m/s"`).
         * @return Container of sound speeds with the requested output units.
         * @throws std::invalid_argument If @p p and @p d shapes or sizes do
         * not match.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> pd2c(
            const NCPA::units::WithUnits<Container>& p,
            const NCPA::units::WithUnits<Container>& d,
            const units_ptr_t units_out = NCPA_ATMOS_PD2C_C_UNITS ) {
            detail::assert_same_shape( p.get(), d.get(), "pd2c" );
            const auto p_si = p.as( NCPA_ATMOS_PD2C_P_UNITS );
            const auto d_si = d.as( NCPA_ATMOS_PD2C_D_UNITS );
            Container out   = p.get();
            auto it_p       = p_si.begin();
            auto it_d       = d_si.begin();
            for (auto it_o = out.begin(); it_o != out.end();
                 ++it_o, ++it_p, ++it_d) {
                *it_o
                    = std::sqrt( constants::GAMMA() * ( *it_p ) / ( *it_d ) );
            }
            NCPA::units::WithUnits<Container> res( std::move( out ),
                                                   NCPA_ATMOS_PD2C_C_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        // --- U & V Winds ->  Component along Azimuth (deg)
        /**
         * @brief Projects scalar horizontal wind components (@p u, @p v) onto
         *        a propagation azimuth (degrees clockwise from North).
         * @param u Zonal (eastward) wind component with units.
         * @param v Meridional (northward) wind component with units.
         * @param azimuth Propagation azimuth in degrees clockwise from North.
         * @param units_out Desired output wind-speed units (defaults to the
         *        units of @p u when null).
         * @return Wind component along @p azimuth with the requested units.
         */
        inline NCPA::units::WithUnits<double> uv2wc(
            const NCPA::units::WithUnits<double>& u,
            const NCPA::units::WithUnits<double>& v, double azimuth,
            const units_ptr_t units_out = nullptr ) {
            const units_ptr_t uout
                = ( units_out == nullptr ? u.get_units() : units_out );
            return NCPA::units::WithUnits<double> {
                u.get_as( uout ) * std::sin( NCPA::math::deg2rad( azimuth ) )
                    + v.get_as( uout )
                          * std::cos( NCPA::math::deg2rad( azimuth ) ),
                uout
            };
        }

        /**
         * @brief Projects element-wise horizontal wind component containers
         *        (@p u, @p v) onto a propagation azimuth (degrees clockwise
         *        from North).
         * @tparam Container Iterable container type.
         * @param u Zonal (eastward) wind components with units.
         * @param v Meridional (northward) wind components with units (must
         *        match shape/size of @p u).
         * @param azimuth Propagation azimuth in degrees clockwise from North.
         * @param units_out Desired output wind-speed units (defaults to the
         *        units of @p u when null).
         * @return Container of wind components along @p azimuth with the
         *         requested units.
         * @throws std::invalid_argument If @p u and @p v shapes or sizes do
         *         not match.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> uv2wc(
            const NCPA::units::WithUnits<Container>& u,
            const NCPA::units::WithUnits<Container>& v, double azimuth,
            const units_ptr_t units_out = nullptr ) {
            detail::assert_same_shape( u.get(), v.get(), "uv2wc" );
            const units_ptr_t uout
                = ( units_out == nullptr ? u.get_units() : units_out );
            const auto u_conv = u.as( uout );
            const auto v_conv = v.as( uout );
            Container out     = u.get();
            auto it_u         = u_conv.begin();
            auto it_v         = v_conv.begin();
            double sinaz      = std::sin( NCPA::math::deg2rad( azimuth ) );
            double cosaz      = std::cos( NCPA::math::deg2rad( azimuth ) );
            for (auto it_o = out.begin(); it_o != out.end();
                 ++it_o, ++it_u, ++it_v) {
                *it_o = *it_u * sinaz + *it_v * cosaz;
            }
            return NCPA::units::WithUnits<Container>( std::move( out ), uout );
        }

        // --- U & V Winds -> Wind Speed
        /**
         * @brief Computes horizontal wind speed magnitude from scalar zonal
         *        (@p u) and meridional (@p v) wind components.
         * @param u Zonal (eastward) wind component with units.
         * @param v Meridional (northward) wind component with units.
         * @param units_out Desired output speed units (defaults to the units
         *        of @p u when null).
         * @return Wind speed magnitude with the requested output units.
         */
        inline NCPA::units::WithUnits<double> uv2ws(
            const NCPA::units::WithUnits<double>& u,
            const NCPA::units::WithUnits<double>& v,
            const units_ptr_t units_out = nullptr ) {
            const units_ptr_t uout
                = ( units_out == nullptr ? u.get_units() : units_out );
            const double uu = u.get_as( uout );
            const double vv = v.get_as( uout );
            return NCPA::units::WithUnits<double>( std::hypot( uu, vv ),
                                                   uout );
        }

        /**
         * @brief Computes element-wise horizontal wind speed magnitude from
         *        zonal (@p u) and meridional (@p v) wind component containers.
         * @tparam Container Iterable container type.
         * @param u Zonal (eastward) wind components with units.
         * @param v Meridional (northward) wind components with units (must
         *        match the shape/size of @p u).
         * @param units_out Desired output speed units (defaults to the units
         *        of @p u when null).
         * @return Container of wind speed magnitudes with the requested output
         * units.
         * @throws std::invalid_argument If @p u and @p v shapes or sizes do
         * not match.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> uv2ws(
            const NCPA::units::WithUnits<Container>& u,
            const NCPA::units::WithUnits<Container>& v,
            const units_ptr_t units_out = nullptr ) {
            detail::assert_same_shape( u.get(), v.get(), "uv2ws" );
            const units_ptr_t uout
                = ( units_out == nullptr ? u.get_units() : units_out );
            const auto u_conv = u.as( uout );
            const auto v_conv = v.as( uout );
            Container out     = u.get();
            auto it_u         = u_conv.begin();
            auto it_v         = v_conv.begin();
            for (auto it_o = out.begin(); it_o != out.end();
                 ++it_o, ++it_u, ++it_v) {
                *it_o = std::hypot( *it_u, *it_v );
            }
            return NCPA::units::WithUnits<Container>( std::move( out ), uout );
        }

        // --- U & V Winds -> Wind Direction
        /**
         * @brief Computes geographic wind direction (azimuth blowing toward,
         *        clockwise from north) from scalar zonal (@p u) and meridional
         *        (@p v) wind components.
         * @param u Zonal (eastward) wind component with units.
         * @param v Meridional (northward) wind component with units.
         * @param units_out Desired output angle units (defaults to `"deg"`;
         *        if null, returns `"deg"`).
         * @return Wind direction azimuth with the requested output units.
         */
        inline NCPA::units::WithUnits<double> uv2wd(
            const NCPA::units::WithUnits<double>& u,
            const NCPA::units::WithUnits<double>& v,
            const units_ptr_t units_out = NCPA_ATMOS_UV2WD_WD_UNITS ) {
            const double deg = NCPA::geographic::math2az( NCPA::math::rad2deg(
                std::atan2( v.get_as( u.get_units() ), u.get() ) ) );
            NCPA::units::WithUnits<double> res( deg,
                                                NCPA_ATMOS_UV2WD_WD_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        /**
         * @brief Computes element-wise geographic wind direction (azimuth
         *        blowing toward, clockwise from north) from zonal (@p u) and
         *        meridional (@p v) wind containers.
         * @tparam Container Iterable container type.
         * @param u Zonal (eastward) wind components with units.
         * @param v Meridional (northward) wind components with units (must
         *        match the shape/size of @p u).
         * @param units_out Desired output angle units (defaults to `"deg"`;
         *        if null, returns `"deg"`).
         * @return Container of wind direction azimuths with the requested
         * output units.
         * @throws std::invalid_argument If @p u and @p v shapes or sizes do
         * not match.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> uv2wd(
            const NCPA::units::WithUnits<Container>& u,
            const NCPA::units::WithUnits<Container>& v,
            const units_ptr_t units_out = NCPA_ATMOS_UV2WD_WD_UNITS ) {
            detail::assert_same_shape( u.get(), v.get(), "uv2wd" );
            const auto v_conv = v.as( u.get_units() );
            Container out     = u.get();
            auto it_u         = u.begin();
            auto it_v         = v_conv.begin();
            for (auto it_o = out.begin(); it_o != out.end();
                 ++it_o, ++it_u, ++it_v) {
                *it_o = NCPA::geographic::math2az(
                    NCPA::math::rad2deg( std::atan2( *it_v, *it_u ) ) );
            }
            NCPA::units::WithUnits<Container> res( std::move( out ),
                                                   NCPA_ATMOS_UV2WD_WD_UNITS );
            return ( units_out == nullptr ? res : res.as( units_out ) );
        }

        // --- Wind Speed & Direction -> Component along Azimuth (deg)
        /**
         * @brief Projects a scalar wind speed and direction onto a specified
         *        propagation azimuth.
         * @param ws Wind speed magnitude with units.
         * @param wd Wind direction azimuth with angular units.
         * @param az Propagation azimuth in degrees (clockwise from north).
         * @param units_out Desired output speed units (defaults to the units
         *        of @p ws when null).
         * @return Wind component along @p az with the requested output units.
         */
        inline NCPA::units::WithUnits<double> w2wc(
            const NCPA::units::WithUnits<double>& ws,
            const NCPA::units::WithUnits<double>& wd, double az,
            const units_ptr_t units_out = nullptr ) {
            const units_ptr_t uout
                = ( units_out == nullptr ? ws.get_units() : units_out );
            const double val
                = ws.get_as( uout )
                * std::cos(
                      wd.get_as( NCPA::units::Units::from_string( "rad" ) )
                      - NCPA::math::deg2rad( az ) );
            return NCPA::units::WithUnits<double>( val, uout );
        }

        /**
         * @brief Projects element-wise wind speed and direction containers
         *        onto a specified propagation azimuth.
         * @tparam Container Iterable container type.
         * @param ws Wind speed magnitudes with units.
         * @param wd Wind direction azimuths with angular units (must match
         *        the shape/size of @p ws).
         * @param az Propagation azimuth in degrees (clockwise from north).
         * @param units_out Desired output speed units (defaults to the units
         *        of @p ws when null).
         * @return Container of projected wind components with the requested
         * output units.
         * @throws std::invalid_argument If @p ws and @p wd shapes or sizes do
         * not match.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> w2wc(
            const NCPA::units::WithUnits<Container>& ws,
            const NCPA::units::WithUnits<Container>& wd, double az,
            const units_ptr_t units_out = nullptr ) {
            detail::assert_same_shape( ws.get(), wd.get(), "w2wc" );
            const units_ptr_t uout
                = ( units_out == nullptr ? ws.get_units() : units_out );
            const auto ws_conv = ws.as( uout );
            const auto wd_rad
                = wd.as( NCPA::units::Units::from_string( "rad" ) );
            const double az_rad = NCPA::math::deg2rad( az );
            Container out       = ws.get();
            auto it_s           = ws_conv.begin();
            auto it_d           = wd_rad.begin();
            for (auto it_o = out.begin(); it_o != out.end();
                 ++it_o, ++it_s, ++it_d) {
                *it_o = ( *it_s ) * std::cos( ( *it_d ) - az_rad );
            }
            return NCPA::units::WithUnits<Container>( std::move( out ), uout );
        }

        // --- Sutherland-Bass Atmospheric Attenuation
        /**
         * @brief Computes scalar atmospheric acoustic attenuation using the
         *        Sutherland-Bass (2004) absorption model.
         * @param zs Altitude with length units.
         * @param ts Temperature with temperature units.
         * @param ps Pressure with pressure units.
         * @param ds Density with density units.
         * @param freq Acoustic frequency in Hz.
         * @param units_out Desired output attenuation units (defaults to
         *        `"np/m"`; if null, returns `"np/m"`).
         * @return Attenuation coefficient with the requested output units.
         */
        inline NCPA::units::WithUnits<double> attenuation_sutherland_bass(
            const NCPA::units::WithUnits<double>& zs,
            const NCPA::units::WithUnits<double>& ts,
            const NCPA::units::WithUnits<double>& ps,
            const NCPA::units::WithUnits<double>& ds, double freq,
            const units_ptr_t units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS ) {
            const double alpha_si = detail::sutherland_bass_scalar_si(
                zs.get_as( NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_Z_UNITS ),
                ts.get_as( NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_T_UNITS ),
                ps.get_as( NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_P_UNITS ),
                ds.get_as( NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_D_UNITS ),
                freq );
            NCPA::units::WithUnits<double> alpha(
                alpha_si, NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS );
            return ( units_out == nullptr ? alpha : alpha.as( units_out ) );
        }

        /**
         * @brief Computes element-wise atmospheric acoustic attenuation using
         *        the Sutherland-Bass (2004) absorption model.
         * @tparam Container Iterable container type.
         * @param zs Altitudes with length units.
         * @param ts Temperatures with temperature units (must match shape/size
         * of @p zs).
         * @param ps Pressures with pressure units (must match shape/size of @p
         * zs).
         * @param ds Densities with density units (must match shape/size of @p
         * zs).
         * @param freq Acoustic frequency in Hz.
         * @param units_out Desired output attenuation units (defaults to
         *        `"np/m"`; if null, returns `"np/m"`).
         * @return Container of attenuation coefficients with the requested
         * output units.
         * @throws std::invalid_argument If input container shapes or sizes do
         * not match.
         */
        template<typename Container,
                 std::enable_if_t<NCPA::types::is_iterable_v<Container>, int>
                 = 0>
        inline NCPA::units::WithUnits<Container> attenuation_sutherland_bass(
            const NCPA::units::WithUnits<Container>& zs,
            const NCPA::units::WithUnits<Container>& ts,
            const NCPA::units::WithUnits<Container>& ps,
            const NCPA::units::WithUnits<Container>& ds, double freq,
            const units_ptr_t units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS ) {
            detail::assert_same_shape( zs.get(), ts.get(),
                                       "attenuation_sutherland_bass" );
            detail::assert_same_shape( zs.get(), ps.get(),
                                       "attenuation_sutherland_bass" );
            detail::assert_same_shape( zs.get(), ds.get(),
                                       "attenuation_sutherland_bass" );
            const auto z_si
                = zs.as( NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_Z_UNITS );
            const auto t_si
                = ts.as( NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_T_UNITS );
            const auto p_si
                = ps.as( NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_P_UNITS );
            const auto d_si
                = ds.as( NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_D_UNITS );
            Container out = zs.get();
            auto iz       = z_si.begin();
            auto it       = t_si.begin();
            auto ip       = p_si.begin();
            auto id       = d_si.begin();
            for (auto io = out.begin(); io != out.end();
                 ++io, ++iz, ++it, ++ip, ++id) {
                *io = detail::sutherland_bass_scalar_si( *iz, *it, *ip, *id,
                                                         freq );
            }
            NCPA::units::WithUnits<Container> alpha(
                std::move( out ),
                NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS );
            return ( units_out == nullptr ? alpha : alpha.as( units_out ) );
        }

        // =====================================================================
        // Backwards-compatible legacy overloads (ScalarWithUnits /
        // VectorWithUnits / Vector3DWithUnits / ndvector) — all inline so no
        // ODR violations, with all physics & unit bugs fixed.
        // =====================================================================
#if defined( __clang__ ) || defined( __GNUC__ )
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

        // temperature and pressure to density
        inline scalar_u_t tp2d( const scalar_u_t& t, const scalar_u_t& p,
                                const units_ptr_t units_out
                                = NCPA_ATMOS_TP2D_D_UNITS ) {
            auto r = tp2d(
                NCPA::units::WithUnits<double>( t.get(), t.get_units() ),
                NCPA::units::WithUnits<double>( p.get(), p.get_units() ),
                units_out );
            return scalar_u_t( r.get(), r.get_units() );
        }

        inline scalar_u_t tp2d( double t, const units_ptr_t t_units, double p,
                                const units_ptr_t p_units,
                                const units_ptr_t units_out
                                = NCPA_ATMOS_TP2D_D_UNITS ) {
            auto r = tp2d( NCPA::units::WithUnits<double>( t, t_units ),
                           NCPA::units::WithUnits<double>( p, p_units ),
                           units_out );
            return scalar_u_t( r.get(), r.get_units() );
        }

        // temperature to sound speed
        inline scalar_u_t t2c( const scalar_u_t& t ) {
            auto r = t2c(
                NCPA::units::WithUnits<double>( t.get(), t.get_units() ) );
            return scalar_u_t( r.get(), r.get_units() );
        }

        inline scalar_u_t t2c( double t, const std::string& units ) {
            return t2c( scalar_u_t( t, units ) );
        }

        inline vector_u_t t2c( const vector_u_t& t ) {
            vector_u_t c( t.size(), NCPA_ATMOS_T2C_C_UNITS );
            for (size_t i = 0; i < t.size(); i++) {
                c.set( i, t2c( t.get_scalar( i ) ) );
            }
            return c;
        }

        inline vector_u_t t2c( const std::vector<double>& t,
                               const std::string& units ) {
            return t2c( vector_u_t( t, units ) );
        }

        inline std::vector<double> t2c(
            const NCPA::arrays::ndvector<1, double>& t,
            const units_ptr_t units ) {
            std::vector<double> c( t.size() );
            for (size_t i = 0; i < t.size(); ++i) {
                c[ i ] = t2c( NCPA::units::WithUnits<double>( t[ i ], units ) )
                             .get();
            }
            return c;
        }

        inline double t2c( const NCPA::arrays::ndvector<0, double>& t,
                           const units_ptr_t units ) {
            return t2c( NCPA::units::WithUnits<double>(
                            static_cast<double>( t ), units ) )
                .get();
        }

        template<size_t N>
        inline NCPA::arrays::ndvector<N, double> t2c(
            const NCPA::arrays::ndvector<N, double>& t,
            const units_ptr_t units ) {
            NCPA::arrays::ndvector<N, double> c = t;
            for (size_t i = 0; i < t.size(); ++i) {
                c[ i ] = t2c( NCPA::arrays::ndvector<N - 1, double>( t[ i ] ),
                              units );
            }
            return c;
        }

        // sound speed to temperature
        inline scalar_u_t c2t( const scalar_u_t& c ) {
            auto r = c2t(
                NCPA::units::WithUnits<double>( c.get(), c.get_units() ) );
            return scalar_u_t( r.get(), r.get_units() );
        }

        inline scalar_u_t c2t( double c, const std::string& units ) {
            return c2t( scalar_u_t( c, units ) );
        }

        inline vector_u_t c2t( const vector_u_t& c ) {
            vector_u_t t( c.size(), NCPA_ATMOS_C2T_T_UNITS );
            for (size_t i = 0; i < c.size(); i++) {
                t.set( i, c2t( c.get_scalar( i ) ) );
            }
            return t;
        }

        inline vector_u_t c2t( const std::vector<double>& c,
                               const std::string& units ) {
            return c2t( vector_u_t( c, units ) );
        }

        inline std::vector<double> c2t(
            const NCPA::arrays::ndvector<1, double>& c,
            const units_ptr_t units ) {
            std::vector<double> t( c.size() );
            for (size_t i = 0; i < c.size(); ++i) {
                t[ i ] = c2t( NCPA::units::WithUnits<double>( c[ i ], units ) )
                             .get();
            }
            return t;
        }

        inline double c2t( const NCPA::arrays::ndvector<0, double>& c,
                           const units_ptr_t units ) {
            return c2t( NCPA::units::WithUnits<double>(
                            static_cast<double>( c ), units ) )
                .get();
        }

        template<size_t N>
        inline NCPA::arrays::ndvector<N, double> c2t(
            const NCPA::arrays::ndvector<N, double>& c,
            const units_ptr_t units ) {
            NCPA::arrays::ndvector<N, double> t = c;
            for (size_t i = 0; i < c.size(); ++i) {
                t[ i ] = c2t( NCPA::arrays::ndvector<N - 1, double>( c[ i ] ),
                              units );
            }
            return t;
        }

        // pressure and density to sound speed
        inline scalar_u_t pd2c( const scalar_u_t& p, const scalar_u_t& d,
                                const units_ptr_t units_out
                                = NCPA_ATMOS_PD2C_C_UNITS ) {
            auto r = pd2c(
                NCPA::units::WithUnits<double>( p.get(), p.get_units() ),
                NCPA::units::WithUnits<double>( d.get(), d.get_units() ),
                units_out );
            return scalar_u_t( r.get(), r.get_units() );
        }

        inline scalar_u_t pd2c( double p, const std::string& p_units, double d,
                                const std::string& d_units,
                                const std::string& units_out
                                = NCPA_ATMOS_PD2C_C_UNITS_STR ) {
            return pd2c( scalar_u_t( p, p_units ), scalar_u_t( d, d_units ),
                         NCPA::units::Units::from_string( units_out ) );
        }

        inline vector_u_t pd2c( const vector_u_t& p, const vector_u_t& d,
                                const units_ptr_t units_out
                                = NCPA_ATMOS_PD2C_C_UNITS ) {
            vector_u_t c( p.size(), units_out );
            for (size_t i = 0; i < p.size(); i++) {
                c.set( i, pd2c( p.get_scalar( i ), d.get_scalar( i ),
                                units_out ) );
            }
            return c;
        }

        inline vector_u_t pd2c( const std::vector<double>& p,
                                const std::string& p_units,
                                const std::vector<double>& d,
                                const std::string& d_units,
                                const std::string& units_out
                                = NCPA_ATMOS_PD2C_C_UNITS_STR ) {
            return pd2c( vector_u_t( p, p_units ), vector_u_t( d, d_units ),
                         NCPA::units::Units::from_string( units_out ) );
        }

        inline double pd2c( const double& p, const units_ptr_t p_units,
                            const double& d, const units_ptr_t d_units,
                            const units_ptr_t units_out
                            = NCPA_ATMOS_PD2C_C_UNITS ) {
            return pd2c( NCPA::units::WithUnits<double>( p, p_units ),
                         NCPA::units::WithUnits<double>( d, d_units ),
                         units_out )
                .get();
        }

        inline double pd2c( const NCPA::arrays::ndvector<0, double>& p,
                            const units_ptr_t p_units,
                            const NCPA::arrays::ndvector<0, double>& d,
                            const units_ptr_t d_units,
                            const units_ptr_t units_out
                            = NCPA_ATMOS_PD2C_C_UNITS ) {
            return pd2c( NCPA::units::WithUnits<double>(
                             static_cast<double>( p ), p_units ),
                         NCPA::units::WithUnits<double>(
                             static_cast<double>( d ), d_units ),
                         units_out )
                .get();
        }

        inline std::vector<double> pd2c(
            const NCPA::arrays::ndvector<1, double>& p,
            const units_ptr_t p_units,
            const NCPA::arrays::ndvector<1, double>& d,
            const units_ptr_t d_units,
            const units_ptr_t units_out = NCPA_ATMOS_PD2C_C_UNITS ) {
            std::vector<double> c( p.size() );
            for (size_t i = 0; i < p.size(); ++i) {
                c[ i ]
                    = pd2c( NCPA::units::WithUnits<double>( p[ i ], p_units ),
                            NCPA::units::WithUnits<double>( d[ i ], d_units ),
                            units_out )
                          .get();
            }
            return c;
        }

        template<size_t N>
        inline NCPA::arrays::ndvector<N, double> pd2c(
            const NCPA::arrays::ndvector<N, double>& p,
            const units_ptr_t p_units,
            const NCPA::arrays::ndvector<N, double>& d,
            const units_ptr_t d_units,
            const units_ptr_t units_out = NCPA_ATMOS_PD2C_C_UNITS ) {
            NCPA::arrays::ndvector<N, double> c = p;
            for (size_t i = 0; i < p.size(); ++i) {
                c[ i ] = pd2c( NCPA::arrays::ndvector<N - 1, double>( p[ i ] ),
                               p_units,
                               NCPA::arrays::ndvector<N - 1, double>( d[ i ] ),
                               d_units, units_out );
            }
            return c;
        }

        template<typename T = double>
        inline NCPA::units::Vector3DWithUnits<T> pd2c(
            const NCPA::units::Vector3DWithUnits<T>& p,
            const NCPA::units::Vector3DWithUnits<T>& d,
            const units_ptr_t units_out = NCPA_ATMOS_PD2C_C_UNITS ) {
            return NCPA::units::Vector3DWithUnits<T>(
                pd2c( static_cast<const NCPA::arrays::ndvector<3, T>&>( p ),
                      p.get_units(),
                      static_cast<const NCPA::arrays::ndvector<3, T>&>( d ),
                      d.get_units(), units_out ),
                units_out );
        }

        // U & V winds to wind speed
        inline scalar_u_t uv2ws( const scalar_u_t& u, const scalar_u_t& v,
                                 const units_ptr_t units_out = nullptr ) {
            auto r = uv2ws(
                NCPA::units::WithUnits<double>( u.get(), u.get_units() ),
                NCPA::units::WithUnits<double>( v.get(), v.get_units() ),
                units_out );
            return scalar_u_t( r.get(), r.get_units() );
        }

        inline scalar_u_t uv2ws( double u, const std::string& u_units,
                                 double v, const std::string& v_units,
                                 const std::string& units_out = "" ) {
            units_ptr_t uout
                = ( units_out.empty()
                        ? nullptr
                        : NCPA::units::Units::from_string( units_out ) );
            return uv2ws( scalar_u_t( u, u_units ), scalar_u_t( v, v_units ),
                          uout );
        }

        inline vector_u_t uv2ws( const vector_u_t& u, const vector_u_t& v,
                                 const units_ptr_t units_out = nullptr ) {
            const units_ptr_t uout
                = ( units_out == nullptr ? u.get_units() : units_out );
            vector_u_t ws( u.size(), uout );
            for (size_t i = 0; i < u.size(); i++) {
                ws.set( i,
                        uv2ws( u.get_scalar( i ), v.get_scalar( i ), uout ) );
            }
            return ws;
        }

        inline vector_u_t uv2ws( const std::vector<double>& u,
                                 const std::string& u_units,
                                 const std::vector<double>& v,
                                 const std::string& v_units,
                                 const std::string& units_out = "" ) {
            units_ptr_t uout
                = ( units_out.empty()
                        ? nullptr
                        : NCPA::units::Units::from_string( units_out ) );
            return uv2ws( vector_u_t( u, u_units ), vector_u_t( v, v_units ),
                          uout );
        }

        inline double uv2ws( const NCPA::arrays::ndvector<0, double>& u,
                             const units_ptr_t u_units,
                             const NCPA::arrays::ndvector<0, double>& v,
                             const units_ptr_t v_units,
                             const units_ptr_t units_out = nullptr ) {
            return uv2ws( NCPA::units::WithUnits<double>(
                              static_cast<double>( u ), u_units ),
                          NCPA::units::WithUnits<double>(
                              static_cast<double>( v ), v_units ),
                          units_out )
                .get();
        }

        inline std::vector<double> uv2ws(
            const NCPA::arrays::ndvector<1, double>& u,
            const units_ptr_t u_units,
            const NCPA::arrays::ndvector<1, double>& v,
            const units_ptr_t v_units,
            const units_ptr_t units_out = nullptr ) {
            std::vector<double> ws( u.size() );
            for (size_t i = 0; i < u.size(); ++i) {
                ws[ i ]
                    = uv2ws( NCPA::units::WithUnits<double>( u[ i ], u_units ),
                             NCPA::units::WithUnits<double>( v[ i ], v_units ),
                             units_out )
                          .get();
            }
            return ws;
        }

        template<size_t N>
        inline NCPA::arrays::ndvector<N, double> uv2ws(
            const NCPA::arrays::ndvector<N, double>& u,
            const units_ptr_t u_units,
            const NCPA::arrays::ndvector<N, double>& v,
            const units_ptr_t v_units,
            const units_ptr_t units_out = nullptr ) {
            NCPA::arrays::ndvector<N, double> ws = u;
            for (size_t i = 0; i < u.size(); ++i) {
                ws[ i ] = uv2ws(
                    NCPA::arrays::ndvector<N - 1, double>( u[ i ] ), u_units,
                    NCPA::arrays::ndvector<N - 1, double>( v[ i ] ), v_units,
                    units_out );
            }
            return ws;
        }

        // U & V winds to wind direction
        inline scalar_u_t uv2wd( const scalar_u_t& u, const scalar_u_t& v,
                                 const units_ptr_t units_out
                                 = NCPA_ATMOS_UV2WD_WD_UNITS ) {
            auto r = uv2wd(
                NCPA::units::WithUnits<double>( u.get(), u.get_units() ),
                NCPA::units::WithUnits<double>( v.get(), v.get_units() ),
                units_out );
            return scalar_u_t( r.get(), r.get_units() );
        }

        inline scalar_u_t uv2wd( double u, const std::string& u_units,
                                 double v, const std::string& v_units,
                                 const std::string& units_out
                                 = NCPA_ATMOS_UV2WD_WD_UNITS_STR ) {
            return uv2wd( scalar_u_t( u, u_units ), scalar_u_t( v, v_units ),
                          NCPA::units::Units::from_string( units_out ) );
        }

        inline vector_u_t uv2wd( const vector_u_t& u, const vector_u_t& v,
                                 const units_ptr_t units_out
                                 = NCPA_ATMOS_UV2WD_WD_UNITS ) {
            vector_u_t wd( u.size(), units_out );
            for (size_t i = 0; i < u.size(); i++) {
                wd.set( i, uv2wd( u.get_scalar( i ), v.get_scalar( i ),
                                  units_out ) );
            }
            return wd;
        }

        inline vector_u_t uv2wd( const std::vector<double>& u,
                                 const std::string& u_units,
                                 const std::vector<double>& v,
                                 const std::string& v_units,
                                 const std::string& units_out
                                 = NCPA_ATMOS_UV2WD_WD_UNITS_STR ) {
            return uv2wd( vector_u_t( u, u_units ), vector_u_t( v, v_units ),
                          NCPA::units::Units::from_string( units_out ) );
        }

        inline std::vector<double> uv2wd(
            const NCPA::arrays::ndvector<1, double>& u,
            const units_ptr_t u_units,
            const NCPA::arrays::ndvector<1, double>& v,
            const units_ptr_t v_units,
            const units_ptr_t units_out = NCPA_ATMOS_UV2WD_WD_UNITS ) {
            std::vector<double> wd( u.size() );
            for (size_t i = 0; i < u.size(); ++i) {
                wd[ i ]
                    = uv2wd( NCPA::units::WithUnits<double>( u[ i ], u_units ),
                             NCPA::units::WithUnits<double>( v[ i ], v_units ),
                             units_out )
                          .get();
            }
            return wd;
        }

        inline double uv2wd( const NCPA::arrays::ndvector<0, double>& u,
                             const units_ptr_t u_units,
                             const NCPA::arrays::ndvector<0, double>& v,
                             const units_ptr_t v_units,
                             const units_ptr_t units_out
                             = NCPA_ATMOS_UV2WD_WD_UNITS ) {
            return uv2wd( NCPA::units::WithUnits<double>(
                              static_cast<double>( u ), u_units ),
                          NCPA::units::WithUnits<double>(
                              static_cast<double>( v ), v_units ),
                          units_out )
                .get();
        }

        template<size_t N>
        inline NCPA::arrays::ndvector<N, double> uv2wd(
            const NCPA::arrays::ndvector<N, double>& u,
            const units_ptr_t u_units,
            const NCPA::arrays::ndvector<N, double>& v,
            const units_ptr_t v_units,
            const units_ptr_t units_out = NCPA_ATMOS_UV2WD_WD_UNITS ) {
            NCPA::arrays::ndvector<N, double> wd = u;
            for (size_t i = 0; i < u.size(); ++i) {
                wd[ i ] = uv2wd(
                    NCPA::arrays::ndvector<N - 1, double>( u[ i ] ), u_units,
                    NCPA::arrays::ndvector<N - 1, double>( v[ i ] ), v_units,
                    units_out );
            }
            return wd;
        }

        // wind speed and direction to wind component along an azimuth
        inline scalar_u_t w2wc( const scalar_u_t& ws, const scalar_u_t& wd,
                                double az,
                                const units_ptr_t units_out = nullptr ) {
            auto r = w2wc(
                NCPA::units::WithUnits<double>( ws.get(), ws.get_units() ),
                NCPA::units::WithUnits<double>( wd.get(), wd.get_units() ), az,
                units_out );
            return scalar_u_t( r.get(), r.get_units() );
        }

        inline scalar_u_t w2wc( double ws, const std::string& ws_units,
                                double wd, const std::string& wd_units,
                                double az,
                                const std::string& units_out = "" ) {
            return w2wc(
                scalar_u_t( ws, ws_units ), scalar_u_t( wd, wd_units ), az,
                ( units_out.empty()
                      ? nullptr
                      : NCPA::units::Units::from_string( units_out ) ) );
        }

        inline vector_u_t w2wc( const vector_u_t& ws, const vector_u_t& wd,
                                double az,
                                const units_ptr_t units_out = nullptr ) {
            const units_ptr_t uout
                = ( units_out == nullptr ? ws.get_units() : units_out );
            vector_u_t wc( ws.size(), uout );
            for (size_t i = 0; i < ws.size(); i++) {
                wc.set( i, w2wc( ws.get_scalar( i ), wd.get_scalar( i ), az,
                                 uout ) );
            }
            return wc;
        }

        inline vector_u_t w2wc( const std::vector<double>& ws,
                                const std::string& ws_units,
                                const std::vector<double>& wd,
                                const std::string& wd_units, double az,
                                const std::string& units_out = "" ) {
            return w2wc(
                vector_u_t( ws, ws_units ), vector_u_t( wd, wd_units ), az,
                ( units_out.empty()
                      ? nullptr
                      : NCPA::units::Units::from_string( units_out ) ) );
        }

        inline std::vector<double> w2wc(
            const NCPA::arrays::ndvector<1, double>& u,
            const units_ptr_t u_units,
            const NCPA::arrays::ndvector<1, double>& v,
            const units_ptr_t v_units, double az,
            const units_ptr_t units_out = nullptr ) {
            std::vector<double> wc( u.size() );
            for (size_t i = 0; i < u.size(); ++i) {
                wc[ i ]
                    = w2wc( NCPA::units::WithUnits<double>( u[ i ], u_units ),
                            NCPA::units::WithUnits<double>( v[ i ], v_units ),
                            az, units_out )
                          .get();
            }
            return wc;
        }

        inline double w2wc( const NCPA::arrays::ndvector<0, double>& u,
                            const units_ptr_t u_units,
                            const NCPA::arrays::ndvector<0, double>& v,
                            const units_ptr_t v_units, double az,
                            const units_ptr_t units_out = nullptr ) {
            return w2wc( NCPA::units::WithUnits<double>(
                             static_cast<double>( u ), u_units ),
                         NCPA::units::WithUnits<double>(
                             static_cast<double>( v ), v_units ),
                         az, units_out )
                .get();
        }

        template<size_t N>
        inline NCPA::arrays::ndvector<N, double> w2wc(
            const NCPA::arrays::ndvector<N, double>& u,
            const units_ptr_t u_units,
            const NCPA::arrays::ndvector<N, double>& v,
            const units_ptr_t v_units, double az,
            const units_ptr_t units_out = nullptr ) {
            NCPA::arrays::ndvector<N, double> wc = u;
            for (size_t i = 0; i < u.size(); ++i) {
                wc[ i ] = w2wc(
                    NCPA::arrays::ndvector<N - 1, double>( u[ i ] ), u_units,
                    NCPA::arrays::ndvector<N - 1, double>( v[ i ] ), v_units,
                    az, units_out );
            }
            return wc;
        }

        // attenuation from altitude, temperature, pressure, density and freq
        inline scalar_u_t attenuation_sutherland_bass(
            const scalar_u_t& zs, const scalar_u_t& ts, const scalar_u_t& ps,
            const scalar_u_t& ds, double freq,
            const units_ptr_t units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS ) {
            auto r = attenuation_sutherland_bass(
                NCPA::units::WithUnits<double>( zs.get(), zs.get_units() ),
                NCPA::units::WithUnits<double>( ts.get(), ts.get_units() ),
                NCPA::units::WithUnits<double>( ps.get(), ps.get_units() ),
                NCPA::units::WithUnits<double>( ds.get(), ds.get_units() ),
                freq, units_out );
            return scalar_u_t( r.get(), r.get_units() );
        }

        inline scalar_u_t attenuation_sutherland_bass(
            double z, const std::string& z_units, double t,
            const std::string& t_units, double p, const std::string& p_units,
            double d, const std::string& d_units, double freq,
            const std::string& units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS_STR ) {
            return attenuation_sutherland_bass(
                scalar_u_t( z, z_units ), scalar_u_t( t, t_units ),
                scalar_u_t( p, p_units ), scalar_u_t( d, d_units ), freq,
                NCPA::units::Units::from_string( units_out ) );
        }

        inline vector_u_t attenuation_sutherland_bass(
            const vector_u_t& zs, const vector_u_t& ts, const vector_u_t& ps,
            const vector_u_t& ds, double freq,
            const units_ptr_t units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS ) {
            vector_u_t alpha( zs.size(), units_out );
            for (size_t i = 0; i < zs.size(); i++) {
                alpha.set( i, attenuation_sutherland_bass(
                                  zs.get_scalar( i ), ts.get_scalar( i ),
                                  ps.get_scalar( i ), ds.get_scalar( i ), freq,
                                  units_out ) );
            }
            return alpha;
        }

        inline vector_u_t attenuation_sutherland_bass(
            const std::vector<double>& z, const std::string& z_units,
            const std::vector<double>& t, const std::string& t_units,
            const std::vector<double>& p, const std::string& p_units,
            const std::vector<double>& d, const std::string& d_units,
            double freq,
            const std::string& units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS_STR ) {
            return attenuation_sutherland_bass(
                vector_u_t( z, z_units ), vector_u_t( t, t_units ),
                vector_u_t( p, p_units ), vector_u_t( d, d_units ), freq,
                NCPA::units::Units::from_string( units_out ) );
        }

        inline std::vector<double> attenuation_sutherland_bass(
            const NCPA::arrays::ndvector<1, double>& z,
            const units_ptr_t z_units,
            const NCPA::arrays::ndvector<1, double>& t,
            const units_ptr_t t_units,
            const NCPA::arrays::ndvector<1, double>& p,
            const units_ptr_t p_units,
            const NCPA::arrays::ndvector<1, double>& d,
            const units_ptr_t d_units, double freq,
            const units_ptr_t units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS ) {
            std::vector<double> alpha( z.size() );
            for (size_t i = 0; i < z.size(); ++i) {
                alpha[ i ]
                    = attenuation_sutherland_bass(
                          NCPA::units::WithUnits<double>( z[ i ], z_units ),
                          NCPA::units::WithUnits<double>( t[ i ], t_units ),
                          NCPA::units::WithUnits<double>( p[ i ], p_units ),
                          NCPA::units::WithUnits<double>( d[ i ], d_units ),
                          freq, units_out )
                          .get();
            }
            return alpha;
        }

        inline double attenuation_sutherland_bass(
            const NCPA::arrays::ndvector<0, double>& z,
            const units_ptr_t z_units,
            const NCPA::arrays::ndvector<0, double>& t,
            const units_ptr_t t_units,
            const NCPA::arrays::ndvector<0, double>& p,
            const units_ptr_t p_units,
            const NCPA::arrays::ndvector<0, double>& d,
            const units_ptr_t d_units, double freq,
            const units_ptr_t units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS ) {
            return attenuation_sutherland_bass(
                       NCPA::units::WithUnits<double>(
                           static_cast<double>( z ), z_units ),
                       NCPA::units::WithUnits<double>(
                           static_cast<double>( t ), t_units ),
                       NCPA::units::WithUnits<double>(
                           static_cast<double>( p ), p_units ),
                       NCPA::units::WithUnits<double>(
                           static_cast<double>( d ), d_units ),
                       freq, units_out )
                .get();
        }

        template<size_t N>
        inline NCPA::arrays::ndvector<N, double> attenuation_sutherland_bass(
            const NCPA::arrays::ndvector<N, double>& z,
            const units_ptr_t z_units,
            const NCPA::arrays::ndvector<N, double>& t,
            const units_ptr_t t_units,
            const NCPA::arrays::ndvector<N, double>& p,
            const units_ptr_t p_units,
            const NCPA::arrays::ndvector<N, double>& d,
            const units_ptr_t d_units, double freq,
            const units_ptr_t units_out
            = NCPA_ATMOS_SUTHERLAND_BASS_ATTENUATION_ALPHA_UNITS ) {
            NCPA::arrays::ndvector<N, double> alpha = z;
            for (size_t i = 0; i < z.size(); ++i) {
                alpha[ i ] = attenuation_sutherland_bass(
                    NCPA::arrays::ndvector<N - 1, double>( z[ i ] ), z_units,
                    NCPA::arrays::ndvector<N - 1, double>( t[ i ] ), t_units,
                    NCPA::arrays::ndvector<N - 1, double>( p[ i ] ), p_units,
                    NCPA::arrays::ndvector<N - 1, double>( d[ i ] ), d_units,
                    freq, units_out );
            }
            return alpha;
        }

#if defined( __clang__ ) || defined( __GNUC__ )
#  pragma GCC diagnostic pop
#endif

    }  // namespace atmos
}  // namespace NCPA

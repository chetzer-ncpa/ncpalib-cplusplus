/**
 * @file NCPA/math.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief General-purpose mathematical utilities, grid/search helpers, and complex polynomial root finding.
 *
 * Provides numeric comparison helpers (@ref NCPA::math::equals, @ref NCPA::math::within),
 * coordinate and angle conversions, complex-number parsing and real/complex array
 * conversions, waveform generators, uniform random number helpers, polynomial evaluation,
 * linear/logarithmic spacing, trapezoidal integration, grid search utilities, and the
 * @ref NCPA::math::ComplexRootFinder class.
 *
 * @code{.cpp}
 * #include "NCPA/math.hpp"
 * #include <complex>
 * #include <vector>
 *
 * auto x = NCPA::math::linspace( 0.0, 1.0, 101 );
 * auto y = NCPA::math::sinewave( 101, 5.0, 100.0 );
 * double area = NCPA::math::trapz( x.size(), x.data(), y.data() );
 *
 * NCPA::math::ComplexRootFinder finder;
 * // Roots of z^2 + 1 = 0
 * auto roots = finder.find( std::vector<double> { 1.0, 0.0, 1.0 } );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/constants.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cctype>
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstddef>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace NCPA {
    /**
     * @namespace NCPA::math
     * @brief General mathematical utilities, numeric comparisons, sequence generators, and root finding.
     */
    namespace math {

        using NCPA::constants::i_v;
        using NCPA::constants::is_zero;
        using NCPA::constants::one;
        using NCPA::constants::pi_v;
        using NCPA::constants::zero;
        using NCPA::types::always_false_v;

        [[deprecated( "Use NCPA::constants::pi_v<double>" )]]
        inline constexpr double PI = pi_v<double>;

        /**
         * @brief Coordinate axis identifier for Cartesian and spherical/cylindrical systems.
         */
        enum class axis_t {
            X,      ///< Cartesian X axis.
            Y,      ///< Cartesian Y axis.
            Z,      ///< Cartesian or cylindrical Z axis.
            R,      ///< Radial R coordinate.
            THETA,  ///< Polar/azimuthal angle theta.
            PHI     ///< Azimuthal/elevation angle phi.
        };

        /**
         * @brief Returns the static lookup map from lowercase axis name strings to @ref axis_t values.
         * @return Const reference to the axis name map.
         */
        inline const std::unordered_map<std::string, axis_t>& _axis_map() {
            static const std::unordered_map<std::string, axis_t> map {
                {     "x",     axis_t::X },
                {     "y",     axis_t::Y },
                {     "z",     axis_t::Z },
                {     "r",     axis_t::R },
                { "theta", axis_t::THETA },
                {   "phi",   axis_t::PHI }
            };

            return map;
        }

        namespace details {
            inline std::mt19937& rng() {
                thread_local std::mt19937 generator { std::random_device {}() };
                return generator;
            }

            inline void skip_ws( std::string_view& sv ) {
                while (!sv.empty()
                       && std::isspace(
                           static_cast<unsigned char>( sv.front() ) )) {
                    sv.remove_prefix( 1 );
                }
            }

            inline bool consume( std::string_view& sv, char ch ) {
                skip_ws( sv );

                if (!sv.empty() && sv.front() == ch) {
                    sv.remove_prefix( 1 );
                    return true;
                }

                return false;
            }

            inline bool is_imag_char( char c ) {
                return c == 'i' || c == 'I' || c == 'j' || c == 'J';
            }

            inline double parse_double( std::string_view& sv ) {
                skip_ws( sv );

                std::string tmp( sv );

                size_t n     = 0;
                double value = std::stod( tmp, &n );

                sv.remove_prefix( n );

                return value;
            }

            inline std::optional<double> parse_imag_term(
                std::string_view& sv ) {
                skip_ws( sv );

                // Leading form: i, j, +i, -i, i2.4, -i2.4, j2.4, -j2.4
                {
                    auto tmp    = sv;
                    double sign = 1.0;
                    if (!tmp.empty()
                        && ( tmp.front() == '+' || tmp.front() == '-' )) {
                        if (tmp.front() == '-') {
                            sign = -1.0;
                        }
                        tmp.remove_prefix( 1 );
                    }

                    if (!tmp.empty() && is_imag_char( tmp.front() )) {
                        tmp.remove_prefix( 1 );
                        sv = tmp;

                        if (!sv.empty()
                            && ( std::isdigit(
                                     static_cast<unsigned char>( sv.front() ) )
                                 || sv.front() == '.' )) {
                            auto num_tmp = sv;
                            try {
                                double coeff = parse_double( num_tmp );
                                sv           = num_tmp;
                                return sign * coeff;
                            } catch (...) {
                                return sign;
                            }
                        }
                        return sign;
                    }
                }

                // Trailing form: 2.4i, -2.4i, 2.4j
                auto tmp = sv;

                try {
                    double coeff = parse_double( tmp );

                    skip_ws( tmp );

                    if (!tmp.empty() && is_imag_char( tmp.front() )) {
                        tmp.remove_prefix( 1 );
                        sv = tmp;
                        return coeff;
                    }
                } catch (...) {}

                return std::nullopt;
            }
        }  // namespace details

        /**
         * @brief Parses a complex number from the prefix of a mutable string, consuming the parsed characters.
         *
         * Supports @c (real,imag), single real or imaginary terms (e.g., @c "3.5", @c "-2i", @c "j4"),
         * and two-term expressions (e.g., @c "1.5-2.4i", @c "3j+1"). Any parsed characters are
         * erased from the front of @p input.
         *
         * @tparam T Floating-point scalar type for the real and imaginary components.
         * @param input Mutable input string from which the complex number is parsed and consumed.
         * @return Parsed @c std::complex<T> value.
         * @throws std::invalid_argument if the string cannot be parsed as a valid complex number.
         * @throws std::out_of_range if a numeric component overflows @c double.
         */
        template<typename T>
        std::complex<T> parse_complex( std::string& input ) {
            std::string_view sv( input );

            details::skip_ws( sv );

            //
            // (real,imag) format
            //
            if (details::consume( sv, '(' )) {
                double real = details::parse_double( sv );

                if (!details::consume( sv, ',' ))
                    throw std::invalid_argument( "expected ','" );

                double imag = details::parse_double( sv );

                if (!details::consume( sv, ')' ))
                    throw std::invalid_argument( "expected ')'" );

                input.erase( 0, input.size() - sv.size() );

                return { static_cast<T>(real), static_cast<T>(imag) };
            }

            bool first_is_imag = false;
            double first_value = 0.0;

            if (auto imag = details::parse_imag_term( sv )) {
                first_is_imag = true;
                first_value   = *imag;
            } else {
                first_value = details::parse_double( sv );
            }

            details::skip_ws( sv );

            //
            // single term
            //
            if (sv.empty() || ( sv.front() != '+' && sv.front() != '-' )) {
                input.erase( 0, input.size() - sv.size() );

                return first_is_imag
                         ? std::complex<T>( 0.0, static_cast<T>(first_value) )
                         : std::complex<T>( static_cast<T>(first_value), 0.0 );
            }

            char op = sv.front();
            sv.remove_prefix( 1 );

            bool second_is_imag = false;
            double second_value = 0.0;

            if (auto imag = details::parse_imag_term( sv )) {
                second_is_imag = true;
                second_value   = *imag;
            } else {
                second_value = details::parse_double( sv );
            }

            if (op == '-') second_value = -second_value;

            double real = 0.0;
            double imag = 0.0;

            if (first_is_imag)
                imag += first_value;
            else
                real += first_value;

            if (second_is_imag)
                imag += second_value;
            else
                real += second_value;

            input.erase( 0, input.size() - sv.size() );

            return { static_cast<T>(real), static_cast<T>(imag) };
        }

        /**
         * @brief Parses a complex number from a const string without modifying the caller's string.
         * @tparam T Floating-point scalar type for the real and imaginary components.
         * @param input Input string representing a complex number.
         * @return Parsed @c std::complex<T> value.
         * @throws std::invalid_argument if the string cannot be parsed as a valid complex number.
         * @throws std::out_of_range if a numeric component overflows @c double.
         */
        template<typename T>
        std::complex<T> parse_complex( const std::string& input ) {
            std::string in = input;
            return parse_complex<T>( in );
        }

        /**
         * @brief Converts a case-insensitive axis name string to its corresponding @ref axis_t enumerator.
         * @param ax Axis name string (e.g., @c "x", @c "Y", @c "theta", @c "PHI").
         * @return Corresponding @ref axis_t enumerator.
         * @throws std::out_of_range if @p ax is not a recognized axis name.
         */
        inline axis_t axis( std::string_view ax ) {
            std::string a( ax.size(), '\0' );

            std::transform( ax.begin(), ax.end(), a.begin(),
                            []( unsigned char c ) {
                                return static_cast<char>( std::tolower( c ) );
                            } );
            return _axis_map().at( a );
        }

        /**
         * @brief Generates a discrete sine wave.
         *
         * Computes \f$y[i] = A \sin(2 \pi f i / f_s + \phi)\f$ for \f$i = 0, \dots, N-1\f$.
         *
         * @param N Number of samples to generate.
         * @param freq Signal frequency in Hz.
         * @param samprate Sampling rate in Hz.
         * @param amplitude Peak amplitude (defaults to 1.0).
         * @param phase Initial phase offset in radians (defaults to 0.0).
         * @return Vector of @p N sine wave samples.
         */
        inline std::vector<double> sinewave( size_t N, double freq,
                                             double samprate,
                                             double amplitude = 1.0,
                                             double phase     = 0.0 ) {
            std::vector<double> wave( N );
            const double omega = 2.0 * pi_v<double> * freq / samprate;
            for (size_t i = 0; i < N; ++i) {
                wave[ i ] = amplitude
                          * std::sin( omega * static_cast<double>( i )
                                      + phase );
            }
            return wave;
        }

        /**
         * @brief Generates a discrete cosine wave.
         *
         * Computes \f$y[i] = A \cos(2 \pi f i / f_s + \phi)\f$ for \f$i = 0, \dots, N-1\f$.
         *
         * @param N Number of samples to generate.
         * @param freq Signal frequency in Hz.
         * @param samprate Sampling rate in Hz.
         * @param amplitude Peak amplitude (defaults to 1.0).
         * @param phase Initial phase offset in radians (defaults to 0.0).
         * @return Vector of @p N cosine wave samples.
         */
        inline std::vector<double> cosinewave( size_t N, double freq,
                                               double samprate,
                                               double amplitude = 1.0,
                                               double phase     = 0.0 ) {
            std::vector<double> wave( N );
            const double omega = 2.0 * pi_v<double> * freq / samprate;
            for (size_t i = 0; i < N; ++i) {
                wave[ i ] = amplitude
                          * std::cos( omega * static_cast<double>( i )
                                      + phase );
            }
            return wave;
        }

        /**
         * @brief Estimates the number of fractional decimal places in a floating-point value.
         * @param d Input floating-point value.
         * @param maxplaces Maximum number of decimal places to test (defaults to 12).
         * @return Number of decimal places in [0, @p maxplaces], or 0 if @p d is non-finite or @p maxplaces <= 0.
         */
        inline int decimal_places( double d, int maxplaces = 12 ) {
            if (maxplaces <= 0 || !std::isfinite( d )) {
                return 0;
            }
            double tol = std::pow( 10.0, -static_cast<double>( maxplaces ) );
            int power  = 0;
            double diff;
            do {
                double factor = std::pow( 10.0, static_cast<double>( power ) );
                diff = std::abs( d * factor - std::round( d * factor ) );
            } while (power++ <= maxplaces && diff >= tol);
            return power - 1;
        }

        /**
         * @brief Estimates the number of significant figures in a floating-point value.
         * @param d Input floating-point value.
         * @param maxfigs Maximum number of significant figures to test (defaults to 12).
         * @return Estimated significant figure count, or 0 if @p d is zero, non-finite, or @p maxfigs <= 0.
         */
        inline int sigfigs( double d, int maxfigs = 12 ) {
            if (d == 0.0 || !std::isfinite( d ) || maxfigs <= 0) {
                return 0;
            }
            double start = std::log10( std::abs( d ) );
            return decimal_places(
                std::abs( d ) * std::pow( 10.0, -std::ceil( start ) ),
                maxfigs );
        }

        /**
         * @brief Compares two arithmetic or complex values for equality within @p n ULPs.
         *
         * Uses exact equality for exact (integral) types, component-wise ULP comparison
         * for @c std::complex types, and scaled machine-epsilon comparison for
         * floating-point types.
         *
         * @tparam T Arithmetic or @c std::complex numeric type.
         * @param x First value to compare.
         * @param y Second value to compare.
         * @param n Number of units in the last place (ULPs) of tolerance (defaults to 1).
         * @return @c true if @p x and @p y are equal within @p n ULPs, @c false otherwise.
         */
        template<typename T,
                 typename = std::enable_if_t<std::is_arithmetic_v<T>
                                             || NCPA::types::is_complex_v<T>>>
        bool equals( T x, T y, size_t n = 1 ) {
            if constexpr (NCPA::types::is_complex_v<T>) {
                return equals( x.real(), y.real(), n )
                    && equals( x.imag(), y.imag(), n );
            } else if constexpr (std::numeric_limits<T>::is_exact) {
                (void)n;
                return x == y;
            } else {
                const T m = std::min( std::abs( x ), std::abs( y ) );

                const int exp = m < std::numeric_limits<T>::min()
                                  ? std::numeric_limits<T>::min_exponent - 1
                                  : std::ilogb( m );

                return std::abs( x - y )
                    <= static_cast<T>( n )
                           * std::ldexp( std::numeric_limits<T>::epsilon(),
                                         exp );
            }
        }

        /**
         * @brief Checks whether an integral value is even.
         * @tparam T Integral type.
         * @param x Integer value to test.
         * @return @c true if @p x is even, @c false otherwise.
         */
        template<typename T,
                 typename = std::enable_if_t<std::is_integral_v<T>>>
        constexpr bool is_even( T x ) noexcept {
            return ( ( x & 1 ) == 0 );
        }

        /**
         * @brief Checks whether an integral value is odd.
         * @tparam T Integral type.
         * @param x Integer value to test.
         * @return @c true if @p x is odd, @c false otherwise.
         */
        template<typename T,
                 typename = std::enable_if_t<std::is_integral_v<T>>>
        constexpr bool is_odd( T x ) noexcept {
            return !is_even( x );
        }

        /**
         * @brief Checks whether integer @p x is evenly divisible by integer @p y.
         * @tparam T Integral type.
         * @param x Dividend.
         * @param y Non-zero divisor.
         * @return @c true if @c x % y == 0, @c false otherwise.
         */
        template<typename T,
                 typename = std::enable_if_t<std::is_integral_v<T>>>
        constexpr bool is_divisible( T x, T y ) noexcept {
            return ( x % y == 0 );
        }

        /**
         * @brief Returns -1, 0, or 1 depending on the sign of the argument.
         * @tparam T Ordered numeric type.
         * @param n The value to test for sign.
         * @return -1 if @p n < 0, 1 if @p n > 0, and 0 otherwise.
         */
        template<typename T>
        constexpr int sign( T n ) noexcept {
            if (n > T { 0 }) {
                return 1;
            } else if (n < T { 0 }) {
                return -1;
            } else {
                return 0;
            }
        }

        /**
         * @brief Computes the square of a value using multiplication instead of exponentiation.
         * @tparam T Multiplicable numeric type.
         * @param n Value to square.
         * @return @c n * n.
         */
        template<typename T>
        constexpr T square( T n ) noexcept {
            return n * n;
        }

        /**
         * @brief Checks whether two floating-point or complex values are within an absolute tolerance.
         *
         * For complex values, both real and imaginary differences must independently
         * be less than or equal to @c |tol|.
         *
         * @tparam T Floating-point or @c std::complex value type.
         * @tparam U Arithmetic tolerance type.
         * @param val1 First value to compare.
         * @param val2 Second value to compare.
         * @param tol Absolute tolerance (its magnitude is used if signed).
         * @return @c true if @p val1 and @p val2 are within @p tol, @c false otherwise.
         */
        template<typename T, typename U>
        bool within( const T& val1, const T& val2, const U& tol ) {
            const auto tol_abs = [ & ]() {
                if constexpr (std::is_unsigned_v<U>) {
                    return tol;
                } else {
                    return std::abs( tol );
                }
            }();
            if constexpr (std::is_floating_point_v<T>) {
                return ( std::abs( val1 - val2 ) <= tol_abs );
            } else if constexpr (NCPA::types::is_complex_v<T>) {
                return ( std::abs( val1.real() - val2.real() ) <= tol_abs
                         && std::abs( val1.imag() - val2.imag() ) <= tol_abs );
            } else {
                static_assert( always_false_v<T>,
                               "within<T,U>() requires a floating-point or "
                               "complex type" );
            }
        }

        /**
         * @brief Finds the bracketing indices in a sorted array for a target value.
         *
         * Locates adjacent indices @p bottom and @p top in the ascending array @p z
         * such that @c z[bottom] <= val <= z[top] when @p val lies within the array bounds.
         *
         * @tparam T Ordered element type.
         * @param z Pointer to a sorted (ascending) array of values.
         * @param NZ Number of elements in @p z.
         * @param val Target value to bracket.
         * @param bottom Output lower bracketing index (0 if below range, @p NZ if above range).
         * @param top Output upper bracketing index (0 if below range, @p NZ if above range).
         * @return @c true if @p val falls within @c [z[0], z[NZ-1]], @c false otherwise.
         */
        template<typename T>
        bool find_interval_inclusive( const T *z, size_t NZ, T val,
                                      size_t& bottom, size_t& top ) {
            if (NZ == 0) {
                bottom = 0;
                top    = 0;
                return false;
            }
            const T *it = std::lower_bound( z, z + NZ, val );
            size_t diff = static_cast<size_t>( it - z );
            if (diff == 0) {
                bottom = 0;
                if (val < z[ 0 ]) {
                    top = 0;
                    return false;
                } else {
                    top = ( NZ > 1 ? 1 : 0 );
                    return true;
                }
            } else if (diff == NZ) {
                top = NZ;
                if (val > z[ NZ - 1 ]) {
                    bottom = NZ;
                    return false;
                } else {
                    bottom = NZ - 1;
                    return true;
                }
            } else {
                bottom = diff - 1;
                top    = diff;
                return true;
            }
        }

        /**
         * @brief Finds the bracketing indices in a sorted vector for a target value.
         * @tparam T Ordered element type.
         * @param z Sorted (ascending) vector of values.
         * @param val Target value to bracket.
         * @param bottom Output lower bracketing index.
         * @param top Output upper bracketing index.
         * @return @c true if @p val falls within the vector bounds, @c false otherwise.
         */
        template<typename T>
        bool find_interval_inclusive( const std::vector<T>& z, T val,
                                      size_t& bottom, size_t& top ) {
            return find_interval_inclusive( z.data(), z.size(), val, bottom,
                                            top );
        }

        /**
         * @brief Finds the index of the closest array element to a reference value.
         *
         * Minimizes @c |z[i] - zs| via linear scan; works on unsorted arrays.
         *
         * @tparam T Numeric element type.
         * @param z Pointer to the array to search.
         * @param NZ Number of elements in the array.
         * @param zs Reference value to match.
         * @return Index of the array element closest to @p zs.
         * @throws std::invalid_argument if @p NZ is 0.
         */
        template<typename T>
        size_t find_closest_index( const T *z, size_t NZ, T zs ) {
            if (NZ == 0) {
                throw std::invalid_argument(
                    "find_closest_index: empty array" );
            }
            if (NZ == 1) {
                return 0;
            }
            auto abs_diff = []( const T& a, const T& b ) {
                if constexpr (std::is_unsigned_v<T>) {
                    return a > b ? ( a - b ) : ( b - a );
                } else {
                    return std::abs( a - b );
                }
            };
            auto mindiff  = abs_diff( z[ 0 ], zs );
            size_t tmpind = 0;

            for (size_t i = 1; i < NZ; ++i) {
                auto diff = abs_diff( z[ i ], zs );
                if (diff < mindiff) {
                    tmpind  = i;
                    mindiff = diff;
                }
            }

            return tmpind;
        }

        /**
         * @brief Finds the zero-based index of the element closest to @p target in a sorted iterator range.
         *
         * Uses binary search (@c std::lower_bound), requiring the range @c [ibegin, iend)
         * to be sorted in ascending order.
         *
         * @tparam IteratorType Bidirectional or random-access iterator type.
         * @tparam T Target value type.
         * @param ibegin Iterator to the start of the sorted range.
         * @param iend Iterator past the end of the sorted range.
         * @param target Reference value to match.
         * @return Zero-based offset from @p ibegin of the closest element.
         * @throws std::invalid_argument if @p ibegin == @p iend.
         */
        template<typename IteratorType, typename T>
        size_t find_closest_index( IteratorType ibegin, IteratorType iend,
                                   const T& target ) {
            if (ibegin == iend) {
                throw std::invalid_argument(
                    "find_closest_index: empty range" );
            }
            auto it = std::lower_bound( ibegin, iend, target );

            if (it == ibegin) {
                return 0;
            }
            if (it == iend) {
                return static_cast<size_t>( std::distance( ibegin, iend ) - 1 );
            }

            auto prev_it = std::prev( it );
            if (std::abs( *prev_it - target ) <= std::abs( *it - target )) {
                return static_cast<size_t>( std::distance( ibegin, prev_it ) );
            }
            return static_cast<size_t>( std::distance( ibegin, it ) );
        }

        /**
         * @brief Finds the index of the closest vector element to a reference value.
         *
         * Minimizes @c |z[i] - zs| via linear scan; works on unsorted vectors.
         *
         * @tparam T Numeric element type.
         * @param z Vector to search.
         * @param zs Reference value to match.
         * @return Index of the vector element closest to @p zs.
         * @throws std::invalid_argument if @p z is empty.
         */
        template<typename T>
        size_t find_closest_index( const std::vector<T>& z, T zs ) {
            return find_closest_index( z.data(), z.size(), zs );
        }

        /**
         * @brief Converts from Cartesian to polar coordinates.
         * @tparam T Floating-point coordinate type.
         * @param x Cartesian x input coordinate.
         * @param y Cartesian y input coordinate.
         * @param r Output polar radial coordinate.
         * @param theta_rad Output polar angle in radians (set to 0 when @p x == 0 and @p y == 0).
         */
        template<typename T>
        void cart2pol( T x, T y, T& r, T& theta_rad ) {
            r = std::sqrt( x * x + y * y );
            if (x == T { 0 } && y == T { 0 }) {
                theta_rad = T { 0 };
            } else {
                theta_rad = std::atan2( y, x );
            }
        }

        /**
         * @brief Converts from polar to Cartesian coordinates.
         * @tparam T Floating-point coordinate type.
         * @param r Polar radial input coordinate.
         * @param theta_rad Polar angle input coordinate in radians.
         * @param x Output Cartesian x coordinate.
         * @param y Output Cartesian y coordinate.
         */
        template<typename T>
        void pol2cart( T r, T theta_rad, T& x, T& y ) {
            x = r * std::cos( theta_rad );
            y = r * std::sin( theta_rad );
        }

        /**
         * @brief Converts an angle from degrees to radians.
         * @tparam T Floating-point angle type.
         * @param deg_in Input angle in degrees.
         * @return Equivalent angle in radians.
         */
        template<typename T>
        constexpr T deg2rad( T deg_in ) noexcept {
            return deg_in * pi_v<T> / T { 180 };
        }

        /**
         * @brief Converts an angle from radians to degrees.
         * @tparam T Floating-point angle type.
         * @param rad_in Input angle in radians.
         * @return Equivalent angle in degrees.
         */
        template<typename T>
        constexpr T rad2deg( T rad_in ) noexcept {
            return rad_in * T { 180 } / pi_v<T>;
        }

        /**
         * @brief Converts from math angles to geographic azimuth
         * @param deg_in The input value in degrees CCW from the x-axis
         * @returns The same value in degrees CW from north in [0, 360)
         */
        template<typename T>
        [[deprecated( "Use NCPA::geographic::math2az" )]]
        T math2az( T deg_in ) {
            if (!std::isfinite( static_cast<double>( deg_in ) )) {
                return deg_in;
            }
            T deg_out = std::fmod( T { 90 } - deg_in, T { 360 } );
            if (deg_out < T { 0 }) {
                deg_out += T { 360 };
            }
            return deg_out;
        }

        /**
         * @brief Converts from geographic azimuth to math angle
         * @param deg_in The input value in degrees CW from north
         * @returns The same value in degrees CCW from the x-axis in [0, 360)
         */
        template<typename T>
        [[deprecated( "Use NCPA::geographic::az2math" )]]
        T az2math( T deg_in ) {
            if (!std::isfinite( static_cast<double>( deg_in ) )) {
                return deg_in;
            }
            T deg_out = std::fmod( T { 90 } - deg_in, T { 360 } );
            if (deg_out < T { 0 }) {
                deg_out += T { 360 };
            }
            return deg_out;
        }

        /**
         * @brief Returns the maximum value from a container.
         * @tparam T Iterable container type with ordered elements.
         * @param vals Container holding the values to check.
         * @return Maximum value found in @p vals.
         */
        template<typename T>
        auto max( const T& vals ) {
            return *std::max_element( vals.begin(), vals.end() );
        }

        /**
         * @brief Returns the minimum value from a container.
         * @tparam T Iterable container type with ordered elements.
         * @param vals Container holding the values to check.
         * @return Minimum value found in @p vals.
         */
        template<typename T>
        auto min( const T& vals ) {
            return *std::min_element( vals.begin(), vals.end() );
        }

        /**
         * @brief Returns the index of the maximum value in a raw array.
         * @tparam T Ordered element type.
         * @param vals Pointer to the array of values.
         * @param size Number of elements in @p vals (must be >= 1).
         * @return Zero-based index of the maximum value.
         */
        template<typename T>
        size_t index_of_max( const T *vals, size_t size ) {
            T maxval   = vals[ 0 ];
            size_t ind = 0;
            for (size_t i = 1; i < size; ++i) {
                if (vals[ i ] > maxval) {
                    maxval = vals[ i ];
                    ind    = i;
                }
            }
            return ind;
        }

        /**
         * @brief Returns the maximum value in a raw array.
         * @tparam T Ordered element type.
         * @param vals Pointer to the array of values.
         * @param size Number of elements in @p vals (must be >= 1).
         * @return Maximum value found in @p vals.
         */
        template<typename T>
        T max( const T *vals, size_t size ) {
            T maxval = vals[ 0 ];
            for (size_t i = 1; i < size; ++i) {
                maxval = std::max( vals[ i ], maxval );
            }
            return maxval;
        }

        /**
         * @brief Returns the index of the element with the largest magnitude in a vector.
         * @tparam T Numeric or complex element type supporting @c std::abs.
         * @param vals Vector of values to inspect.
         * @return Zero-based index of the element with maximum absolute value.
         */
        template<typename T>
        size_t index_of_max_abs( const std::vector<T>& vals ) {
            return static_cast<size_t>( std::distance(
                vals.begin(),
                std::max_element( vals.begin(), vals.end(),
                                  []( auto const& a, auto const& b ) {
                                      return std::abs( a ) < std::abs( b );
                                  } ) ) );
        }

        /**
         * @brief Returns the index of the maximum value in a vector.
         * @tparam T Ordered element type.
         * @param vals Vector of values to inspect.
         * @return Zero-based index of the maximum value.
         */
        template<typename T>
        size_t index_of_max( const std::vector<T>& vals ) {
            return static_cast<size_t>( std::distance(
                vals.begin(), std::max_element( vals.begin(), vals.end() ) ) );
        }

        /**
         * @brief Returns the minimum value in a raw array.
         * @tparam T Ordered element type.
         * @param vals Pointer to the array of values.
         * @param size Number of elements in @p vals (must be >= 1).
         * @return Minimum value found in @p vals.
         */
        template<typename T>
        T min( const T *vals, size_t size ) {
            T minval = vals[ 0 ];
            for (size_t i = 1; i < size; ++i) {
                minval = std::min( vals[ i ], minval );
            }
            return minval;
        }

        /**
         * @brief Returns the index of the minimum value in a raw array.
         * @tparam T Ordered element type.
         * @param vals Pointer to the array of values.
         * @param size Number of elements in @p vals (must be >= 1).
         * @return Zero-based index of the minimum value.
         */
        template<typename T>
        size_t index_of_min( const T *vals, size_t size ) {
            T minval   = vals[ 0 ];
            size_t ind = 0;
            for (size_t i = 1; i < size; ++i) {
                if (vals[ i ] < minval) {
                    minval = vals[ i ];
                    ind    = i;
                }
            }
            return ind;
        }

        /**
         * @brief Returns the index of the element with the smallest magnitude in a vector.
         * @tparam T Numeric or complex element type supporting @c std::abs.
         * @param vals Vector of values to inspect.
         * @return Zero-based index of the element with minimum absolute value.
         */
        template<typename T>
        size_t index_of_min_abs( const std::vector<T>& vals ) {
            return static_cast<size_t>( std::distance(
                vals.begin(),
                std::min_element( vals.begin(), vals.end(),
                                  []( auto const& a, auto const& b ) {
                                      return std::abs( a ) < std::abs( b );
                                  } ) ) );
        }

        /**
         * @brief Returns the index of the minimum value in a vector.
         * @tparam T Ordered element type.
         * @param vals Vector of values to inspect.
         * @return Zero-based index of the minimum value.
         */
        template<typename T>
        size_t index_of_min( const std::vector<T>& vals ) {
            return static_cast<size_t>( std::distance(
                vals.begin(), std::min_element( vals.begin(), vals.end() ) ) );
        }

        /**
         * @brief Finds the index pair of the closest 2-D grid point to a coordinate pair.
         *
         * Searches the four grid corners bracketing (@p x1, @p x2) in the sorted axes
         * @p _x1 and @p _x2 and returns the Euclidean-nearest corner indices.
         *
         * @tparam T Numeric coordinate type.
         * @param _x1 Sorted first-dimension grid coordinates.
         * @param _x2 Sorted second-dimension grid coordinates.
         * @param x1 First target coordinate.
         * @param x2 Second target coordinate.
         * @return Pair @c {i1, i2} of indices of the closest grid point.
         * @throws std::logic_error if an unexpected internal index is encountered.
         */
        template<typename T>
        std::pair<size_t, size_t> find_closest_point(
            const std::vector<T>& _x1, const std::vector<T>& _x2, T x1,
            T x2 ) {
            size_t minind1, maxind1, minind2, maxind2;
            if (!NCPA::math::find_interval_inclusive( _x1, x1, minind1,
                                                      maxind1 )
                && minind1 > 0) {
                --minind1;
                --maxind1;
            }

            if (!NCPA::math::find_interval_inclusive( _x2, x2, minind2,
                                                      maxind2 )
                && minind2 > 0) {
                --minind2;
                --maxind2;
            }

            const std::array<T, 4> dist2 {
                NCPA::math::square( x1 - _x1[ minind1 ] )
                    + NCPA::math::square( x2 - _x2[ minind2 ] ),
                NCPA::math::square( x1 - _x1[ maxind1 ] )
                    + NCPA::math::square( x2 - _x2[ minind2 ] ),
                NCPA::math::square( x1 - _x1[ minind1 ] )
                    + NCPA::math::square( x2 - _x2[ maxind2 ] ),
                NCPA::math::square( x1 - _x1[ maxind1 ] )
                    + NCPA::math::square( x2 - _x2[ maxind2 ] )
            };
            const size_t best
                = static_cast<size_t>( std::distance(
                      dist2.begin(),
                      std::min_element( dist2.begin(), dist2.end() ) ) );
            switch (best) {
                case 0:
                    return { minind1, minind2 };
                case 1:
                    return { maxind1, minind2 };
                case 2:
                    return { minind1, maxind2 };
                case 3:
                    return { maxind1, maxind2 };
                default:
                    throw std::logic_error(
                        "find_closest_point: unexpected index" );
            }
        }

        /**
         * @brief Converts a real vector to a @c std::complex vector with zero imaginary parts.
         * @tparam T Floating-point element type (defaults to @c double).
         * @param in Real vector to convert.
         * @return Vector of @c std::complex<T> values with zero imaginary parts.
         */
        template<typename T = double,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        std::vector<std::complex<T>> real2complex( const std::vector<T>& in ) {
            std::vector<std::complex<T>> out;
            out.reserve( in.size() );
            for (const auto& val : in) {
                out.emplace_back( val, T { 0 } );
            }
            return out;
        }

        /**
         * @brief Converts a real array to a @c std::complex array with zero imaginary parts.
         * @tparam T Floating-point element type (defaults to @c double).
         * @param n Number of elements in the arrays.
         * @param in Pointer to the real input array.
         * @param out Pointer to the pre-allocated complex output array.
         */
        template<typename T = double,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        void real2complex( size_t n, const T *in, std::complex<T> *out ) {
            for (size_t i = 0; i < n; ++i) {
                out[ i ] = std::complex<T>( in[ i ], T { 0 } );
            }
        }

        /**
         * @brief Combines two real vectors into a @c std::complex vector.
         *
         * If @p real and @p imag have different lengths, the output length is
         * @c std::max(real.size(), imag.size()) and missing entries are zero-filled.
         *
         * @tparam T Floating-point element type (defaults to @c double).
         * @param real Vector of real parts.
         * @param imag Vector of imaginary parts.
         * @return Combined vector of @c std::complex<T> values.
         */
        template<typename T = double,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        std::vector<std::complex<T>> real2complex(
            const std::vector<T>& real, const std::vector<T>& imag ) {
            size_t Nr = real.size();
            size_t Ni = imag.size();
            size_t N  = std::max( Nr, Ni );
            std::vector<std::complex<T>> out( N );
            for (size_t i = 0; i < N; ++i) {
                if (i < Nr) {
                    out[ i ].real( real[ i ] );
                }
                if (i < Ni) {
                    out[ i ].imag( imag[ i ] );
                }
            }
            return out;
        }

        /**
         * @brief Combines two real arrays into a @c std::complex array.
         * @tparam T Floating-point element type (defaults to @c double).
         * @param n Number of elements in the arrays.
         * @param real Pointer to the array of real parts.
         * @param imag Pointer to the array of imaginary parts.
         * @param out Pointer to the pre-allocated complex output array.
         */
        template<typename T = double,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        void real2complex( size_t n, const T *real, const T *imag,
                           std::complex<T> *out ) {
            for (size_t i = 0; i < n; ++i) {
                out[ i ] = std::complex<T>( real[ i ], imag[ i ] );
            }
        }

        /**
         * @brief Splits a @c std::complex vector into separate real and imaginary vectors.
         * @tparam T Floating-point element type (defaults to @c double).
         * @param in Complex vector to decompose.
         * @param real Output vector resized to receive the real parts.
         * @param imag Output vector resized to receive the imaginary parts.
         */
        template<typename T = double,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        void complex2real( const std::vector<std::complex<T>>& in,
                           std::vector<T>& real, std::vector<T>& imag ) {
            real.resize( in.size() );
            imag.resize( in.size() );
            for (size_t i = 0; i < in.size(); ++i) {
                real[ i ] = in[ i ].real();
                imag[ i ] = in[ i ].imag();
            }
        }

        /**
         * @brief Splits a @c std::complex array into separate real and imaginary arrays.
         * @tparam T Floating-point element type (defaults to @c double).
         * @param n Number of elements in the arrays.
         * @param in Pointer to the complex input array.
         * @param real Pointer to the pre-allocated output array for real parts.
         * @param imag Pointer to the pre-allocated output array for imaginary parts.
         */
        template<typename T = double,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        void complex2real( size_t n, const std::complex<T> *in, T *real,
                           T *imag ) {
            for (size_t i = 0; i < n; ++i) {
                real[ i ] = in[ i ].real();
                imag[ i ] = in[ i ].imag();
            }
        }

        /**
         * @brief Generates a vector of @p N uniformly distributed random numbers in a given range.
         *
         * Supports integral, floating-point, and @c std::complex types (for complex types,
         * real and imaginary components are sampled independently).
         *
         * @tparam T Integral, floating-point, or @c std::complex value type.
         * @param N Number of random values to generate.
         * @param minrange Lower bound of the range.
         * @param maxrange Upper bound of the range.
         * @return Vector containing @p N random values.
         */
        template<typename T>
        std::vector<T> random_numbers( size_t N, T minrange, T maxrange ) {
            if constexpr (std::is_integral_v<T>) {
                std::vector<T> randn;
                randn.reserve( N );
                auto& generator = details::rng();
                std::uniform_int_distribution<T> distribution( minrange,
                                                               maxrange );
                for (size_t i = 0; i < N; ++i) {
                    randn.push_back( distribution( generator ) );
                }
                return randn;
            } else if constexpr (std::is_floating_point_v<T>) {
                std::vector<T> randn;
                randn.reserve( N );
                auto& generator = details::rng();
                std::uniform_real_distribution<T> distribution( minrange,
                                                                maxrange );
                for (size_t i = 0; i < N; ++i) {
                    randn.push_back( distribution( generator ) );
                }
                return randn;
            } else if constexpr (NCPA::types::is_complex_v<T>) {
                using scalar_t = typename T::value_type;
                auto& generator = details::rng();
                std::uniform_real_distribution<scalar_t> dist_r(
                    minrange.real(), maxrange.real() );
                std::uniform_real_distribution<scalar_t> dist_i(
                    minrange.imag(), maxrange.imag() );
                std::vector<T> randn;
                randn.reserve( N );
                for (size_t i = 0; i < N; ++i) {
                    randn.emplace_back( dist_r( generator ),
                                        dist_i( generator ) );
                }
                return randn;
            } else {
                static_assert( always_false_v<T>,
                               "random_numbers<T>() requires an arithmetic or "
                               "complex type" );
            }
        }

        /**
         * @brief Generates a single uniformly distributed random number in a given range.
         * @tparam T Integral, floating-point, or @c std::complex value type.
         * @param minrange Lower bound of the range.
         * @param maxrange Upper bound of the range.
         * @return A single uniformly distributed random value.
         */
        template<typename T>
        T random_number( T minrange, T maxrange ) {
            auto& generator = details::rng();
            if constexpr (std::is_integral_v<T>) {
                std::uniform_int_distribution<T> distribution( minrange,
                                                               maxrange );
                return distribution( generator );
            } else if constexpr (std::is_floating_point_v<T>) {
                std::uniform_real_distribution<T> distribution( minrange,
                                                                maxrange );
                return distribution( generator );
            } else if constexpr (NCPA::types::is_complex_v<T>) {
                using scalar_t = typename T::value_type;
                std::uniform_real_distribution<scalar_t> dist_r(
                    minrange.real(), maxrange.real() );
                std::uniform_real_distribution<scalar_t> dist_i(
                    minrange.imag(), maxrange.imag() );
                return T { dist_r( generator ), dist_i( generator ) };
            } else {
                static_assert( always_false_v<T>,
                               "random_number<T>() requires an arithmetic or "
                               "complex type" );
            }
        }

        /**
         * @brief Evaluates a polynomial from a vector of coefficients using Horner's method.
         * @tparam T Numeric or complex value type.
         * @param coeffs Polynomial coefficients in ascending degree order, starting with the constant term.
         * @param x Value at which to evaluate the polynomial.
         * @return Calculated value of the polynomial at @p x.
         */
        template<typename T>
        T evalpoly( const std::vector<T>& coeffs, T x ) {
            T result { 0 };

            for (auto it = coeffs.rbegin(); it != coeffs.rend(); ++it) {
                result = result * x + *it;
            }

            return result;
        }

        /**
         * @brief Evaluates a polynomial from a raw array of coefficients using Horner's method.
         * @tparam T Numeric or complex value type.
         * @param N Number of coefficients (degree + 1).
         * @param coeffs Pointer to coefficients in ascending degree order, starting with the constant term.
         * @param x Value at which to evaluate the polynomial.
         * @return Calculated value of the polynomial at @p x.
         */
        template<typename T>
        T evalpoly( size_t N, const T *coeffs, T x ) {
            T result { 0 };
            for (size_t i = N; i-- > 0;) {
                result = result * x + coeffs[ i ];
            }
            return result;
        }

        /**
         * @brief Performs linear interpolation between (@p x1, @p y1) and (@p x2, @p y2).
         * @tparam T Numeric type supporting arithmetic operations.
         * @param x1 x coordinate of the start point.
         * @param y1 y coordinate of the start point.
         * @param x2 x coordinate of the end point.
         * @param y2 y coordinate of the end point.
         * @param x x value at which to interpolate.
         * @return Interpolated y value at @p x.
         */
        template<typename T>
        constexpr T linear_interpolation( T x1, T y1, T x2, T y2,
                                          T x ) noexcept {
            return y1 + ( x - x1 ) * ( y2 - y1 ) / ( x2 - x1 );
        }

        /**
         * @brief Returns a vector of @p N values linearly spaced between @p firstval and @p lastval.
         * @tparam T Numeric value type.
         * @param firstval Starting endpoint value.
         * @param lastval Ending endpoint value.
         * @param N Number of values to generate.
         * @return Vector containing @p N linearly spaced values.
         */
        template<typename T>
        std::vector<T> linspace( T firstval, T lastval, size_t N ) {
            if (N == 0) return {};

            if (N == 1) return { firstval };

            T stepsize = ( lastval - firstval ) / static_cast<T>( N - 1 );
            std::vector<T> vec( N );
            for (size_t i = 0; i < N; ++i) {
                vec[ i ] = firstval + static_cast<T>( i ) * stepsize;
            }
            return vec;
        }

        /**
         * @brief Populates an array with @p N values linearly spaced between @p firstval and @p lastval.
         * @tparam T Numeric value type.
         * @param firstval Starting endpoint value.
         * @param lastval Ending endpoint value.
         * @param N Number of values to generate.
         * @param vec Output array pointer; dynamically allocated via @c NCPA::arrays::zeros if @c nullptr.
         */
        template<typename T>
        void linspace( T firstval, T lastval, size_t N, T *& vec ) {
            if (N == 0) {
                return;
            }
            if (vec == nullptr) {
                vec = NCPA::arrays::zeros<T>( N );
            }
            if (N == 1) {
                vec[ 0 ] = firstval;
                return;
            }
            T stepsize = ( lastval - firstval ) / static_cast<T>( N - 1 );
            for (size_t i = 0; i < N; ++i) {
                vec[ i ] = firstval + static_cast<T>( i ) * stepsize;
            }
        }

        /**
         * @brief Returns a vector of @p N values logarithmically spaced between @p firstval and @p lastval.
         *
         * Generates values directly from @p firstval to @p lastval (not @c 10^firstval to @c 10^lastval).
         *
         * @tparam T Floating-point value type (defaults to @c double).
         * @param firstval Starting positive endpoint value.
         * @param lastval Ending positive endpoint value.
         * @param N Number of values to generate.
         * @return Vector containing @p N logarithmically spaced values.
         */
        template<typename T = double,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        std::vector<T> logspace( T firstval, T lastval, size_t N ) {
            if (N == 0) return {};

            if (N == 1) return { firstval };

            T la                = std::log10( firstval );
            T lb                = std::log10( lastval );
            std::vector<T> logs = NCPA::math::linspace( la, lb, N );
            for (size_t i = 0; i < N; ++i) {
                logs[ i ] = std::pow( T { 10 }, logs[ i ] );
            }
            return logs;
        }

        /**
         * @brief Populates an array with @p N values logarithmically spaced between @p a and @p b.
         *
         * Note that this produces the values @c (a, ..., b) directly rather than
         * @c (10^a, ..., 10^b).
         *
         * @tparam T Floating-point value type.
         * @param a Starting positive endpoint value.
         * @param b Ending positive endpoint value.
         * @param N Number of values to generate.
         * @param ls Output array pointer; dynamically allocated via @c NCPA::arrays::zeros if @c nullptr.
         */
        template<typename T,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        void logspace( T a, T b, size_t N, T *& ls ) {
            if (N == 0) {
                return;
            }
            if (ls == nullptr) {
                ls = NCPA::arrays::zeros<T>( N );
            }
            if (N == 1) {
                ls[ 0 ] = a;
                return;
            }
            T la       = std::log10( a );
            T lb       = std::log10( b );
            T stepsize = ( lb - la ) / static_cast<T>( N - 1 );
            for (size_t i = 0; i < N; ++i) {
                ls[ i ] = std::pow( T { 10 }, la + static_cast<T>( i ) * stepsize );
            }
        }

        /**
         * @brief Computes the arithmetic mean of a vector.
         * @tparam T Numeric or complex element type.
         * @param d Non-empty vector of values to average.
         * @return Computed arithmetic mean.
         */
        template<typename T>
        T mean( const std::vector<T>& d ) {
            auto sum = std::accumulate( d.begin(), d.end(), T { 0 } );

            return sum / static_cast<T>( d.size() );
        }

        /**
         * @brief Returns the smallest integer exponent @c n such that @c 2^n >= v.
         * @tparam T Numeric type.
         * @param v Positive input value.
         * @return Exponent @c ceil(log2(v)) cast to @p T.
         */
        template<typename T>
        T nextpow2( T v ) {
            return static_cast<T>( std::ceil( std::log2( v ) ) );
        }

        /**
         * @brief Performs trapezoidal numerical integration over discrete (x, y) arrays.
         * @tparam T Numeric or complex value type.
         * @param N Number of points (must be > 1).
         * @param xvec Pointer to abscissa values.
         * @param yvec Pointer to ordinate values.
         * @return Approximated definite integral.
         */
        template<typename T>
        T trapz( size_t N, const T *xvec, const T *yvec ) {
            assert( N > 1 );
            T sum { 0 };
            for (size_t i = 1; i < N; ++i) {
                sum += ( yvec[ i ] + yvec[ i - 1 ] ) * static_cast<T>( 0.5 )
                     * ( xvec[ i ] - xvec[ i - 1 ] );
            }
            return sum;
        }

        /**
         * @class ComplexRootFinder
         * @brief Finds all complex roots of a real or complex polynomial via a modified Newton method.
         *
         * Adapted from functions found in:
         *
         * Vestermark, H., 2020, "Practical Implementation of Polynomial Root
         * Finders",
         * https://www.hvks.com/Numerical/Downloads/HVE%20Practical%20Implementation%20of%20Polynomial%20root%20finders%20vs%207.pdf.
         *
         * Used under the following license:
         * Permission to use, copy, and distribute this software, and It's
         * documentation for any non-commercial purpose is hereby granted
         * without fee, provided: THE SOFTWARE IS PROVIDED "AS-IS" AND WITHOUT
         * WARRANTY OF ANY KIND, EXPRESS, IMPLIED OR OTHERWISE, INCLUDING
         * WITHOUT LIMITATION, ANY WARRANTY OF MERCHANTABILITY OR FITNESS FOR A
         * PARTICULAR PURPOSE. IN NO EVENT SHALL Henrik Vestermark, BE LIABLE
         * FOR ANY SPECIAL, INCIDENTAL, INDIRECT OR CONSEQUENTIAL DAMAGES OF
         * ANY KIND, OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA
         * OR PROFITS, WHETHER ADVISED OF THE POSSIBILITY OF DAMAGE, AND ON ANY
         * THEORY OF LIABILITY, ARISING OUT OF OR IN CONNECTION WITH THE USE OR
         * PERFORMANCE OF THIS SOFTWARE.
         */
        class ComplexRootFinder {
            public:
                /**
                 * @brief Default constructor.
                 */
                ComplexRootFinder() = default;

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~ComplexRootFinder() = default;

                /**
                 * @brief Finds all complex roots of a polynomial with complex coefficients.
                 * @param coeffs Polynomial coefficients (descending degree order if
                 * @p leading_term_first is @c true, ascending otherwise).
                 * @param leading_term_first If @c true (default), @c coeffs[0] is the highest-degree
                 * coefficient; if @c false, @c coeffs[0] is the constant term.
                 * @return Vector of @c coeffs.size() - 1 complex roots (empty if degree <= 0).
                 */
                std::vector<std::complex<double>> find(
                    const std::vector<std::complex<double>>& coeffs,
                    bool leading_term_first = true ) {
                    if (coeffs.size() <= 1) {
                        return {};
                    }
                    std::vector<std::complex<double>> roots( coeffs.size() );
                    std::vector<std::complex<double>> c = coeffs;
                    if (!leading_term_first) {
                        std::reverse( c.begin(), c.end() );
                    }
                    this->Newton( static_cast<int>( coeffs.size() ) - 1, c,
                                  roots );
                    roots.erase( roots.begin() );
                    return roots;
                }

                /**
                 * @brief Finds all complex roots of a polynomial with real coefficients.
                 * @param coeffs Real polynomial coefficients (descending degree order if
                 * @p leading_term_first is @c true, ascending otherwise).
                 * @param leading_term_first If @c true (default), @c coeffs[0] is the highest-degree
                 * coefficient; if @c false, @c coeffs[0] is the constant term.
                 * @return Vector of @c coeffs.size() - 1 complex roots (empty if degree <= 0).
                 */
                std::vector<std::complex<double>> find(
                    const std::vector<double>& coeffs,
                    bool leading_term_first = true ) {
                    std::vector<std::complex<double>> ccoeffs( coeffs.size() );
                    for (size_t i = 0; i < coeffs.size(); ++i) {
                        ccoeffs[ i ].real( coeffs[ i ] );
                    }
                    return this->find( ccoeffs, leading_term_first );
                }

            protected:
                const int _DBL_RADIX = std::numeric_limits<double>::radix;

                // Calculate a upper bound for the rounding errors performed in
                // a
                // polynomial with complex coefficient a[] at a complex point
                // z. ( Grant & Hitchins test )
                //
                double upperbound( const int n,
                                   const std::vector<std::complex<double>>& a,
                                   std::complex<double> z ) {
                    int i;
                    double nc, oc, nd, od, ng, og, nh, oh, t, u, v, w, e;
                    double tol
                        = 0.5
                        * std::pow( (double)_DBL_RADIX, -DBL_MANT_DIG + 1 );
                    oc = a[ 0 ].real();
                    od = a[ 0 ].imag();
                    og = oh = 1.0;
                    t       = std::fabs( z.real() );
                    u       = std::fabs( z.imag() );
                    for (i = 1; i <= n; i++) {
                        nc = z.real() * oc - z.imag() * od + a[ i ].real();
                        nd = z.imag() * oc + z.real() * od + a[ i ].imag();
                        v  = og + std::fabs( oc );
                        w  = oh + std::fabs( od );
                        ng = t * v + u * w + std::fabs( a[ i ].real() )
                           + 2.0 * std::fabs( nc );
                        nh = u * v + t * w + std::fabs( a[ i ].imag() )
                           + 2.0 * std::fabs( nd );
                        og = ng;
                        oh = nh;
                        oc = nc;
                        od = nd;
                    }
                    e = std::abs( std::complex<double>( ng, nh ) )
                      * std::pow( 1 + tol, 5 * n ) * tol;
                    return e;
                }

                // Calculate a start point for the iteration that is suitable
                // for finding zeros with increasing magnitude Start point
                // calculation for a polynomial with complex coefficients a[]
                // n is the degree of the Polynomial
                // Notice that a[0] is an, a[1] is an-1 and a[n]=a0
                double startpoint(
                    const int n, const std::vector<std::complex<double>>& a ) {
                    double r, min, u;
                    r   = std::log( std::abs( a[ n ] ) );
                    min = std::exp( ( r - std::log( std::abs( a[ 0 ] ) ) )
                                    / n );
                    for (int i = 1; i < n; i++)
                        if (a[ i ] != std::complex<double>( 0, 0 )) {
                            u = std::exp(
                                ( r - std::log( std::abs( a[ i ] ) ) )
                                / ( n - i ) );
                            if (u < min) min = u;
                        }
                    return 0.5 * min;
                }

                // Evaluate a polynomial with complex coefficients a[] at a
                // complex point z and return the result fz Notice that a[0] is
                // an, a[1] is an-1 and a[n]=a0
                std::complex<double> horner(
                    const int n, const std::vector<std::complex<double>>& a,
                    std::complex<double> z ) {
                    std::complex<double> fval;
                    fval = a[ 0 ];
                    for (int i = 1; i <= n; i++) fval = fval * z + a[ i ];
                    return fval;
                }

                // For Polynomial with complex cooefficiets a[],
                // The real or complex solutions is stored in res[1] and res[2]
                // Notice that a[0] is a2, a[1] is a1 and a[2]=a0
                //
                void quadratic( const int n,
                                const std::vector<std::complex<double>>& a,
                                // const std::complex<double> a[],
                                std::vector<std::complex<double>>& res
                                // std::complex<double> res[]
                ) {
                    std::complex<double> v;
                    if (n == 1) {
                        res[ 1 ] = -a[ 1 ] / a[ 0 ];
                    } else {
                        if (a[ 1 ] == std::complex<double>( 0 )) {
                            res[ 1 ] = std::sqrt( -a[ 2 ] / a[ 0 ] );
                            res[ 2 ] = -res[ 1 ];
                        } else {
                            v = std::sqrt( std::complex<double>( 1 )
                                           - std::complex<double>( 4 ) * a[ 0 ]
                                                 * a[ 2 ]
                                                 / ( a[ 1 ] * a[ 1 ] ) );
                            if (v.real() < 0)
                                res[ 1 ]
                                    = ( std::complex<double>( -1 ) - v )
                                    * a[ 1 ]
                                    / ( std::complex<double>( 2 ) * a[ 0 ] );
                            else
                                res[ 1 ]
                                    = ( std::complex<double>( -1 ) + v )
                                    * a[ 1 ]
                                    / ( std::complex<double>( 2 ) * a[ 0 ] );
                            res[ 2 ] = a[ 2 ] / ( a[ 0 ] * res[ 1 ] );
                        }
                    }
                }

                int zeroroots( const int n,
                               const std::vector<std::complex<double>>& a,
                               std::vector<std::complex<double>>& res ) {
                    int i;
                    for (i = n; i >= 0 && a[ i ] == std::complex<double>( 0 );
                         --i) {
                        res[ i ] = std::complex<double>( 0.0 );
                    }
                    return i;
                }

                // Notice that a[0] is an, a[1] is an-1 and a[n]=a0
                //
                int forwarddeflation( const int n,
                                      std::vector<std::complex<double>>& a,
                                      std::complex<double> z ) {
                    std::complex<double> z0 = 0;
                    for (int j = 0; j < n; j++) a[ j ] = z0 = z0 * z + a[ j ];
                    return n - 1;
                }

                // Find all root of a polynomial of n degree with complex
                // coeeficients using the modified Newton
                // Notice that a[0] is an, a[1] is an-1 and a[n]=a0
                // The roots is stored in res[1..n] where res[n] is the first
                // root found and res[ 1 ] the last root.
                //
                void Newton( int n,
                             const std::vector<std::complex<double>>& coeff,
                             std::vector<std::complex<double>>& res ) {
                    int stage1 = 0, i;
                    double r, r0, u, f, f0, eps, f1, ff;
                    std::complex<double> z0, f0z, z, dz, f1z, fz;
                    std::vector<std::complex<double>> a( n + 1 );
                    std::vector<std::complex<double>> a1( n );
                    // std::complex<double> *a1, *a;
                    // a = new std::complex<
                    //     double>[ n + 1 ];  // Copy the original coefficients
                    for (i = 0; i <= n; i++) a[ i ] = coeff[ i ];
                    // Eliminate zero roots
                    n = zeroroots( n, a, res );
                    // Create a1 to hold the derivative of the Polynomial a for
                    // each iterations
                    // a1 = new std::complex<double>[ n ];
                    while (n > 2)  // Iterate for each root
                    {
                        // Calculate coefficients of f'(x)
                        for (i = 0; i < n; i++)
                            a1[ i ]
                                = a[ i ] * std::complex<double>( n - i, 0 );
                        u = startpoint(
                            n, a );  // Calculate a suitable start point
                        z0 = 0;
                        ff = f0 = std::abs( a[ n ] );
                        f0z     = a[ n - 1 ];
                        if (a[ n - 1 ] == std::complex<double>( 0 ))
                            z = 1;
                        else
                            z = -a[ n ] / a[ n - 1 ];
                        dz = z = z / std::abs( z ) * std::complex<double>( u );
                        fz     = horner( n, a, z );
                        f      = std::abs( fz );
                        r0     = 5 * u;
                        // Initial use a simple upperbound for EPS until we get
                        // closer to the root
                        eps    = 6 * n * f0
                               * std::pow( (double)_DBL_RADIX, -DBL_MANT_DIG );
                        // Start the iteration
                        while (z + dz != z && f > eps) {
                            f1z = horner( n - 1, a1, z );
                            f1  = std::abs( f1z );
                            if (f1 == 0.0)
                                dz *= std::complex<double>( 0.6, 0.8 ) * 5.0;
                            else {
                                double wsq;
                                std::complex<double> wz;
                                dz  = fz / f1z;
                                wz  = ( f0z - f1z ) / ( z0 - z );
                                wsq = std::abs( wz );
                                stage1
                                    = ( wsq / f1 > f1 / f / 2 ) || ( f != ff );
                                r = std::abs( dz );
                                if (r > r0) {
                                    dz *= std::complex<double>( 0.6, 0.8 )
                                        * ( r0 / r );
                                    r   = std::abs( dz );
                                }
                                r0 = 5 * r;
                            }
                            z0  = z;
                            f0  = f;
                            f0z = f1z;
                            z   = z0 - dz;
                            fz  = horner( n, a, z );
                            ff = f = std::abs( fz );
                            if (stage1) {  // Try multiple steps or shorten
                                           // steps depending of f is an
                                           // improvement or not
                                int div2;
                                double fn;
                                std::complex<double> zn, fzn;
                                zn = z;
                                for (i = 1, div2 = f > f0; i <= n; i++) {
                                    if (div2 != 0) {  // Shorten steps
                                        dz *= 0.5;
                                        zn  = z0 - dz;
                                    } else
                                        zn -= dz;  // try another step in the
                                                   // same direction
                                    fzn = horner( n, a, zn );
                                    fn  = std::abs( fzn );
                                    if (fn >= f)
                                        break;  // Break if no improvement
                                    f  = fn;
                                    fz = fzn;
                                    z  = zn;
                                    if (div2 != 0
                                        && i == 2) {  // To many shortensteps
                                                      // try another direction
                                        dz *= std::complex<double>( 0.6, 0.8 );
                                        z   = z0 - dz;
                                        fz  = horner( n, a, z );
                                        f   = std::abs( fz );
                                        break;
                                    }
                                }
                            } else {
                                // calculate the upper bound of errors using
                                // Grant & Hitchins's test
                                eps = upperbound( n, a, z );
                            }
                        }
                        z0 = std::complex<double>( z.real(), 0.0 );
                        fz = horner( n, a, z0 );
                        if (std::abs( fz ) <= f) z = z0;
                        res[ n ] = z;
                        n        = forwarddeflation( n, a, z );
                    }
                    quadratic( n, a, res );
                    // delete[] a1;
                    // delete[] a;
                }
        };


    }  // namespace math
}  // namespace NCPA

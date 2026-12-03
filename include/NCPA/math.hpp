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
    namespace math {

        using NCPA::constants::i_v;
        using NCPA::constants::is_zero;
        using NCPA::constants::one;
        using NCPA::constants::pi_v;
        using NCPA::constants::zero;
        using NCPA::types::always_false_v;

        [[deprecated( "Use NCPA::constants::pi_v<double>" )]]
        inline constexpr double PI = pi_v<double>;

        enum class axis_t { X, Y, Z, R, THETA, PHI };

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

        template<typename T>
        std::complex<T> parse_complex( const std::string& input ) {
            std::string in = input;
            return parse_complex<T>( in );
        }

        inline axis_t axis( std::string_view ax ) {
            std::string a( ax.size(), '\0' );

            std::transform( ax.begin(), ax.end(), a.begin(),
                            []( unsigned char c ) {
                                return static_cast<char>( std::tolower( c ) );
                            } );
            return _axis_map().at( a );
        }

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

        inline int sigfigs( double d, int maxfigs = 12 ) {
            if (d == 0.0 || !std::isfinite( d ) || maxfigs <= 0) {
                return 0;
            }
            double start = std::log10( std::abs( d ) );
            return decimal_places(
                std::abs( d ) * std::pow( 10.0, -std::ceil( start ) ),
                maxfigs );
        }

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

        template<typename T,
                 typename = std::enable_if_t<std::is_integral_v<T>>>
        constexpr bool is_even( T x ) noexcept {
            return ( ( x & 1 ) == 0 );
        }

        template<typename T,
                 typename = std::enable_if_t<std::is_integral_v<T>>>
        constexpr bool is_odd( T x ) noexcept {
            return !is_even( x );
        }

        template<typename T,
                 typename = std::enable_if_t<std::is_integral_v<T>>>
        constexpr bool is_divisible( T x, T y ) noexcept {
            return ( x % y == 0 );
        }

        /**
         * Returns -1, 0, or 1 depending on the sign of the argument.
         * @brief Returns -1, 0, or 1 depending on the sign of the argument.
         * @param n The value to test for sign
         * @returns -1 if n<0, 1 if n>0, 0 otherwise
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
         * Computes the simple square with a multiply instead of an
         * exponentiation.
         */
        template<typename T>
        constexpr T square( T n ) noexcept {
            return n * n;
        }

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
         * Finds and returns the indices of the array elements before and after
         * the supplied value.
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

        template<typename T>
        bool find_interval_inclusive( const std::vector<T>& z, T val,
                                      size_t& bottom, size_t& top ) {
            return find_interval_inclusive( z.data(), z.size(), val, bottom,
                                            top );
        }

        /**
        Finds and returns the index of the array element that is closest
        in value to a supplied reference value.  Minimizes abs( z - zref ).
        @brief Finds the index of the closest array element to a value.
        @param z The array to check.
        @param NZ The size of the array.
        @param zs The reference value.
        @returns The index of the array element closest to the reference value.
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
        Finds and returns the index of the vector element that is closest
        in value to a supplied reference value.  Minimizes abs( z - zref ).
        @brief Finds the index of the closest vector element to a value.
        @param z The vector to check.
        @param zs The reference value.
        @returns The index of the vector element closest to the reference
        value.
        */
        template<typename T>
        size_t find_closest_index( const std::vector<T>& z, T zs ) {
            return find_closest_index( z.data(), z.size(), zs );
        }

        /**
        @brief Converts from Cartesian to polar coordinates.
        @param x The x Cartesian input coordinate.
        @param y The y Cartesian input coordinate.
        @param r The r polar output coordinate.
        @param theta_rad The theta output polar coordinate, in radians.  Will
        return 0.0 if x==0 and y==0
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
        @brief Converts from polar to Cartesian coordinates.
        @param r The r polar input coordinate.
        @param theta_rad The theta input polar coordinate, in radians.
        @param x The x Cartesian output coordinate.
        @param y The y Cartesian output coordinate.
        */
        template<typename T>
        void pol2cart( T r, T theta_rad, T& x, T& y ) {
            x = r * std::cos( theta_rad );
            y = r * std::sin( theta_rad );
        }

        /**
        @brief Converts from degrees to radians.
        @param deg_in The input value in degrees.
        @returns The output value in radians.
        */
        template<typename T>
        constexpr T deg2rad( T deg_in ) noexcept {
            return deg_in * pi_v<T> / T { 180 };
        }

        /**
        @brief Converts from radians to degrees.
        @param rad_in The input value in radians.
        @returns The output value in degrees.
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
        @brief Returns the maximum value from a container.
        @param vals The container holding the values to check.
        @returns The maximum value found in the container.
        */
        template<typename T>
        auto max( const T& vals ) {
            return *std::max_element( vals.begin(), vals.end() );
        }

        /**
        @brief Returns the minimum value from a container.
        @param vals The container holding the values to check.
        @returns The minimum value found in the container.
        */
        template<typename T>
        auto min( const T& vals ) {
            return *std::min_element( vals.begin(), vals.end() );
        }

        /**
        @brief Returns the index of the maximum value from an array.
        @param vals The array holding the values to check.
        @param size The size of the array.
        @returns The index of the maximum value found in the array.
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
        @brief Returns the maximum value from an array.
        @param vals The array holding the values to check.
        @param size The size of the array.
        @returns The maximum value found in the array.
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
        @brief Returns the index of the maximum absolute value from a vector.
        @param vals The vector holding the values to check.
        @returns The index of the maximum value found in the vector.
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
        @brief Returns the index of the maximum value from a vector.
        @param vals The vector holding the values to check.
        @returns The index of the maximum value found in the vector.
        */
        template<typename T>
        size_t index_of_max( const std::vector<T>& vals ) {
            return static_cast<size_t>( std::distance(
                vals.begin(), std::max_element( vals.begin(), vals.end() ) ) );
        }

        /**
        @brief Returns the minimum value from an array.
        @param vals The array holding the values to check.
        @param size The size of the array.
        @returns The minimum value found in the array.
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
        @brief Returns the index of the minimum value from an array.
        @param vals The array holding the values to check.
        @param size The size of the array.
        @returns The index of the minimum value found in the array.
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
        @brief Returns the index of the minimum absolute value from a vector.
        @param vals The vector holding the values to check.
        @returns The index of the minimum value found in the vector.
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
        @brief Returns the index of the minimum value from a vector.
        @param vals The vector holding the values to check.
        @returns The index of the minimum value found in the vector.
        */
        template<typename T>
        size_t index_of_min( const std::vector<T>& vals ) {
            return static_cast<size_t>( std::distance(
                vals.begin(), std::min_element( vals.begin(), vals.end() ) ) );
        }

        /**
        Finds and returns the indices of a grid point nearest to a supplied
        point.
        @brief Finds the index of the closest grid point to a coordinate pair.
        @param _x1 The first dimension grid points
        @param _x2 The second dimension grid points
        @param x1 The first coordinate to check
        @param x2 The second coordinate to check
        @returns The coordinates of the closest grid point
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
         * Converts a vector of reals into the equivalent vector of
         * complex<>s with the imaginary value set to zero.
         * @brief Converts a real vector to a complex<> vector
         * @param in The real vector to convert
         * @returns The complex<> vector to return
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
         * Converts an array of reals into the equivalent array of
         * complex<>s with the imaginary value set to zero.
         * @brief Converts a real array to a complex<> array
         * @param n The size of the arrays
         * @param in The real array to convert
         * @param out The complex<> array to return
         */
        template<typename T = double,
                 typename = std::enable_if_t<std::is_floating_point_v<T>>>
        void real2complex( size_t n, const T *in, std::complex<T> *out ) {
            for (size_t i = 0; i < n; ++i) {
                out[ i ] = std::complex<T>( in[ i ], T { 0 } );
            }
        }

        /**
         * Converts two vectors of real values into the equivalent vector of
         * complex<>s where one vector represents the real parts and the
         * other the imaginary parts.
         * @brief Converts two real vectors to a complex<> vector
         * @param real The real vector to convert as the real parts
         * @param imag The real vector to convert as the imaginary parts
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
         * Converts two arrays of reals into the equivalent array of
         * complex<>s where one array represents the real parts and the
         * other the imaginary parts.
         * @brief Converts a real array to a complex<> array
         * @param n The size of the arrays
         * @param real The real array to convert as the real parts
         * @param imag The real array to convert as the imaginary parts
         * @param out The complex<> array to return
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
         * Converts a vector of complex<>s into the equivalent vectors of
         * reals where one vector represents the real parts and the other the
         * imaginary parts.
         * @brief Converts a complex<> vector to two real vectors
         * @param in The complex array to decompose
         * @param real The real parts
         * @param imag The imaginary parts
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
         * Converts an array of complex<>s into the equivalent arrays of
         * reals where one array represents the real parts and the other the
         * imaginary parts.
         * @brief Converts a complex<> array to two real arrays
         * @param n The size of the arrays
         * @param in The complex array to decompose
         * @param real The real parts
         * @param imag The imaginary parts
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
        Generates a vector of N random numbers in a given range.
        @brief Generates a vector of random numbers.
        @param N Number of random values to generate.
        @param minrange The lower end of the range.
        @param maxrange The upper end of the range.
        @returns A vector of random numbers.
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
         * Returns a single random number in a given range.
         * @param minrange The lower end of the range.
         * @param maxrange The upper end of the range.
         * @returns A single random number.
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
        @brief Evaluate a polynomial from its coefficients.
        @param coeffs The coefficients in increasing order starting with power
        0 (i.e. the constant).
        @param x The value at which to evaluate the polynomial.
        @returns The calculated value of the polynomial at x.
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
        @brief Evaluate a polynomial from its coefficients.
        @param N the number of coefficients (not its degree).
        @param coeffs The coefficients in increasing order starting with power
        0 (i.e. the constant).
        @param x The value at which to evaluate the polynomial.
        @returns The calculated value of the polynomial at x.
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
        Performs a simple linear interpolation.  Returns the value at x
        between (x1,y1) and (x2,y2).
        @brief Performs a simple linear interpolation.
        @param x1 The x coordinate of the start point.
        @param y1 The y coordinate of the start point.
        @param x2 The x coordinate of the end point.
        @param y2 The y coordinate of the end point.
        @param x The x value at which to perform the interpolation.
        @returns The value of y at x.
        */
        template<typename T>
        constexpr T linear_interpolation( T x1, T y1, T x2, T y2,
                                          T x ) noexcept {
            return y1 + ( x - x1 ) * ( y2 - y1 ) / ( x2 - x1 );
        }

        /**
        Returns a vector of N values, linearly spaced between two supplied end
        points.
        @brief Returns a new linearly spaced vector of values.
        @param firstval The starting value of the array.
        @param lastval The ending value of the array.
        @param N The number of values to return.
        @returns The vector containing the values.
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
        Returns an array of N values, linearly spaced between two
        supplied end points, placed in a pre-allocated array.
        @brief Populates a linearly spaced array of values.
        @param firstval The starting value of the array.
        @param lastval The ending value of the array.
        @param N The number of values to return.
        @param vec The array to place the values in.  If nullptr, will be
        dynamically allocated.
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
        Returns a vector of N values, logarithmically spaced between two
        supplied end points.
        @brief Returns a new logarithmically spaced vector of values.
        @param firstval The starting value of the array.
        @param lastval The ending value of the array.
        @param N The number of values to return.
        @returns The vector containing the values.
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
        Returns an array of N values, logarithmically spaced between two
        supplied end points a and b, placed in a pre-allocated array.  Note
        that this returns the values, not the exponents of the values as in
        some other logspace functions; in other words, it returns the array
        (a, ..., b) and NOT (10^a, ..., 10^b).
        @brief Populates a logarithmically spaced array of values.
        @param a The starting value of the array.
        @param b The ending value of the array.
        @param N The number of values to return.
        @param ls The array to place the values in.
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
        Computes the mean of a vector.
        @brief Computes the mean of a vector.
        @param d The vector to average.
        @returns The computed mean.
        */
        template<typename T>
        T mean( const std::vector<T>& d ) {
            auto sum = std::accumulate( d.begin(), d.end(), T { 0 } );

            return sum / static_cast<T>( d.size() );
        }

        /**
        For input v, returns the lowest positive integer value n such that
        2^n >= v.
        @brief Returns the next integer power of 2.
        @param v The input number to start at.
        @returns The next integer power of 2.
        */
        template<typename T>
        T nextpow2( T v ) {
            return static_cast<T>( std::ceil( std::log2( v ) ) );
        }

        /**
        @brief Performs a simple trapezoidal integration.
        @param N The number of points to integrate over.
        @param xvec The x values.
        @param yvec The y values.
        @returns The computed integral.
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
         * ComplexRootFinder adapted from functions found in:
         *
         * Vestermark, H., 2020, "Practical Implementation of Polynomial Root
         * Finders",
         * https://www.hvks.com/Numerical/Downloads/HVE%20Practical%20Implementation%20of%20Polynomial%20root%20finders%20vs%207.pdf.
         *
         * Used under the following license:
         * Permission to use, copy, and distribute this software, and It’s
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
                ComplexRootFinder() = default;

                virtual ~ComplexRootFinder() = default;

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

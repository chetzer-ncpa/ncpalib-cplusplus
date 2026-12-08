/**
 * @file NCPA/strings.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief String manipulation, formatting, tokenization, and timestamp utilities.
 *
 * Provides common string utilities in @ref NCPA::strings, including
 * whitespace trimming (@ref NCPA::strings::deblank), splitting and joining
 * (@ref NCPA::strings::split, @ref NCPA::strings::join), case conversion
 * (@ref NCPA::strings::to_lower, @ref NCPA::strings::to_upper), prefix/suffix
 * matching (@ref NCPA::strings::starts_with, @ref NCPA::strings::ends_with,
 * @ref NCPA::strings::equals_up_to), regex escaping
 * (@ref NCPA::strings::escape_regex), ISO-8601 UTC timestamp formatting
 * (@ref NCPA::strings::time_as_string), and compact numeric formatting
 * (@ref NCPA::strings::smart_decimal).
 *
 * @code{.cpp}
 * #include "NCPA/strings.hpp"
 * #include <iostream>
 *
 * std::string clean = NCPA::strings::deblank( "  hello, world  " );
 * auto tokens = NCPA::strings::split( clean, ", " );
 * std::string joined = NCPA::strings::join( tokens, " | " );
 * std::cout << joined << " (" << NCPA::strings::smart_decimal( 0.00125 ) << ")\n";
 * @endcode
 */
#pragma once

#include "NCPA/math.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <iomanip>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace NCPA {
    /**
     * @namespace NCPA::strings
     * @brief String parsing, formatting, trimming, and comparison helpers.
     */
    namespace strings {

        /** @brief Standard ASCII whitespace characters (@c " \\t\\n\\r\\f\\v"). */
        inline constexpr std::string_view WHITESPACE           = " \t\n\r\f\v";

        /** @brief Regular expression pattern matching LF or CRLF line endings. */
        inline constexpr std::string_view NEWLINE_REGEX_STRING = R"(\r?\n)";

        /** @brief Compiled @c std::regex matching LF or CRLF line endings. */
        inline const std::regex NEWLINE_REGEX { std::string {
            NEWLINE_REGEX_STRING } };

        /**
         * @brief Formats the elements of a vector into a delimited string.
         * @tparam T Element type supporting stream insertion (@c operator<<).
         * @param v Vector of elements to format.
         * @param sep Separator placed between consecutive elements (defaults
         *        to @c ", ").
         * @return Delimited string representation of @p v.
         */
        template<typename T>
        std::string to_string( const std::vector<T>& v,
                               std::string_view sep = ", " ) {
            std::ostringstream oss;
            for (size_t i = 0; i < v.size(); ++i) {
                if (i > 0) {
                    oss << sep;
                }
                oss << v[ i ];
            }
            return oss.str();
        }

        /**
         * @brief Formats a vector as newline-delimited @c "index: value" pairs.
         * @tparam T Element type supporting stream insertion (@c operator<<).
         * @param v Vector of elements to format.
         * @return Multiline string with one indexed element per line.
         */
        template<typename T>
        std::string to_string_indexed( const std::vector<T>& v ) {
            std::ostringstream oss;
            for (size_t i = 0; i < v.size(); ++i) {
                oss << i << ": " << v[ i ] << '\n';
            }

            return oss.str();
        }

        /**
         * @brief Removes leading and trailing whitespace from a string.
         *
         * Trims all leading and trailing characters contained in
         * @p whitespace. Returns an empty string if @p str consists solely of
         * whitespace characters.
         *
         * @param str The original string to trim.
         * @param whitespace Set of characters treated as whitespace (defaults
         *        to @ref WHITESPACE).
         * @return The trimmed string.
         */
        inline std::string deblank( std::string_view str,
                                    std::string_view whitespace
                                    = WHITESPACE ) {
            const size_t strBegin = str.find_first_not_of( whitespace );
            if (strBegin == std::string_view::npos) {
                return "";
            }

            const size_t strEnd   = str.find_last_not_of( whitespace );
            const size_t strRange = strEnd - strBegin + 1;

            return std::string { str.substr( strBegin, strRange ) };
        }

        /**
         * @brief Escapes regular expression metacharacters and whitespace in a
         *        literal string.
         * @param input Raw string to escape for use inside a regex pattern.
         * @return Copy of @p input with regex metacharacters and whitespace
         *         preceded by a backslash.
         */
        inline std::string escape_regex( std::string_view input ) {
            static constexpr std::string_view special_chars
                = R"(-[]{}()*+?.,\^$|#)";
            std::string output;
            output.reserve( input.size() );
            for (char c : input) {
                if (special_chars.find( c ) != std::string_view::npos
                    || std::isspace( static_cast<unsigned char>( c ) )) {
                    output.push_back( '\\' );
                }
                output.push_back( c );
            }
            return output;
        }

        /**
         * @brief Joins a vector of strings using a specified delimiter.
         * @param tokens Strings to concatenate.
         * @param joinstr Delimiter inserted between consecutive tokens
         *        (defaults to @c "\\n").
         * @return Joined string, or an empty string if @p tokens is empty.
         */
        inline std::string join( const std::vector<std::string>& tokens,
                                 std::string_view joinstr = "\n" ) {
            if (tokens.empty()) {
                return "";
            }
            size_t total_size = ( tokens.size() - 1 ) * joinstr.size();
            for (const auto& token : tokens) {
                total_size += token.size();
            }
            std::string out;
            out.reserve( total_size );
            for (size_t i = 0; i < tokens.size(); ++i) {
                if (i > 0) {
                    out.append( joinstr );
                }
                out.append( tokens[ i ] );
            }
            return out;
        }

        /**
         * @brief Splits a string into non-empty tokens separated by delimiter
         *        characters.
         *
         * Consecutive delimiters are collapsed, similar to Perl's @c split().
         *
         * @param input The string to split.
         * @param delimiters Set of delimiter characters (defaults to
         *        @c " \\t\\n\\r").
         * @return Vector of extracted string tokens.
         */
        inline std::vector<std::string> split(
            std::string_view input,
            std::string_view delimiters = " \t\n\r" ) {
            std::vector<std::string> tokens;
            size_t firstind = input.find_first_not_of( delimiters );
            size_t lastind  = input.find_first_of( delimiters, firstind );
            while (firstind != std::string_view::npos) {
                if (lastind == std::string_view::npos) {
                    tokens.emplace_back( input.substr( firstind ) );
                } else {
                    tokens.emplace_back(
                        input.substr( firstind, lastind - firstind ) );
                }
                firstind = input.find_first_not_of( delimiters, lastind );
                lastind  = input.find_first_of( delimiters, firstind );
            }
            return tokens;
        }

        /**
         * @brief Converts a Unix epoch timestamp to an ISO-8601 UTC string.
         *
         * Formats @p d as @c yyyy-mm-ddThh:mm:ss.mmmZ with millisecond
         * precision.
         *
         * @param d Unix epoch time in seconds (may include fractional seconds).
         * @return ISO-8601 UTC timestamp string.
         * @throws std::invalid_argument If @p d is NaN or infinite.
         * @throws std::out_of_range If @p d cannot be represented as a
         *         calendar time.
         */
        inline std::string time_as_string( double d ) {
            if (!std::isfinite( d )) {
                throw std::invalid_argument(
                    "time_as_string: non-finite timestamp" );
            }
            const auto total_ms
                = static_cast<int64_t>( std::llround( d * 1000.0 ) );
            int64_t secs = total_ms / 1000;
            int64_t ms   = total_ms % 1000;
            if (ms < 0) {
                ms += 1000;
                --secs;
            }
            const auto temptime = static_cast<std::time_t>( secs );
            std::tm uttime {};
#if defined( _WIN32 )
            if (gmtime_s( &uttime, &temptime ) != 0) {
                throw std::out_of_range(
                    "time_as_string: timestamp out of range" );
            }
#else
            if (gmtime_r( &temptime, &uttime ) == nullptr) {
                throw std::out_of_range(
                    "time_as_string: timestamp out of range" );
            }
#endif
            char holder[ 64 ];
            std::snprintf( holder, sizeof( holder ),
                           "%04d-%02d-%02dT%02d:%02d:%02d.%03lldZ",
                           uttime.tm_year + 1900, uttime.tm_mon + 1,
                           uttime.tm_mday, uttime.tm_hour, uttime.tm_min,
                           uttime.tm_sec, static_cast<long long>( ms ) );
            return std::string { holder };
        }

        /**
         * @brief Converts all characters in a string to lowercase using
         *        @c std::tolower.
         * @param s String to convert.
         * @return Lowercase copy of @p s.
         */
        // Taken from https://en.cppreference.com/w/cpp/string/byte/tolower
        inline std::string to_lower( std::string s ) {
            std::transform(
                s.begin(), s.end(), s.begin(),
                []( unsigned char c ) { return static_cast<char>(std::tolower( c )); } );
            return s;
        }

        /**
         * @brief Converts all characters in a string to uppercase using
         *        @c std::toupper.
         * @param s String to convert.
         * @return Uppercase copy of @p s.
         */
        // Taken from https://en.cppreference.com/w/cpp/string/byte/tolower
        inline std::string to_upper( std::string s ) {
            std::transform(
                s.begin(), s.end(), s.begin(),
                []( unsigned char c ) { return static_cast<char>(std::toupper( c )); } );
            return s;
        }

        /**
         * @brief Checks whether two strings are at least @p n characters long
         *        and identical in their first @p n characters.
         * @param s1 First string to compare.
         * @param s2 Second string to compare.
         * @param n Number of leading characters to compare.
         * @return @c true if both strings have length @c >= @p n and share the
         *         same @p n-character prefix, @c false otherwise.
         */
        inline bool equals_up_to( std::string_view s1, std::string_view s2,
                                  size_t n ) {
            return s1.size() >= n && s2.size() >= n
                && s1.substr( 0, n ) == s2.substr( 0, n );
        }

        /**
         * @brief Formats a floating-point value compactly in fixed or
         *        scientific notation depending on its magnitude.
         *
         * Uses fixed-point notation when the magnitude fits within
         * @p maxdigits digits, and switches to scientific notation for very
         * large or very small magnitudes. Non-finite values are formatted
         * directly via @c std::ostringstream.
         *
         * @param d Floating-point value to format.
         * @param maxdigits Maximum digit threshold before switching to
         *        scientific notation (defaults to @c 5).
         * @return Formatted string representation of @p d.
         */
        inline std::string smart_decimal( double d, int maxdigits = 5 ) {
            if (d == 0.0) {
                return "0";
            }
            std::ostringstream oss;
            if (!std::isfinite( d )) {
                oss << d;
                return oss.str();
            }

            const double logd = std::log10( std::abs( d ) );
            if (logd >= static_cast<double>( maxdigits )) {
                const int sig = NCPA::math::sigfigs( d );
                oss << std::scientific
                    << std::setprecision( std::max( 0, sig - 1 ) );
            } else if (logd >= 0.0) {
                const int decplac = NCPA::math::decimal_places( d );
                oss << std::fixed
                    << std::setprecision(
                           std::max( 0, std::min( decplac, maxdigits - 1 ) ) );
            } else if (-logd > static_cast<double>( maxdigits - 1 )) {
                const int sig = NCPA::math::sigfigs( d );
                oss << std::scientific
                    << std::setprecision(
                           std::max( 0, std::min( sig - 1, maxdigits - 1 ) ) );
            } else {
                const int places
                    = std::min( maxdigits, NCPA::math::decimal_places( d, 15 ) );
                oss << std::fixed << std::setprecision( std::max( 0, places ) );
            }

            oss << d;
            return oss.str();
        }

        /**
         * @brief Checks whether string @p s1 begins with prefix @p s2.
         * @param s1 String to inspect.
         * @param s2 Prefix to test for.
         * @return @c true if @p s1 starts with @p s2, @c false otherwise.
         */
        inline bool starts_with( std::string_view s1, std::string_view s2 ) {
#if __cplusplus >= 202002L
            return s1.starts_with( s2 );
#else
            return s1.size() >= s2.size()
                && s1.compare( 0, s2.size(), s2 ) == 0;
#endif
        }

        /**
         * @brief Checks whether string @p s1 ends with suffix @p s2.
         * @param s1 String to inspect.
         * @param s2 Suffix to test for.
         * @return @c true if @p s1 ends with @p s2, @c false otherwise.
         */
        inline bool ends_with( std::string_view s1, std::string_view s2 ) {
#if __cplusplus >= 202002L
            return s1.ends_with( s2 );
#else
            return s1.size() >= s2.size()
                && s1.compare( s1.size() - s2.size(), s2.size(), s2 ) == 0;
#endif
        }
    }  // namespace strings
}  // namespace NCPA

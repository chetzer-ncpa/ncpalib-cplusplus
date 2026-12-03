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
    namespace strings {

        inline constexpr std::string_view WHITESPACE           = " \t\n\r\f\v";
        inline constexpr std::string_view NEWLINE_REGEX_STRING = R"(\r?\n)";
        inline const std::regex NEWLINE_REGEX { std::string {
            NEWLINE_REGEX_STRING } };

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

        template<typename T>
        std::string to_string_indexed( const std::vector<T>& v ) {
            std::ostringstream oss;
            for (size_t i = 0; i < v.size(); ++i) {
                oss << i << ": " << v[ i ] << '\n';
            }

            return oss.str();
        }

        /**
        Removes leading and trailing whitespace from a string, using
        specified whitespace characters.
        @brief Removes leading and trailing whitespace from a string.
        @param str The original string to deblank.
        @param whitespace A string containing all characters to treat as
        whitespace
        @returns The original string with leading and trailing whitespace
        removed.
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
        Splits a string into tokens using supplied delimiter characters.
        Similar to the Perl split() function.
        @brief Breaks a string into tokens using delimiter characters.
        @param input The string to split.
        @param delimiters The delimiter characters.  Defaults to whitespace.
        @returns A vector of the string tokens.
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
        Converts a numerical time to its equivalent time string in the
        format yyyy-mm-ddThh:mm:ss.mmmZ
        @brief Returns a human-readable time from an epoch time.
        @param d The time to print, as an epoch time_t value.
        @returns The string representation of the time.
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

        // Taken from https://en.cppreference.com/w/cpp/string/byte/tolower
        inline std::string to_lower( std::string s ) {
            std::transform(
                s.begin(), s.end(), s.begin(),
                []( unsigned char c ) { return static_cast<char>(std::tolower( c )); } );
            return s;
        }

        // Taken from https://en.cppreference.com/w/cpp/string/byte/tolower
        inline std::string to_upper( std::string s ) {
            std::transform(
                s.begin(), s.end(), s.begin(),
                []( unsigned char c ) { return static_cast<char>(std::toupper( c )); } );
            return s;
        }

        inline bool equals_up_to( std::string_view s1, std::string_view s2,
                                  size_t n ) {
            return s1.size() >= n && s2.size() >= n
                && s1.substr( 0, n ) == s2.substr( 0, n );
        }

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

        inline bool starts_with( std::string_view s1, std::string_view s2 ) {
#if __cplusplus >= 202002L
            return s1.starts_with( s2 );
#else
            return s1.size() >= s2.size()
                && s1.compare( 0, s2.size(), s2 ) == 0;
#endif
        }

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

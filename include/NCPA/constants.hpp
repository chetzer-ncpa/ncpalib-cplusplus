/**
 * @file constants.hpp
 * @author Claus Hetzer
 * @date April 16, 2026
 * @version 1.0.0
 * @brief Header file providing templates and expressions for useful constants
 */

#pragma once

#include "NCPA/types.hpp"

#include <cmath>
#include <complex>
#include <type_traits>

namespace NCPA {
    namespace constants {
        using NCPA::types::is_complex_v;
        using NCPA::types::always_false_v;

        /**
         * @brief Pi to double precision.
         *
         * Useful for DOUBLE_EQ unit tests and other uses requiring double
         * precision
         */
        // inline constexpr double PI
        //     = 3.1415926535897932384626433832795028841971693993751058209749445923078164062;
        template<typename T = double>
        inline constexpr T pi_v = static_cast<T>(
            3.1415926535897932384626433832795028841971693993751058209749445923078164062L );

        /**
         * @brief Euler-Mascheroni constant to double precision.
         *
         * Useful for DOUBLE_EQ unit tests and other uses requiring double
         * precision
         */
        // inline constexpr double EGAMMA
        //     = 0.57721566490153286060651209008240243104215933593992;
        template<typename T = double>
        inline constexpr T egamma_v = static_cast<T>(
            0.57721566490153286060651209008240243104215933593992L );

        /**
         * @brief Convenience constant for I.
         */
        // inline constexpr std::complex<double> I
        //     = std::complex<double>( 0.0, 1.0 );
        template<typename T = double>
        inline constexpr std::complex<T> i_v = { T { 0 }, T { 1 } };

        /**
         * @brief Returns zero as the specified type.
         * @tparam T The type to return.  Must be arithmetic or complex.
         * @return The value 0, static_cast to the correct type (if arithmetic)
         * or constructed (if complex).
         */
        template<typename T>
        constexpr T zero() {
            if constexpr (std::is_arithmetic_v<T>) {
                return T { 0 };
            } else if constexpr (is_complex_v<T>) {
                return T { 0, 0 };
            } else {
                static_assert(
                    always_false_v<T>,
                    "zero<T>() requires an arithmetic or complex type" );
            }
        }

        /**
         * @brief Returns one as the specified type.
         * @tparam T The type to return.  Must be arithmetic or complex.
         * @return The value 1, static_cast to the correct type (if arithmetic)
         *      or constructed (if complex).
         */
        template<typename T>
        constexpr T one() {
            if constexpr (std::is_arithmetic_v<T>) {
                return T { 1 };
            } else if constexpr (is_complex_v<T>) {
                return T { 1, 0 };
            } else {
                static_assert(
                    always_false_v<T>,
                    "one<T>() requires an arithmetic or complex type" );
            }
        }

        /**
         * @brief Determines if a value evaluates to zero.
         * @tparam T The type to check.  Must be arithmetic or complex.
         * @param val The value to evaluate against zero.
         * @return true if the value evaluates to zero, false otherwise.
         */
        template<typename T>
        [[nodiscard]]
        bool is_zero( T val ) {
            if constexpr (std::is_floating_point_v<T>) {
                return std::fpclassify( val ) == FP_ZERO;
            } else if constexpr (std::is_integral_v<T>) {
                return val == 0;
            } else if constexpr (is_complex_v<T>) {
                return is_zero( val.real() ) && is_zero( val.imag() );
            } else {
                static_assert(
                    always_false_v<T>,
                    "is_zero<T>() requires an arithmetic or complex type" );
            }
        }

        /**
         * @brief Sets a variable to zero if its magnitude is less than a
         * tolerance value.
         *
         * This function zeros out floating-point values if their magnitude
         * is below a specified tolerance.  This is useful e.g. to deal with
         * calculations that may return insignificantly small, but still
         * nonzero, results that should be treated as zero.  Real and imaginary
         * parts of complex values are evaluated, and zeroed out, separately.
         *
         * @tparam T U The types of the variable and the tolerance.  If T is
         *      arithmetic, U defaults to T.  If T is complex, U defaults to
         *      double.
         * @param val A reference to the value to evaluate and potentially zero
         *      out.
         * @param tol The tolerance for the evaluation.
         * @return true if the value was zeroed out, false otherwise
         */
        template<typename T, typename U = T>
        bool zero_out( T& val, const U& tol ) {
            if constexpr (std::is_arithmetic_v<T>) {
                if (std::abs( val ) < std::abs( tol )) {
                    val = T { 0 };
                    return true;
                } else {
                    return false;
                }
            } else if constexpr (is_complex_v<T>) {
                using value_type = typename T::value_type;
                bool changed     = false;
                if (std::abs( val.real() ) < std::abs( tol )) {
                    val.real( value_type { 0 } );
                    changed = true;
                }
                if (std::abs( val.imag() ) < std::abs( tol )) {
                    val.imag( value_type { 0 } );
                    changed = true;
                }
                return changed;
            } else {
                static_assert(
                    always_false_v<T>,
                    "zero_out<T>() requires an arithmetic or complex type" );
            }
        }
    }  // namespace constants
}  // namespace NCPA

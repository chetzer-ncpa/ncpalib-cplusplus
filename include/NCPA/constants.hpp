/**
 * @file NCPA/constants.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Mathematical constant templates and numeric zero/one helpers.
 *
 * Provides templated mathematical constants (@ref NCPA::constants::pi_v,
 * @ref NCPA::constants::egamma_v, @ref NCPA::constants::i_v) along with
 * generic helper functions (@ref NCPA::constants::zero,
 * @ref NCPA::constants::one, @ref NCPA::constants::is_zero, and
 * @ref NCPA::constants::zero_out) that work uniformly across arithmetic and
 * @c std::complex types.
 *
 * @code{.cpp}
 * #include "NCPA/constants.hpp"
 * #include <complex>
 *
 * constexpr double two_pi = 2.0 * NCPA::constants::pi_v<double>;
 * constexpr auto imag_unit = NCPA::constants::i_v<double>;
 *
 * std::complex<double> val( 1e-16, 2.5 );
 * NCPA::constants::zero_out( val, 1e-12 ); // val becomes (0.0, 2.5)
 * @endcode
 */

#pragma once

#include "NCPA/types.hpp"

#include <cmath>
#include <complex>
#include <type_traits>

namespace NCPA {
    /**
     * @namespace NCPA::constants
     * @brief Templated mathematical constants and numeric identity utilities.
     */
    namespace constants {
        using NCPA::types::is_complex_v;
        using NCPA::types::always_false_v;

        /**
         * @brief Mathematical constant @f$\pi@f$ at the requested precision.
         *
         * Useful for floating-point computations and unit tests requiring
         * full precision for type @p T.
         *
         * @tparam T Floating-point type of the constant (defaults to
         *         @c double).
         */
        template<typename T = double>
        inline constexpr T pi_v = static_cast<T>(
            3.1415926535897932384626433832795028841971693993751058209749445923078164062L );

        [[deprecated( "Use pi_v<double>" )]]
        inline constexpr double PI = pi_v<double>;

        /**
         * @brief Euler-Mascheroni constant @f$\gamma@f$ at the requested
         *        precision.
         *
         * Useful for floating-point computations and unit tests requiring
         * full precision for type @p T.
         *
         * @tparam T Floating-point type of the constant (defaults to
         *         @c double).
         */
        template<typename T = double>
        inline constexpr T egamma_v = static_cast<T>(
            0.57721566490153286060651209008240243104215933593992L );

        [[deprecated( "Use egamma_v<double>" )]]
        inline constexpr double EGAMMA = egamma_v<double>;

        /**
         * @brief Imaginary unit @f$i = (0, 1)@f$ as @c std::complex<T>.
         * @tparam T Underlying scalar type of the complex constant (defaults
         *         to @c double).
         */
        template<typename T = double>
        inline constexpr std::complex<T> i_v = { T { 0 }, T { 1 } };

        [[deprecated( "Use i_v<double>" )]]
        inline constexpr std::complex<double> I = i_v<double>;

        /**
         * @brief Returns zero as the specified type.
         * @tparam T The type to return. Must be arithmetic or @c std::complex.
         * @return The value @c 0 constructed as type @p T.
         */
        template<typename T>
        [[nodiscard]]
        constexpr T zero() noexcept {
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
         * @tparam T The type to return. Must be arithmetic or @c std::complex.
         * @return The value @c 1 constructed as type @p T.
         */
        template<typename T>
        [[nodiscard]]
        constexpr T one() noexcept {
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
         * @tparam T The type to check. Must be arithmetic or @c std::complex.
         * @param val The value to evaluate against zero.
         * @return @c true if @p val evaluates to zero (both real and imaginary
         *         parts for complex types), @c false otherwise.
         */
        template<typename T>
        [[nodiscard]]
        constexpr bool is_zero( T val ) noexcept {
            if constexpr (std::is_arithmetic_v<T>) {
                return val == T { 0 };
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
         *        tolerance value.
         *
         * Zeros out values whose magnitude is strictly below the specified
         * tolerance. This is useful for cleaning up calculations that return
         * insignificantly small nonzero residuals. Real and imaginary parts of
         * complex values are evaluated and zeroed out independently.
         *
         * @tparam T Type of the variable to evaluate. Must be arithmetic or
         *         @c std::complex.
         * @tparam U Type of the tolerance (defaults to @c double).
         * @param val Reference to the value to evaluate and potentially zero
         *        out.
         * @param tol Tolerance threshold for the evaluation.
         * @return @c true if @p val (or either component of a complex @p val)
         *         was modified to zero, @c false otherwise.
         */
        template<typename T, typename U = double>
        bool zero_out( T& val, const U& tol ) {
            auto magnitude = []( const auto& x ) {
                using X = std::decay_t<decltype( x )>;
                if constexpr (std::is_unsigned_v<X>) {
                    return x;
                } else {
                    return std::abs( x );
                }
            };
            const auto tol_abs = magnitude( tol );

            if constexpr (std::is_arithmetic_v<T>) {
                if (!is_zero( val ) && magnitude( val ) < tol_abs) {
                    val = T { 0 };
                    return true;
                } else {
                    return false;
                }
            } else if constexpr (is_complex_v<T>) {
                using value_type = typename T::value_type;
                bool changed     = false;
                if (!is_zero( val.real() )
                    && magnitude( val.real() ) < tol_abs) {
                    val.real( value_type { 0 } );
                    changed = true;
                }
                if (!is_zero( val.imag() )
                    && magnitude( val.imag() ) < tol_abs) {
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

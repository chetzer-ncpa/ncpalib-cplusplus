/**
 * @file NCPA/configuration/Validators.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Predefined typed, unit-aware, container, enum, and filesystem
 *        validator factories for `NCPA::config::Parameter`.
 *
 * Provides factory functions in `NCPA::config::validators` that construct
 * `NCPA::config::Validation` instances with descriptive error messages and
 * concise constraint descriptions suitable for automatic help text:
 * - Comparisons (plain `T` or `NCPA::units::WithUnits<T>`):
 *   `equal_to`, `not_equal_to`, `greater_than`, `greater_than_or_equal`,
 *   `less_than`, `less_than_or_equal`, `in_range`, `is_positive`,
 *   `is_negative`, `is_nonnegative`, `is_zero`, `is_nonzero`
 * - Membership & enums: `one_of`, `not_one_of`, `is_valid_enum<E>`
 * - Strings & vectors: `non_empty`, `min_size`, `max_size`, `all_elements<T>`
 * - Filesystem: `file_exists`, `directory_exists`
 * - Units: `has_units`, `units_convertible_to`
 * - Custom predicates: `custom<T>`, `custom_result<T>`
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 *
 * using namespace NCPA::config;
 * using namespace NCPA::units;
 *
 * // Unit-aware scalar validation (converts parameter units before comparing):
 * Parameter alt( "altitude", 1.5, KILOMETERS );
 * alt.add_validation(
 *        validators::greater_than( WithUnits<double>( 500.0, METERS ) ) )
 *    .add_validation(
 *        validators::in_range( WithUnits<double>( 0.0, METERS ),
 *                              WithUnits<double>( 5000.0, METERS ) ) )
 *    .add_validation( validators::units_convertible_to( "m" ) );
 * bool ok = alt.is_valid();  // true (1500 m is in [500 m, 5000 m])
 *
 * // Vector element-wise validation:
 * Parameter depths( "depths", std::vector<double>{ 1.0, 2.0, 3.0 },
 *                   KILOMETERS );
 * depths.add_validation( validators::non_empty() )
 *       .add_validation( validators::all_elements<double>(
 *           validators::is_positive<double>() ) );
 *
 * // Custom typed predicate:
 * Parameter name( "output_prefix", "run1" );
 * name.add_validation( validators::custom<std::string>(
 *     []( const std::string& s ) { return s.find( ' ' ) == std::string::npos; },
 *     "must not contain spaces" ) );
 * @endcode
 */

/**
 * @namespace NCPA::config::validators
 * @brief Factory functions producing `NCPA::config::Validation` predicates.
 *
 * Includes scalar comparison validators (supporting both plain values and
 * `NCPA::units::WithUnits`), set-membership and enum validators, string/vector
 * size and element-wise validators, filesystem existence checks, unit
 * compatibility checks, and custom typed predicate wrappers.
 */
#pragma once

#include "NCPA/configuration/Parameter.hpp"
#include "NCPA/configuration/Validation.hpp"
#include "NCPA/math.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/units.hpp"

#include <algorithm>
#include <filesystem>
#include <functional>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace config {
        namespace validators {

            namespace details {
                template<typename T>
                std::string format_value( const T& val ) {
                    if constexpr (std::is_same_v<T, std::string>) {
                        return "\"" + val + "\"";
                    } else if constexpr (std::is_same_v<T, std::string_view>) {
                        return "\"" + std::string( val ) + "\"";
                    } else if constexpr (std::is_same_v<T, bool>) {
                        return val ? "true" : "false";
                    } else if constexpr (std::is_enum_v<T>) {
                        return enum_to_string( val );
                    } else if constexpr (std::is_arithmetic_v<T>) {
                        return NCPA::strings::smart_decimal( val );
                    } else if constexpr (NCPA::types::has_units_v<T>) {
                        std::string s = format_value( val.get() );
                        if (val.has_units()) {
                            s += " " + val.get_units()->to_string();
                        }
                        return s;
                    } else {
                        std::ostringstream oss;
                        oss << val;
                        return oss.str();
                    }
                }

                inline std::string param_label( const Parameter& p ) {
                    return p.tag().empty() ? std::string( "Parameter" )
                                           : ( "Parameter \"" + p.tag() + "\"" );
                }

                template<typename T>
                T extract_comparable( const Parameter& p,
                                      const NCPA::units::Unit *target_units ) {
                    if (target_units != nullptr) {
                        if (!p.has_units()) {
                            throw NCPA::units::UnitsNotSet(
                                param_label( p )
                                + " has no units; expected units convertible "
                                  "to "
                                + target_units->to_string() );
                        }
                        auto wu = p.as_with_units<T>();
                        return wu.get_as( *target_units );
                    }
                    return p.as<T>();
                }
            }  // namespace details

            /**
             * @brief Creates a `Validation` from a typed boolean predicate.
             * @tparam T Parameter value type extracted via `Parameter::as<T>()`.
             * @tparam Pred Callable taking `const T&` and returning `bool`.
             * @param pred Predicate returning `true` when the value is valid.
             * @param message Failure message appended to the parameter label on failure.
             * @param description Concise constraint description for help text (defaults to `message`).
             * @return Configured `Validation` object.
             */
            template<typename T, typename Pred>
            Validation custom( Pred pred, std::string message,
                               std::string description = "" ) {
                if (description.empty()) {
                    description = message;
                }
                return Validation(
                    [ pred = std::move( pred ),
                      message = std::move( message ) ](
                        const Parameter& p ) -> ValidationResult {
                        try {
                            if (pred( p.as<T>() )) {
                                return ValidationResult::pass();
                            }
                            return ValidationResult::fail(
                                details::param_label( p ) + ": " + message );
                        } catch (const std::exception& e) {
                            return ValidationResult::fail(
                                details::param_label( p )
                                + " validation error: " + e.what() );
                        }
                    },
                    std::move( description ) );
            }

            /**
             * @brief Creates a `Validation` from a typed callable returning a `ValidationResult`.
             * @tparam T Parameter value type extracted via `Parameter::as<T>()`.
             * @tparam Fn Callable taking `const T&` and returning `ValidationResult`.
             * @param fn Validation function returning a detailed `ValidationResult`.
             * @param description Optional concise constraint description for help text.
             * @return Configured `Validation` object.
             */
            template<typename T, typename Fn>
            Validation custom_result( Fn fn, std::string description = "" ) {
                return Validation(
                    [ fn = std::move( fn ) ](
                        const Parameter& p ) -> ValidationResult {
                        try {
                            return fn( p.as<T>() );
                        } catch (const std::exception& e) {
                            return ValidationResult::fail(
                                details::param_label( p )
                                + " validation error: " + e.what() );
                        }
                    },
                    std::move( description ) );
            }

            /**
             * @brief Creates a validator checking equality against `target` (plain or `WithUnits<T>`).
             *
             * Uses `NCPA::math::equals` for floating-point and complex values and
             * converts units automatically when `target` is a `WithUnits` object.
             *
             * @tparam T Target value type or `NCPA::units::WithUnits<Inner>`.
             * @param target Expected value.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation equal_to( T target, std::string message = "" ) {
                std::string desc = "== " + details::format_value( target );
                if (message.empty()) {
                    message = "must be equal to "
                            + details::format_value( target );
                }
                if constexpr (NCPA::types::has_units_v<T>) {
                    using Inner = typename T::value_type;
                    return Validation(
                        [ target = std::move( target ),
                          message = std::move( message ) ](
                            const Parameter& p ) -> ValidationResult {
                            try {
                                Inner v = details::extract_comparable<Inner>(
                                    p, target.get_units() );
                                bool ok = false;
                                if constexpr (std::is_floating_point_v<Inner>
                                              || NCPA::types::is_complex_v<
                                                  Inner>) {
                                    ok = NCPA::math::equals( v, target.get() );
                                } else {
                                    ok = ( v == target.get() );
                                }
                                return ok ? ValidationResult::pass()
                                          : ValidationResult::fail(
                                              details::param_label( p ) + ": "
                                              + message );
                            } catch (const std::exception& e) {
                                return ValidationResult::fail(
                                    details::param_label( p )
                                    + " validation error: " + e.what() );
                            }
                        },
                        std::move( desc ) );
                } else {
                    return custom<T>(
                        [ target = std::move( target ) ]( const T& v ) {
                            if constexpr (std::is_floating_point_v<T>
                                          || NCPA::types::is_complex_v<T>) {
                                return NCPA::math::equals( v, target );
                            } else {
                                return v == target;
                            }
                        },
                        std::move( message ), std::move( desc ) );
                }
            }

            /**
             * @brief Creates a validator checking inequality against `target` (plain or `WithUnits<T>`).
             * @tparam T Disallowed value type or `NCPA::units::WithUnits<Inner>`.
             * @param target Value the parameter must not equal.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation not_equal_to( T target, std::string message = "" ) {
                std::string desc = "!= " + details::format_value( target );
                if (message.empty()) {
                    message = "must not be equal to "
                            + details::format_value( target );
                }
                if constexpr (NCPA::types::has_units_v<T>) {
                    using Inner = typename T::value_type;
                    return Validation(
                        [ target = std::move( target ),
                          message = std::move( message ) ](
                            const Parameter& p ) -> ValidationResult {
                            try {
                                Inner v = details::extract_comparable<Inner>(
                                    p, target.get_units() );
                                bool eq = false;
                                if constexpr (std::is_floating_point_v<Inner>
                                              || NCPA::types::is_complex_v<
                                                  Inner>) {
                                    eq = NCPA::math::equals( v, target.get() );
                                } else {
                                    eq = ( v == target.get() );
                                }
                                return !eq ? ValidationResult::pass()
                                           : ValidationResult::fail(
                                               details::param_label( p ) + ": "
                                               + message );
                            } catch (const std::exception& e) {
                                return ValidationResult::fail(
                                    details::param_label( p )
                                    + " validation error: " + e.what() );
                            }
                        },
                        std::move( desc ) );
                } else {
                    return custom<T>(
                        [ target = std::move( target ) ]( const T& v ) {
                            if constexpr (std::is_floating_point_v<T>
                                          || NCPA::types::is_complex_v<T>) {
                                return !NCPA::math::equals( v, target );
                            } else {
                                return v != target;
                            }
                        },
                        std::move( message ), std::move( desc ) );
                }
            }

            /**
             * @brief Creates a validator checking that a parameter is strictly greater than `bound`.
             * @tparam T Bound type or `NCPA::units::WithUnits<Inner>`.
             * @param bound Exclusive lower bound.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation greater_than( T bound, std::string message = "" ) {
                std::string desc = "> " + details::format_value( bound );
                if (message.empty()) {
                    message = "must be greater than "
                            + details::format_value( bound );
                }
                if constexpr (NCPA::types::has_units_v<T>) {
                    using Inner = typename T::value_type;
                    return Validation(
                        [ bound = std::move( bound ),
                          message = std::move( message ) ](
                            const Parameter& p ) -> ValidationResult {
                            try {
                                Inner v = details::extract_comparable<Inner>(
                                    p, bound.get_units() );
                                return v > bound.get()
                                         ? ValidationResult::pass()
                                         : ValidationResult::fail(
                                             details::param_label( p ) + ": "
                                             + message );
                            } catch (const std::exception& e) {
                                return ValidationResult::fail(
                                    details::param_label( p )
                                    + " validation error: " + e.what() );
                            }
                        },
                        std::move( desc ) );
                } else {
                    return custom<T>(
                        [ bound = std::move( bound ) ]( const T& v ) {
                            return v > bound;
                        },
                        std::move( message ), std::move( desc ) );
                }
            }

            /**
             * @brief Creates a validator checking that a parameter is greater than or equal to `bound`.
             * @tparam T Bound type or `NCPA::units::WithUnits<Inner>`.
             * @param bound Inclusive lower bound.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation greater_than_or_equal( T bound,
                                              std::string message = "" ) {
                std::string desc = ">= " + details::format_value( bound );
                if (message.empty()) {
                    message = "must be greater than or equal to "
                            + details::format_value( bound );
                }
                if constexpr (NCPA::types::has_units_v<T>) {
                    using Inner = typename T::value_type;
                    return Validation(
                        [ bound = std::move( bound ),
                          message = std::move( message ) ](
                            const Parameter& p ) -> ValidationResult {
                            try {
                                Inner v = details::extract_comparable<Inner>(
                                    p, bound.get_units() );
                                return v >= bound.get()
                                         ? ValidationResult::pass()
                                         : ValidationResult::fail(
                                             details::param_label( p ) + ": "
                                             + message );
                            } catch (const std::exception& e) {
                                return ValidationResult::fail(
                                    details::param_label( p )
                                    + " validation error: " + e.what() );
                            }
                        },
                        std::move( desc ) );
                } else {
                    return custom<T>(
                        [ bound = std::move( bound ) ]( const T& v ) {
                            return v >= bound;
                        },
                        std::move( message ), std::move( desc ) );
                }
            }

            /**
             * @brief Creates a validator checking that a parameter is strictly less than `bound`.
             * @tparam T Bound type or `NCPA::units::WithUnits<Inner>`.
             * @param bound Exclusive upper bound.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation less_than( T bound, std::string message = "" ) {
                std::string desc = "< " + details::format_value( bound );
                if (message.empty()) {
                    message = "must be less than "
                            + details::format_value( bound );
                }
                if constexpr (NCPA::types::has_units_v<T>) {
                    using Inner = typename T::value_type;
                    return Validation(
                        [ bound = std::move( bound ),
                          message = std::move( message ) ](
                            const Parameter& p ) -> ValidationResult {
                            try {
                                Inner v = details::extract_comparable<Inner>(
                                    p, bound.get_units() );
                                return v < bound.get()
                                         ? ValidationResult::pass()
                                         : ValidationResult::fail(
                                             details::param_label( p ) + ": "
                                             + message );
                            } catch (const std::exception& e) {
                                return ValidationResult::fail(
                                    details::param_label( p )
                                    + " validation error: " + e.what() );
                            }
                        },
                        std::move( desc ) );
                } else {
                    return custom<T>(
                        [ bound = std::move( bound ) ]( const T& v ) {
                            return v < bound;
                        },
                        std::move( message ), std::move( desc ) );
                }
            }

            /**
             * @brief Creates a validator checking that a parameter is less than or equal to `bound`.
             * @tparam T Bound type or `NCPA::units::WithUnits<Inner>`.
             * @param bound Inclusive upper bound.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation less_than_or_equal( T bound,
                                           std::string message = "" ) {
                std::string desc = "<= " + details::format_value( bound );
                if (message.empty()) {
                    message = "must be less than or equal to "
                            + details::format_value( bound );
                }
                if constexpr (NCPA::types::has_units_v<T>) {
                    using Inner = typename T::value_type;
                    return Validation(
                        [ bound = std::move( bound ),
                          message = std::move( message ) ](
                            const Parameter& p ) -> ValidationResult {
                            try {
                                Inner v = details::extract_comparable<Inner>(
                                    p, bound.get_units() );
                                return v <= bound.get()
                                         ? ValidationResult::pass()
                                         : ValidationResult::fail(
                                             details::param_label( p ) + ": "
                                             + message );
                            } catch (const std::exception& e) {
                                return ValidationResult::fail(
                                    details::param_label( p )
                                    + " validation error: " + e.what() );
                            }
                        },
                        std::move( desc ) );
                } else {
                    return custom<T>(
                        [ bound = std::move( bound ) ]( const T& v ) {
                            return v <= bound;
                        },
                        std::move( message ), std::move( desc ) );
                }
            }

            /**
             * @brief Creates a validator checking that a parameter falls within `[lo, hi]` or `(lo, hi)`.
             * @tparam T Bound type or `NCPA::units::WithUnits<Inner>`.
             * @param lo Lower bound.
             * @param hi Upper bound.
             * @param inclusive If `true`, endpoints are included (`[lo, hi]`); if `false`, excluded (`(lo, hi)`).
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation in_range( T lo, T hi, bool inclusive = true,
                                 std::string message = "" ) {
                std::string desc = ( inclusive ? "[" : "(" )
                                 + details::format_value( lo ) + ", "
                                 + details::format_value( hi )
                                 + ( inclusive ? "]" : ")" );
                if (message.empty()) {
                    message = "must be in range " + desc;
                }
                if constexpr (NCPA::types::has_units_v<T>) {
                    using Inner = typename T::value_type;
                    return Validation(
                        [ lo = std::move( lo ), hi = std::move( hi ),
                          inclusive, message = std::move( message ) ](
                            const Parameter& p ) -> ValidationResult {
                            try {
                                Inner v_lo = details::extract_comparable<Inner>(
                                    p, lo.get_units() );
                                Inner v_hi = details::extract_comparable<Inner>(
                                    p, hi.get_units() );
                                bool ok = inclusive
                                            ? ( v_lo >= lo.get()
                                                && v_hi <= hi.get() )
                                            : ( v_lo > lo.get()
                                                && v_hi < hi.get() );
                                return ok ? ValidationResult::pass()
                                          : ValidationResult::fail(
                                              details::param_label( p ) + ": "
                                              + message );
                            } catch (const std::exception& e) {
                                return ValidationResult::fail(
                                    details::param_label( p )
                                    + " validation error: " + e.what() );
                            }
                        },
                        std::move( desc ) );
                } else {
                    return custom<T>(
                        [ lo = std::move( lo ), hi = std::move( hi ),
                          inclusive ]( const T& v ) {
                            return inclusive ? ( v >= lo && v <= hi )
                                             : ( v > lo && v < hi );
                        },
                        std::move( message ), std::move( desc ) );
                }
            }

            /**
             * @brief Creates a validator checking that a parameter is strictly greater than zero.
             * @tparam T Numeric comparison type (defaults to `double`).
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T = double>
            Validation is_positive( std::string message = "" ) {
                return greater_than<T>(
                    T { 0 },
                    message.empty() ? "must be positive" : std::move( message ) );
            }

            /**
             * @brief Creates a validator checking that a parameter is strictly less than zero.
             * @tparam T Numeric comparison type (defaults to `double`).
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T = double>
            Validation is_negative( std::string message = "" ) {
                return less_than<T>(
                    T { 0 },
                    message.empty() ? "must be negative" : std::move( message ) );
            }

            /**
             * @brief Creates a validator checking that a parameter is greater than or equal to zero.
             * @tparam T Numeric comparison type (defaults to `double`).
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T = double>
            Validation is_nonnegative( std::string message = "" ) {
                return greater_than_or_equal<T>(
                    T { 0 }, message.empty() ? "must be non-negative"
                                             : std::move( message ) );
            }

            /**
             * @brief Creates a validator checking that a parameter equals zero.
             * @tparam T Numeric comparison type (defaults to `double`).
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T = double>
            Validation is_zero( std::string message = "" ) {
                return equal_to<T>(
                    T { 0 },
                    message.empty() ? "must be zero" : std::move( message ) );
            }

            /**
             * @brief Creates a validator checking that a parameter is not equal to zero.
             * @tparam T Numeric comparison type (defaults to `double`).
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T = double>
            Validation is_nonzero( std::string message = "" ) {
                return not_equal_to<T>(
                    T { 0 }, message.empty() ? "must be nonzero"
                                             : std::move( message ) );
            }

            /**
             * @brief Creates a validator checking that a parameter matches one of the allowed values.
             * @tparam T Value type compared via `operator==`.
             * @param allowed List of permitted values.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation one_of( std::vector<T> allowed,
                               std::string message = "" ) {
                std::string list;
                for (size_t i = 0; i < allowed.size(); ++i) {
                    if (i > 0) {
                        list += ", ";
                    }
                    list += details::format_value( allowed[ i ] );
                }
                std::string desc = "one of {" + list + "}";
                if (message.empty()) {
                    message = "must be " + desc;
                }
                return custom<T>(
                    [ allowed = std::move( allowed ) ]( const T& v ) {
                        return std::find( allowed.begin(), allowed.end(), v )
                            != allowed.end();
                    },
                    std::move( message ), std::move( desc ) );
            }

            /**
             * @brief Creates a validator checking that a parameter is not in `disallowed`.
             * @tparam T Value type compared via `operator==`.
             * @param disallowed List of forbidden values.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            template<typename T>
            Validation not_one_of( std::vector<T> disallowed,
                                   std::string message = "" ) {
                std::string list;
                for (size_t i = 0; i < disallowed.size(); ++i) {
                    if (i > 0) {
                        list += ", ";
                    }
                    list += details::format_value( disallowed[ i ] );
                }
                std::string desc = "not one of {" + list + "}";
                if (message.empty()) {
                    message = "must be " + desc;
                }
                return custom<T>(
                    [ disallowed = std::move( disallowed ) ]( const T& v ) {
                        return std::find( disallowed.begin(), disallowed.end(),
                                          v )
                            == disallowed.end();
                    },
                    std::move( message ), std::move( desc ) );
            }

            /**
             * @brief Creates a validator checking that an enum parameter is listed in `EnumMapping<E>`.
             * @tparam E Enumeration type specializing `EnumMapping<E>`.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object whose description lists all valid enum names.
             */
            template<typename E>
            std::enable_if_t<std::is_enum_v<E> && has_enum_mapping_v<E>,
                             Validation>
            is_valid_enum( std::string message = "" ) {
                auto names = enum_names<E>();
                std::string list = NCPA::strings::join( names, ", " );
                std::string desc = "one of {" + list + "}";
                if (message.empty()) {
                    message = "must be " + desc;
                }
                return custom<E>(
                    []( E v ) { return is_valid_enum_value<E>( v ); },
                    std::move( message ), std::move( desc ) );
            }

            /**
             * @brief Creates a validator checking that a vector or string parameter is non-empty.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            inline Validation non_empty( std::string message = "" ) {
                if (message.empty()) {
                    message = "must not be empty";
                }
                return Validation(
                    [ message = std::move( message ) ](
                        const Parameter& p ) -> ValidationResult {
                        if (p.is_vector()) {
                            return p.size() > 0
                                     ? ValidationResult::pass()
                                     : ValidationResult::fail(
                                         details::param_label( p ) + ": "
                                         + message );
                        }
                        try {
                            return !p.as<std::string>().empty()
                                     ? ValidationResult::pass()
                                     : ValidationResult::fail(
                                         details::param_label( p ) + ": "
                                         + message );
                        } catch (const std::exception& e) {
                            return ValidationResult::fail(
                                details::param_label( p )
                                + " validation error: " + e.what() );
                        }
                    },
                    "non-empty" );
            }

            /**
             * @brief Creates a validator checking that `Parameter::size()` is at least `n`.
             * @param n Minimum required number of elements.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            inline Validation min_size( size_t n, std::string message = "" ) {
                std::string desc = "size >= " + std::to_string( n );
                if (message.empty()) {
                    message = "must have at least " + std::to_string( n )
                            + " element(s)";
                }
                return Validation(
                    [ n, message = std::move( message ) ](
                        const Parameter& p ) -> ValidationResult {
                        return p.size() >= n
                                 ? ValidationResult::pass()
                                 : ValidationResult::fail(
                                     details::param_label( p ) + ": "
                                     + message );
                    },
                    std::move( desc ) );
            }

            /**
             * @brief Creates a validator checking that `Parameter::size()` is at most `n`.
             * @param n Maximum permitted number of elements.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            inline Validation max_size( size_t n, std::string message = "" ) {
                std::string desc = "size <= " + std::to_string( n );
                if (message.empty()) {
                    message = "must have at most " + std::to_string( n )
                            + " element(s)";
                }
                return Validation(
                    [ n, message = std::move( message ) ](
                        const Parameter& p ) -> ValidationResult {
                        return p.size() <= n
                                 ? ValidationResult::pass()
                                 : ValidationResult::fail(
                                     details::param_label( p ) + ": "
                                     + message );
                    },
                    std::move( desc ) );
            }

            /**
             * @brief Lifts an element-level `Validation` to validate every element of a vector parameter.
             *
             * Each element is wrapped in a temporary `Parameter` inheriting the
             * parent vector's units (when supported) and tagged `<tag>[<i>]`.
             *
             * @tparam Elem Element type extracted via `Parameter::as<std::vector<Elem>>()`.
             * @param elem_validator Validation applied to each element.
             * @return Configured `Validation` object.
             */
            template<typename Elem>
            Validation all_elements( Validation elem_validator ) {
                std::string desc
                    = elem_validator.description().empty()
                        ? std::string( "all elements valid" )
                        : ( "all elements: " + elem_validator.description() );
                return Validation(
                    [ elem_validator = std::move( elem_validator ) ](
                        const Parameter& p ) -> ValidationResult {
                        try {
                            auto vec = p.as<std::vector<Elem>>();
                            ValidationResult res = ValidationResult::pass();
                            for (size_t i = 0; i < vec.size(); ++i) {
                                Parameter elem_param;
                                elem_param.set_tag(
                                    ( p.tag().empty() ? std::string( "element" )
                                                      : p.tag() )
                                    + "[" + std::to_string( i ) + "]" );
                                if (p.has_units()
                                    && NCPA::units::supports_units_v<Elem>) {
                                    elem_param.set( vec[ i ], p.units() );
                                } else {
                                    elem_param.set( vec[ i ] );
                                }
                                res.merge( elem_validator.test( elem_param ) );
                            }
                            return res;
                        } catch (const std::exception& e) {
                            return ValidationResult::fail(
                                details::param_label( p )
                                + " validation error: " + e.what() );
                        }
                    },
                    std::move( desc ) );
            }

            /**
             * @brief Creates a validator checking that a string path refers to an existing regular file.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            inline Validation file_exists( std::string message = "" ) {
                if (message.empty()) {
                    message = "must be an existing file";
                }
                return custom<std::string>(
                    []( const std::string& path ) {
                        std::error_code ec;
                        return std::filesystem::is_regular_file( path, ec );
                    },
                    std::move( message ), "existing file" );
            }

            /**
             * @brief Creates a validator checking that a string path refers to an existing directory.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            inline Validation directory_exists( std::string message = "" ) {
                if (message.empty()) {
                    message = "must be an existing directory";
                }
                return custom<std::string>(
                    []( const std::string& path ) {
                        std::error_code ec;
                        return std::filesystem::is_directory( path, ec );
                    },
                    std::move( message ), "existing directory" );
            }

            /**
             * @brief Creates a validator checking that a parameter has physical units attached.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            inline Validation has_units( std::string message = "" ) {
                if (message.empty()) {
                    message = "must have units set";
                }
                return Validation(
                    [ message = std::move( message ) ](
                        const Parameter& p ) -> ValidationResult {
                        return p.has_units()
                                 ? ValidationResult::pass()
                                 : ValidationResult::fail(
                                     details::param_label( p ) + ": "
                                     + message );
                    },
                    "has units" );
            }

            /**
             * @brief Creates a validator checking that a parameter has units convertible to `target`.
             * @param target Reference unit to check dimensional compatibility against.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             */
            inline Validation units_convertible_to(
                const NCPA::units::Unit& target, std::string message = "" ) {
                std::string desc
                    = "units convertible to " + target.to_string();
                if (message.empty()) {
                    message = "must have " + desc;
                }
                return Validation(
                    [ target_ptr = &target, message = std::move( message ) ](
                        const Parameter& p ) -> ValidationResult {
                        if (!p.has_units()) {
                            return ValidationResult::fail(
                                details::param_label( p ) + ": " + message );
                        }
                        return p.units()->is_convertible_to( *target_ptr )
                                 ? ValidationResult::pass()
                                 : ValidationResult::fail(
                                     details::param_label( p ) + ": "
                                     + message );
                    },
                    std::move( desc ) );
            }

            /**
             * @brief Creates a validator checking that a parameter has units convertible to the unit named by `target`.
             * @param target Unit string parsed via `NCPA::units::Units::from_string()`.
             * @param message Optional custom failure message.
             * @return Configured `Validation` object.
             * @throws std::out_of_range If `target` is not a recognized unit string.
             */
            inline Validation units_convertible_to(
                std::string_view target, std::string message = "" ) {
                return units_convertible_to(
                    *NCPA::units::Units::from_string( target ),
                    std::move( message ) );
            }

        }  // namespace validators
    }  // namespace config
}  // namespace NCPA

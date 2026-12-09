/**
 * @file NCPA/configuration/Validation.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Core validation result and predicate wrapper for `Parameter` objects.
 *
 * Defines `NCPA::config::ValidationResult` (pass/fail flag plus accumulated
 * error messages) and `NCPA::config::Validation` (a lightweight, copyable
 * callable wrapper around `std::function<ValidationResult(const Parameter&)>`
 * with an optional human-readable constraint description used by help text
 * generators).
 *
 * Multiple `Validation` objects can be attached to a `Parameter`; all attached
 * validations must pass for `Parameter::validate()` to succeed, and every
 * failing validation appends its message to the returned `ValidationResult`.
 *
 * @code{.cpp}
 * #include "NCPA/configuration/Parameter.hpp"
 * #include "NCPA/configuration/Validation.hpp"
 *
 * using namespace NCPA::config;
 *
 * // Define a custom Validation directly on a Parameter:
 * Validation even_check(
 *     []( const Parameter& p ) -> ValidationResult {
 *         int v = p.as<int>();
 *         return ( v % 2 == 0 )
 *             ? ValidationResult::pass()
 *             : ValidationResult::fail( p.tag() + " must be even" );
 *     },
 *     "even integer" );
 *
 * Parameter n( "n_points", 15 );
 * n.add_validation( even_check );
 *
 * ValidationResult res = n.validate();
 * if (!res) {
 *     std::cerr << res.summary() << '\n';
 * }
 * @endcode
 *
 * @see NCPA/configuration/Validators.hpp for ready-made typed and unit-aware
 *      validator factories.
 */
#pragma once

#include "NCPA/configuration/declarations.hpp"

#include <functional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace NCPA {
    namespace config {

        /**
         * @brief Outcome of running one or more parameter validations.
         *
         * Holds a boolean pass/fail status together with any failure messages
         * accumulated across all executed checks.
         */
        struct ValidationResult {
            bool passed = true;                ///< `true` if all checks passed, `false` otherwise.
            std::vector<std::string> messages; ///< Diagnostic messages collected from failed checks.

            /**
             * @brief Evaluates to `true` when validation passed.
             * @return Value of `passed`.
             */
            explicit operator bool() const noexcept { return passed; }

            /**
             * @brief Constructs a passing validation result with no messages.
             * @return A `ValidationResult` with `passed == true`.
             */
            static ValidationResult pass() {
                return ValidationResult { true, {} };
            }

            /**
             * @brief Constructs a failing validation result with a diagnostic message.
             * @param message Human-readable reason for the validation failure.
             * @return A `ValidationResult` with `passed == false` and `message` recorded.
             */
            static ValidationResult fail( std::string message ) {
                return ValidationResult { false, { std::move( message ) } };
            }

            /**
             * @brief Combines another `ValidationResult` into this one.
             *
             * If `other` failed, marks this result as failed and appends all of
             * `other.messages` to `messages`.
             *
             * @param other Another validation result to merge in.
             */
            void merge( const ValidationResult& other ) {
                if (!other.passed) {
                    passed = false;
                    messages.insert( messages.end(), other.messages.begin(),
                                     other.messages.end() );
                }
            }

            /**
             * @brief Joins all recorded failure messages into a single string.
             * @param sep Delimiter inserted between consecutive messages.
             * @return Concatenated summary string, or an empty string if `messages` is empty.
             */
            std::string summary( std::string_view sep = "; " ) const {
                if (messages.empty()) {
                    return "";
                }
                size_t total = ( messages.size() - 1 ) * sep.size();
                for (const auto& m : messages) {
                    total += m.size();
                }
                std::string out;
                out.reserve( total );
                for (size_t i = 0; i < messages.size(); ++i) {
                    if (i > 0) {
                        out.append( sep );
                    }
                    out.append( messages[ i ] );
                }
                return out;
            }
        };

        /**
         * @brief Copyable predicate wrapper for validating a `Parameter`.
         *
         * Wraps a callable taking `const Parameter&` and returning a
         * `ValidationResult`, along with a concise description string rendered
         * by `HelpFormatter` under option constraints.
         */
        class Validation {
            public:
                /** @brief Callable signature for a parameter validation check. */
                using check_fn
                    = std::function<ValidationResult( const Parameter& )>;

                /** @brief Default-constructs an empty (always-passing) validation. */
                Validation() = default;

                /**
                 * @brief Constructs a validation from a check callable and optional description.
                 * @param fn Callable executed to validate a `Parameter`.
                 * @param description Concise human-readable constraint text for help formatting.
                 */
                Validation( check_fn fn, std::string description = "" ) :
                    _check { std::move( fn ) },
                    _description { std::move( description ) } {}

                /**
                 * @brief Invokes this validation on a parameter.
                 * @param param Parameter to validate.
                 * @return Result of executing the underlying check.
                 */
                ValidationResult operator()( const Parameter& param ) const {
                    return test( param );
                }

                /**
                 * @brief Tests a parameter against this validation rule.
                 * @param param Parameter to validate.
                 * @return `ValidationResult::pass()` if no check is bound; otherwise the check's result.
                 */
                ValidationResult test( const Parameter& param ) const {
                    if (!_check) {
                        return ValidationResult::pass();
                    }
                    return _check( param );
                }

                /**
                 * @brief Returns the human-readable constraint description.
                 * @return Const reference to the constraint description string.
                 */
                const std::string& description() const noexcept {
                    return _description;
                }

                /**
                 * @brief Checks whether a validation callable is bound.
                 * @return `true` if a non-empty check function is stored.
                 */
                explicit operator bool() const noexcept {
                    return static_cast<bool>( _check );
                }

            private:
                check_fn _check;
                std::string _description;
        };

    }  // namespace config
}  // namespace NCPA

/**
 * @file Validation.hpp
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
 * @see Validators.hpp for ready-made typed and unit-aware validator factories.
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

        struct ValidationResult {
            bool passed = true;
            std::vector<std::string> messages;

            explicit operator bool() const noexcept { return passed; }

            static ValidationResult pass() {
                return ValidationResult { true, {} };
            }

            static ValidationResult fail( std::string message ) {
                return ValidationResult { false, { std::move( message ) } };
            }

            void merge( const ValidationResult& other ) {
                if (!other.passed) {
                    passed = false;
                    messages.insert( messages.end(), other.messages.begin(),
                                     other.messages.end() );
                }
            }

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

        class Validation {
            public:
                using check_fn
                    = std::function<ValidationResult( const Parameter& )>;

                Validation() = default;

                Validation( check_fn fn, std::string description = "" ) :
                    _check { std::move( fn ) },
                    _description { std::move( description ) } {}

                ValidationResult operator()( const Parameter& param ) const {
                    return test( param );
                }

                ValidationResult test( const Parameter& param ) const {
                    if (!_check) {
                        return ValidationResult::pass();
                    }
                    return _check( param );
                }

                const std::string& description() const noexcept {
                    return _description;
                }

                explicit operator bool() const noexcept {
                    return static_cast<bool>( _check );
                }

            private:
                check_fn _check;
                std::string _description;
        };

    }  // namespace config
}  // namespace NCPA

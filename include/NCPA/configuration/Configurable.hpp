/**
 * @file NCPA/configuration/Configurable.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief CRTP mix-in giving user classes a fluent `Configuration`, validation
 *        reporting, help-text formatting, and `ArgumentSet` generation.
 *
 * Defines `NCPA::config::Configurable<Derived>`, which embeds a
 * `Configuration` instance and exposes fluent `Derived&`-returning mutators
 * for parameters, units, validations, validation reports, help text, and
 * `ArgumentSet` creation.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 * #include <iostream>
 *
 * using namespace NCPA::config;
 * using namespace NCPA::units;
 *
 * class Propagator : public Configurable<Propagator> {
 *     public:
 *         Propagator() {
 *             add_parameter( Parameter( "range", 100.0, KILOMETERS )
 *                                .set_description( "Maximum propagation range." )
 *                                .add_validation( validators::is_positive<double>() ) );
 *             set_parameter( "azimuth", 90.0, DEGREES );
 *         }
 * };
 *
 * Propagator prop;
 * prop.set_parameter( "range", 50.0, KILOMETERS );
 * if (!prop.is_valid()) {
 *     std::cerr << prop.validation_report();
 * }
 * std::cout << prop.help_text();
 * @endcode
 */
#pragma once

#include "NCPA/configuration/Configuration.hpp"
#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/HelpFormatter.hpp"
#include "NCPA/configuration/Parameter.hpp"
#include "NCPA/configuration/Validation.hpp"
#include "NCPA/units.hpp"

#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace NCPA {
    namespace config {
        /**
         * @brief CRTP base class providing embedded `Configuration` management.
         *
         * Inherit publicly via `class MyType : public Configurable<MyType>` to
         * gain fluent parameter setters/getters, unit conversion, validation
         * reports, help text generation, and `ArgumentSet` construction.
         *
         * @tparam Derived Concrete derived class type returned by fluent mutators.
         */
        template<typename Derived>
        class Configurable {
            public:
                /**
                 * @brief Returns a mutable reference to the embedded `Configuration`.
                 * @return Reference to the internal `Configuration`.
                 */
                Configuration& config() noexcept { return _config; }

                /**
                 * @brief Returns a const reference to the embedded `Configuration`.
                 * @return Const reference to the internal `Configuration`.
                 */
                const Configuration& config() const noexcept {
                    return _config;
                }

                /**
                 * @brief Replaces the entire embedded `Configuration`.
                 * @param config New configuration object to move in.
                 * @return Reference to the derived object for method chaining.
                 */
                Derived& set_config( Configuration config ) {
                    _config = std::move( config );
                    return _derived();
                }

                /**
                 * @brief Checks whether a parameter with the given name is defined.
                 * @param name Parameter tag.
                 * @return `true` if `name` exists in the embedded configuration.
                 */
                bool has_parameter( std::string_view name ) const {
                    return _config.contains( name );
                }

                /**
                 * @brief Returns a mutable reference to an existing `Parameter`.
                 * @param name Parameter tag.
                 * @return Mutable reference to the parameter.
                 * @throws std::out_of_range If `name` does not exist.
                 */
                Parameter& parameter( std::string_view name ) {
                    return _config.parameter( name );
                }

                /**
                 * @brief Returns a const reference to an existing `Parameter`.
                 * @param name Parameter tag.
                 * @return Const reference to the parameter.
                 * @throws std::out_of_range If `name` does not exist.
                 */
                const Parameter& parameter( std::string_view name ) const {
                    return _config.parameter( name );
                }

                /**
                 * @brief Adds or replaces a parameter using its own tag.
                 * @param p Tagged `Parameter` to add.
                 * @return Reference to the derived object for method chaining.
                 * @throws UnnamedParameter If `p.tag()` is empty.
                 */
                Derived& add_parameter( Parameter p ) {
                    _config.set( std::move( p ) );
                    return _derived();
                }

                /**
                 * @brief Sets a parameter by copying `p` under `name`.
                 * @param name Parameter key.
                 * @param p Parameter to copy.
                 * @return Reference to the derived object for method chaining.
                 */
                Derived& set_parameter( std::string_view name,
                                        const Parameter& p ) {
                    _config.set( name, p );
                    return _derived();
                }

                /**
                 * @brief Sets a parameter by moving `p` under `name`.
                 * @param name Parameter key.
                 * @param p Parameter to move.
                 * @return Reference to the derived object for method chaining.
                 */
                Derived& set_parameter( std::string_view name, Parameter&& p ) {
                    _config.set( name, std::move( p ) );
                    return _derived();
                }

                /**
                 * @brief Sets or updates a named parameter's value.
                 * @tparam T Value type (not `Parameter`).
                 * @param name Parameter name.
                 * @param value Value to store.
                 * @return Reference to the derived object for method chaining.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Derived& set_parameter( std::string_view name, T&& value ) {
                    _config.set( name, std::forward<T>( value ) );
                    return _derived();
                }

                /**
                 * @brief Sets or updates a named parameter's value and unit pointer.
                 * @tparam T Value type (not `Parameter`).
                 * @param name Parameter name.
                 * @param value Value to store.
                 * @param units Pointer to physical units (or `nullptr`).
                 * @return Reference to the derived object for method chaining.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Derived& set_parameter( std::string_view name, T&& value,
                                        const NCPA::units::Unit *units ) {
                    _config.set( name, std::forward<T>( value ), units );
                    return _derived();
                }

                /**
                 * @brief Sets or updates a named parameter's value and unit reference.
                 * @tparam T Value type (not `Parameter`).
                 * @param name Parameter name.
                 * @param value Value to store.
                 * @param units Reference to physical units.
                 * @return Reference to the derived object for method chaining.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Derived& set_parameter( std::string_view name, T&& value,
                                        const NCPA::units::Unit& units ) {
                    _config.set( name, std::forward<T>( value ), units );
                    return _derived();
                }

                /**
                 * @brief Sets or updates a named parameter's value and unit string.
                 * @tparam T Value type (not `Parameter`).
                 * @param name Parameter name.
                 * @param value Value to store.
                 * @param units Unit string parsed via `NCPA::units::Units::from_string()`.
                 * @return Reference to the derived object for method chaining.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Derived& set_parameter( std::string_view name, T&& value,
                                        std::string_view units ) {
                    _config.set( name, std::forward<T>( value ), units );
                    return _derived();
                }

                /**
                 * @brief Retrieves a parameter value converted to type `T`.
                 * @tparam T Desired output type.
                 * @param name Parameter name.
                 * @return Converted value of type `T`.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                template<typename T>
                T get_parameter( std::string_view name ) const {
                    return _config.template get<T>( name );
                }

                /**
                 * @brief Retrieves a parameter value converted to type `T` in the specified units.
                 * @tparam T Desired output type.
                 * @param name Parameter name.
                 * @param units Target unit reference.
                 * @return Converted value in `units`.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                template<typename T>
                T get_parameter_as( std::string_view name,
                                    const NCPA::units::Unit& units ) const {
                    return _config.template get_as<T>( name, units );
                }

                /**
                 * @brief Retrieves a parameter value converted to type `T` in the specified units.
                 * @tparam T Desired output type.
                 * @param name Parameter name.
                 * @param units Target unit pointer.
                 * @return Converted value in `units`.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                template<typename T>
                T get_parameter_as( std::string_view name,
                                    const NCPA::units::Unit *units ) const {
                    return _config.template get_as<T>( name, units );
                }

                /**
                 * @brief Retrieves a parameter value converted to type `T` in units parsed from a string.
                 * @tparam T Desired output type.
                 * @param name Parameter name.
                 * @param units Unit string parsed via `NCPA::units::Units::from_string()`.
                 * @return Converted value in the specified units.
                 * @throws std::out_of_range If `name` is not defined or `units` is unrecognized.
                 */
                template<typename T>
                T get_parameter_as( std::string_view name,
                                    std::string_view units ) const {
                    return _config.template get_as<T>( name, units );
                }

                /**
                 * @brief Retrieves a parameter value together with its attached units.
                 * @tparam T Desired underlying value type.
                 * @param name Parameter name.
                 * @return `NCPA::units::WithUnits<T>` containing the value and unit pointer.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                template<typename T>
                NCPA::units::WithUnits<T> get_parameter_with_units(
                    std::string_view name ) const {
                    return _config.template get_with_units<T>( name );
                }

                /**
                 * @brief Converts a parameter's units in place.
                 * @param name Parameter name.
                 * @param newunits Target unit pointer.
                 * @return Reference to the derived object for method chaining.
                 */
                Derived& convert_parameter(
                    std::string_view name,
                    const NCPA::units::Unit *newunits ) {
                    _config.convert_units( name, newunits );
                    return _derived();
                }

                /**
                 * @brief Converts a parameter's units in place.
                 * @param name Parameter name.
                 * @param newunits Target unit reference.
                 * @return Reference to the derived object for method chaining.
                 */
                Derived& convert_parameter(
                    std::string_view name,
                    const NCPA::units::Unit& newunits ) {
                    _config.convert_units( name, newunits );
                    return _derived();
                }

                /**
                 * @brief Converts a parameter's units in place using a unit string.
                 * @param name Parameter name.
                 * @param newunits Unit string parsed via `NCPA::units::Units::from_string()`.
                 * @return Reference to the derived object for method chaining.
                 */
                Derived& convert_parameter( std::string_view name,
                                            std::string_view newunits ) {
                    _config.convert_units( name, newunits );
                    return _derived();
                }

                /**
                 * @brief Merges parameters from another `Configurable` object into this one.
                 * @tparam OtherDerived Derived type of the source `Configurable`.
                 * @param other Source configurable object.
                 * @param overwrite If `true`, overwrites existing keys; otherwise preserves them.
                 * @return Reference to the derived object for method chaining.
                 */
                template<typename OtherDerived>
                Derived& copy_parameters_from(
                    const Configurable<OtherDerived>& other,
                    bool overwrite = true ) {
                    _config.merge( other.config(), overwrite );
                    return _derived();
                }

                /**
                 * @brief Attaches a `Validation` rule to an existing parameter.
                 * @param name Parameter name.
                 * @param validation Validation predicate to attach.
                 * @return Reference to the derived object for method chaining.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                Derived& add_validation( std::string_view name,
                                         Validation validation ) {
                    _config.parameter( name ).add_validation(
                        std::move( validation ) );
                    return _derived();
                }

                /**
                 * @brief Validates all parameters in the embedded configuration.
                 * @return Aggregated `ValidationResult`.
                 */
                ValidationResult validate() const {
                    return _config.validate();
                }

                /**
                 * @brief Validates a single named parameter.
                 * @param name Parameter name.
                 * @return `ValidationResult` for that parameter.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                ValidationResult validate( std::string_view name ) const {
                    return _config.validate( name );
                }

                /**
                 * @brief Checks whether all parameters pass validation.
                 * @return `true` if valid.
                 */
                bool is_valid() const { return _config.is_valid(); }

                /**
                 * @brief Alias for `is_valid()`.
                 * @return `true` if all parameters pass validation.
                 */
                bool passed() const { return _config.passed(); }

                /**
                 * @brief Checks whether any parameter fails validation.
                 * @return `true` if at least one validation fails.
                 */
                bool failed() const { return _config.failed(); }

                /**
                 * @brief Writes a human-readable validation report to an output stream.
                 * @param os Destination output stream.
                 * @return Reference to `os`.
                 */
                std::ostream& validation_report( std::ostream& os ) const {
                    bool any_failed = false;
                    for (const auto& kv : _config) {
                        ValidationResult res = kv.second.validate();
                        if (!res.passed) {
                            any_failed = true;
                            os << kv.first << ":\n";
                            for (const auto& msg : res.messages) {
                                os << "  - " << msg << '\n';
                            }
                        }
                    }
                    if (!any_failed) {
                        os << "All parameters passed validation.\n";
                    }
                    return os;
                }

                /**
                 * @brief Generates a human-readable validation report as a string.
                 * @return Formatted validation report string.
                 */
                std::string validation_report() const {
                    std::ostringstream oss;
                    validation_report( oss );
                    return oss.str();
                }

                /**
                 * @brief Formats help text for the embedded configuration into an output stream.
                 * @param os Destination output stream.
                 * @param opts Formatting options.
                 * @return Reference to `os`.
                 */
                std::ostream& help_text( std::ostream& os,
                                         const HelpOptions& opts = {} ) const {
                    return format_help_text( _config, os, opts );
                }

                /**
                 * @brief Formats help text for the embedded configuration as a string.
                 * @param opts Formatting options.
                 * @return Formatted help text string.
                 */
                std::string help_text( const HelpOptions& opts = {} ) const {
                    return format_help_text( _config, opts );
                }

                /**
                 * @brief Builds an `ArgumentSet` bound to all parameters in the embedded configuration.
                 * @return Newly constructed `ArgumentSet`.
                 */
                ArgumentSet make_argument_set() const {
                    return ArgumentSet::from_configuration( _config );
                }

            protected:
                Configurable()                                  = default;
                Configurable( const Configurable& )             = default;
                Configurable( Configurable&& ) noexcept         = default;
                Configurable& operator=( const Configurable& )  = default;
                Configurable& operator=( Configurable&& ) noexcept = default;
                ~Configurable()                                 = default;

            private:
                Configuration _config;

                Derived& _derived() noexcept {
                    return static_cast<Derived&>( *this );
                }

                const Derived& _derived() const noexcept {
                    return static_cast<const Derived&>( *this );
                }
        };
    }  // namespace config
}  // namespace NCPA

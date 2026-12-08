/**
 * @file NCPA/configuration/Configuration.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Named collection of `NCPA::config::Parameter` objects with typed
 *        access, unit conversion, merging, and aggregate validation.
 *
 * Defines `NCPA::config::Configuration`, an associative container mapping
 * parameter names to `Parameter` instances with transparent `std::string_view`
 * lookup, unit-aware getters and converters, configuration merging, and
 * whole-configuration validation.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 * #include <iostream>
 *
 * using namespace NCPA::config;
 * using namespace NCPA::units;
 *
 * Configuration cfg;
 * cfg.set( "altitude", 2.5, KILOMETERS )
 *    .set( "iterations", 200 );
 * cfg.parameter( "altitude" )
 *    .set_description( "Source altitude above ground." )
 *    .add_validation( validators::is_positive<double>() );
 *
 * double alt_m = cfg.get_as<double>( "altitude", METERS );  // 2500.0
 * if (!cfg.is_valid()) {
 *     std::cerr << cfg.validate().summary( "\n" ) << '\n';
 * }
 * @endcode
 */
#pragma once

#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/Parameter.hpp"
#include "NCPA/configuration/Validation.hpp"
#include "NCPA/units.hpp"

#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace config {
        /**
         * @brief Associative container of named `Parameter` objects.
         *
         * Supports heterogeneous lookup by `std::string_view`, typed and
         * unit-converted accessors, merging from other configurations, and
         * single-parameter or aggregate validation.
         */
        class Configuration {
            public:
                /** @brief Underlying ordered map type using transparent comparison. */
                using map_type       = std::map<std::string, Parameter, std::less<>>;
                /** @brief Mutable iterator over `(name, Parameter)` pairs. */
                using iterator       = map_type::iterator;
                /** @brief Const iterator over `(name, Parameter)` pairs. */
                using const_iterator = map_type::const_iterator;

                /** @brief Default-constructs an empty configuration. */
                Configuration()                                    = default;
                /** @brief Copy-constructs a configuration and all contained parameters. */
                Configuration( const Configuration& )              = default;
                /** @brief Move-constructs a configuration. */
                Configuration( Configuration&& ) noexcept          = default;
                /** @brief Copy-assigns a configuration. */
                Configuration& operator=( const Configuration& )   = default;
                /** @brief Move-assigns a configuration. */
                Configuration& operator=( Configuration&& ) noexcept = default;

                /**
                 * @brief Checks whether a parameter with the given name exists.
                 * @param name Parameter tag to look up.
                 * @return `true` if `name` is present in the configuration.
                 */
                bool contains( std::string_view name ) const {
                    return _parameters.find( name ) != _parameters.end();
                }

                /**
                 * @brief Returns the number of stored parameters.
                 * @return Parameter count.
                 */
                size_t size() const noexcept { return _parameters.size(); }

                /**
                 * @brief Checks whether the configuration contains no parameters.
                 * @return `true` if empty.
                 */
                bool empty() const noexcept { return _parameters.empty(); }

                /** @brief Removes all parameters from the configuration. */
                void clear() noexcept { _parameters.clear(); }

                /**
                 * @brief Removes the parameter with the given name if present.
                 * @param name Parameter tag to remove.
                 * @return `true` if a parameter was erased, `false` if not found.
                 */
                bool erase( std::string_view name ) {
                    auto it = _parameters.find( name );
                    if (it == _parameters.end()) {
                        return false;
                    }
                    _parameters.erase( it );
                    return true;
                }

                /**
                 * @brief Returns a list of all parameter names in sorted key order.
                 * @return Vector of parameter name strings.
                 */
                std::vector<std::string> keys() const {
                    std::vector<std::string> out;
                    out.reserve( _parameters.size() );
                    for (const auto& kv : _parameters) {
                        out.push_back( kv.first );
                    }
                    return out;
                }

                /** @brief Returns a mutable iterator to the first parameter entry. @return Begin iterator. */
                iterator begin() noexcept { return _parameters.begin(); }
                /** @brief Returns a mutable past-the-end iterator. @return End iterator. */
                iterator end() noexcept { return _parameters.end(); }
                /** @brief Returns a const iterator to the first parameter entry. @return Const begin iterator. */
                const_iterator begin() const noexcept {
                    return _parameters.begin();
                }
                /** @brief Returns a const past-the-end iterator. @return Const end iterator. */
                const_iterator end() const noexcept {
                    return _parameters.end();
                }
                /** @brief Returns a const iterator to the first parameter entry. @return Const begin iterator. */
                const_iterator cbegin() const noexcept {
                    return _parameters.cbegin();
                }
                /** @brief Returns a const past-the-end iterator. @return Const end iterator. */
                const_iterator cend() const noexcept {
                    return _parameters.cend();
                }

                /**
                 * @brief Retrieves a parameter's value converted to type `T`.
                 * @tparam T Desired output type.
                 * @param name Parameter name.
                 * @return Converted value of type `T`.
                 * @throws std::out_of_range If no parameter named `name` exists.
                 */
                template<typename T>
                T get( std::string_view name ) const {
                    return _find_or_throw( name ).template as<T>();
                }

                /**
                 * @brief Retrieves a parameter's value converted to type `T` in the requested units.
                 * @tparam T Desired output type.
                 * @param name Parameter name.
                 * @param units Target unit reference.
                 * @return Value converted to `units`.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                template<typename T>
                T get_as( std::string_view name,
                          const NCPA::units::Unit& units ) const {
                    return _find_or_throw( name )
                        .template as_with_units<T>()
                        .get_as( units );
                }

                /**
                 * @brief Retrieves a parameter's value converted to type `T` in the requested units.
                 * @tparam T Desired output type.
                 * @param name Parameter name.
                 * @param units Target unit pointer.
                 * @return Value converted to `units`.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                template<typename T>
                T get_as( std::string_view name,
                          const NCPA::units::Unit *units ) const {
                    return _find_or_throw( name )
                        .template as_with_units<T>()
                        .get_as( units );
                }

                /**
                 * @brief Retrieves a parameter's value converted to type `T` in units parsed from a string.
                 * @tparam T Desired output type.
                 * @param name Parameter name.
                 * @param units Unit string parsed via `NCPA::units::Units::from_string()`.
                 * @return Value converted to the specified units.
                 * @throws std::out_of_range If `name` is not defined or `units` is unrecognized.
                 */
                template<typename T>
                T get_as( std::string_view name,
                          std::string_view units ) const {
                    return get_as<T>(
                        name, *NCPA::units::Units::from_string( units ) );
                }

                /**
                 * @brief Retrieves a parameter's value together with its attached physical units.
                 * @tparam T Desired underlying value type.
                 * @param name Parameter name.
                 * @return `NCPA::units::WithUnits<T>` containing the value and units.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                template<typename T>
                NCPA::units::WithUnits<T> get_with_units(
                    std::string_view name ) const {
                    return _find_or_throw( name ).template as_with_units<T>();
                }

                /**
                 * @brief Converts a parameter's stored value in place to new units.
                 * @param name Parameter name.
                 * @param newunits Target unit pointer.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                Configuration& convert_units(
                    std::string_view name,
                    const NCPA::units::Unit *newunits ) {
                    _find_or_throw( name ).convert_units( newunits );
                    return *this;
                }

                /**
                 * @brief Converts a parameter's stored value in place to new units.
                 * @param name Parameter name.
                 * @param newunits Target unit reference.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                Configuration& convert_units(
                    std::string_view name,
                    const NCPA::units::Unit& newunits ) {
                    _find_or_throw( name ).convert_units( newunits );
                    return *this;
                }

                /**
                 * @brief Converts a parameter's stored value in place to units parsed from a string.
                 * @param name Parameter name.
                 * @param newunits Unit string parsed via `NCPA::units::Units::from_string()`.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If `name` is not defined or `newunits` is unrecognized.
                 */
                Configuration& convert_units( std::string_view name,
                                              std::string_view newunits ) {
                    _find_or_throw( name ).convert_units( newunits );
                    return *this;
                }

                /**
                 * @brief Returns a mutable reference to an existing `Parameter`.
                 * @param name Parameter name.
                 * @return Mutable reference to the stored `Parameter`.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                Parameter& parameter( std::string_view name ) {
                    return _find_or_throw( name );
                }

                /**
                 * @brief Returns a const reference to an existing `Parameter`.
                 * @param name Parameter name.
                 * @return Const reference to the stored `Parameter`.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                const Parameter& parameter( std::string_view name ) const {
                    return _find_or_throw( name );
                }

                /**
                 * @brief Inserts or updates a named parameter with a typed value.
                 *
                 * If `name` already exists, its value is updated in place while
                 * preserving its description, validations, and compatible units.
                 *
                 * @tparam T Value type (not `Parameter`).
                 * @param name Parameter name.
                 * @param value Value to store.
                 * @return Reference to `*this` for method chaining.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Configuration& set( std::string_view name, T&& value ) {
                    auto it = _parameters.find( name );
                    if (it != _parameters.end()) {
                        it->second.set( std::forward<T>( value ) );
                    } else {
                        _parameters.emplace(
                            std::string( name ),
                            Parameter( name, std::forward<T>( value ) ) );
                    }
                    return *this;
                }

                /**
                 * @brief Inserts or updates a named parameter with a typed value and unit pointer.
                 * @tparam T Value type (not `Parameter`).
                 * @param name Parameter name.
                 * @param value Value to store.
                 * @param units Pointer to physical units (or `nullptr`).
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If `units != nullptr` and the value type does not support units.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Configuration& set( std::string_view name, T&& value,
                                    const NCPA::units::Unit *units ) {
                    auto it = _parameters.find( name );
                    if (it != _parameters.end()) {
                        it->second.set( std::forward<T>( value ), units );
                    } else {
                        _parameters.emplace(
                            std::string( name ),
                            Parameter( name, std::forward<T>( value ),
                                       units ) );
                    }
                    return *this;
                }

                /**
                 * @brief Inserts or updates a named parameter with a typed value and unit reference.
                 * @tparam T Value type (not `Parameter`).
                 * @param name Parameter name.
                 * @param value Value to store.
                 * @param units Reference to physical units.
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If the value type does not support units.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Configuration& set( std::string_view name, T&& value,
                                    const NCPA::units::Unit& units ) {
                    return set( name, std::forward<T>( value ), &units );
                }

                /**
                 * @brief Inserts or updates a named parameter with a typed value and unit string.
                 * @tparam T Value type (not `Parameter`).
                 * @param name Parameter name.
                 * @param value Value to store.
                 * @param units Unit string parsed via `NCPA::units::Units::from_string()`.
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If the value type does not support units.
                 * @throws std::out_of_range If `units` is not a recognized unit string.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Configuration& set( std::string_view name, T&& value,
                                    std::string_view units ) {
                    return set( name, std::forward<T>( value ),
                                NCPA::units::Units::from_string( units ) );
                }

                /**
                 * @brief Inserts or replaces a parameter by moving `p` under key `name`.
                 * @param name Parameter key (also applied to `p.set_tag(name)`).
                 * @param p Parameter instance to move into the configuration.
                 * @return Reference to `*this` for method chaining.
                 */
                Configuration& set( std::string_view name, Parameter&& p ) {
                    p.set_tag( name );
                    auto it = _parameters.find( name );
                    if (it != _parameters.end()) {
                        it->second = std::move( p );
                    } else {
                        _parameters.emplace( std::string( name ),
                                             std::move( p ) );
                    }
                    return *this;
                }

                /**
                 * @brief Inserts or replaces a parameter by copying `p` under key `name`.
                 * @param name Parameter key (also applied to the copied parameter's tag).
                 * @param p Parameter instance to copy into the configuration.
                 * @return Reference to `*this` for method chaining.
                 */
                Configuration& set( std::string_view name,
                                    const Parameter& p ) {
                    Parameter copy( p );
                    copy.set_tag( name );
                    auto it = _parameters.find( name );
                    if (it != _parameters.end()) {
                        it->second = std::move( copy );
                    } else {
                        _parameters.emplace( std::string( name ),
                                             std::move( copy ) );
                    }
                    return *this;
                }

                /**
                 * @brief Inserts or replaces a parameter using its own `Parameter::tag()` as the key.
                 * @param p Parameter with a non-empty tag.
                 * @return Reference to `*this` for method chaining.
                 * @throws UnnamedParameter If `p.tag()` is empty.
                 */
                Configuration& set( Parameter p ) {
                    if (p.tag().empty()) {
                        throw UnnamedParameter(
                            "Attempted to add nameless parameter" );
                    }
                    std::string tag = p.tag();
                    return this->set( tag, std::move( p ) );
                }

                /**
                 * @brief Merges all parameters from another `Configuration` into this one.
                 * @param other Source configuration to copy parameters from.
                 * @param overwrite If `true`, existing keys are replaced; if `false`, existing keys are kept.
                 * @return Reference to `*this` for method chaining.
                 */
                Configuration& merge( const Configuration& other,
                                      bool overwrite = true ) {
                    for (const auto& kv : other._parameters) {
                        if (overwrite || !contains( kv.first )) {
                            _parameters[ kv.first ] = kv.second;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Validates a single named parameter.
                 * @param name Parameter name.
                 * @return `ValidationResult` for that parameter.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                ValidationResult validate( std::string_view name ) const {
                    return _find_or_throw( name ).validate();
                }

                /**
                 * @brief Validates every parameter in the configuration and merges all results.
                 * @return Aggregated `ValidationResult` across all parameters.
                 */
                ValidationResult validate() const {
                    ValidationResult result = ValidationResult::pass();
                    for (const auto& kv : _parameters) {
                        result.merge( kv.second.validate() );
                    }
                    return result;
                }

                /**
                 * @brief Checks whether all parameters in the configuration pass validation.
                 * @return `true` if `validate().passed` is `true`.
                 */
                bool is_valid() const { return validate().passed; }

                /**
                 * @brief Alias for `is_valid()`.
                 * @return `true` if all parameters pass validation.
                 */
                bool passed() const { return validate().passed; }

                /**
                 * @brief Checks whether any parameter in the configuration fails validation.
                 * @return `true` if at least one parameter fails validation.
                 */
                bool failed() const { return !validate().passed; }

                /**
                 * @brief Accesses a parameter by name, default-inserting a tagged parameter if absent.
                 * @param name Parameter name.
                 * @return Mutable reference to the existing or newly inserted `Parameter`.
                 */
                Parameter& operator[]( std::string_view name ) {
                    auto it = _parameters.find( name );
                    if (it != _parameters.end()) {
                        return it->second;
                    }
                    auto res
                        = _parameters.emplace( std::string( name ),
                                               Parameter() );
                    res.first->second.set_tag( name );
                    return res.first->second;
                }

                /**
                 * @brief Accesses an existing parameter by name (const overload).
                 * @param name Parameter name.
                 * @return Const reference to the stored `Parameter`.
                 * @throws std::out_of_range If `name` is not defined.
                 */
                const Parameter& operator[]( std::string_view name ) const {
                    return _find_or_throw( name );
                }

            private:
                map_type _parameters;

                Parameter& _find_or_throw( std::string_view name ) {
                    auto it = _parameters.find( name );
                    if (it == _parameters.end()) {
                        throw std::out_of_range( "No parameter named \""
                                                 + std::string( name ) + "\"" );
                    }
                    return it->second;
                }

                const Parameter& _find_or_throw(
                    std::string_view name ) const {
                    auto it = _parameters.find( name );
                    if (it == _parameters.end()) {
                        throw std::out_of_range( "No parameter named \""
                                                 + std::string( name ) + "\"" );
                    }
                    return it->second;
                }
        };
    }  // namespace config
}  // namespace NCPA

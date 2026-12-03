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
        template<typename Derived>
        class Configurable {
            public:
                Configuration& config() noexcept { return _config; }

                const Configuration& config() const noexcept {
                    return _config;
                }

                Derived& set_config( Configuration config ) {
                    _config = std::move( config );
                    return _derived();
                }

                bool has_parameter( std::string_view name ) const {
                    return _config.contains( name );
                }

                Parameter& parameter( std::string_view name ) {
                    return _config.parameter( name );
                }

                const Parameter& parameter( std::string_view name ) const {
                    return _config.parameter( name );
                }

                Derived& add_parameter( Parameter p ) {
                    _config.set( std::move( p ) );
                    return _derived();
                }

                Derived& set_parameter( std::string_view name,
                                        const Parameter& p ) {
                    _config.set( name, p );
                    return _derived();
                }

                Derived& set_parameter( std::string_view name, Parameter&& p ) {
                    _config.set( name, std::move( p ) );
                    return _derived();
                }

                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Derived& set_parameter( std::string_view name, T&& value ) {
                    _config.set( name, std::forward<T>( value ) );
                    return _derived();
                }

                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Derived& set_parameter( std::string_view name, T&& value,
                                        const NCPA::units::Unit *units ) {
                    _config.set( name, std::forward<T>( value ), units );
                    return _derived();
                }

                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Derived& set_parameter( std::string_view name, T&& value,
                                        const NCPA::units::Unit& units ) {
                    _config.set( name, std::forward<T>( value ), units );
                    return _derived();
                }

                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Derived& set_parameter( std::string_view name, T&& value,
                                        std::string_view units ) {
                    _config.set( name, std::forward<T>( value ), units );
                    return _derived();
                }

                template<typename T>
                T get_parameter( std::string_view name ) const {
                    return _config.template get<T>( name );
                }

                template<typename T>
                T get_parameter_as( std::string_view name,
                                    const NCPA::units::Unit& units ) const {
                    return _config.template get_as<T>( name, units );
                }

                template<typename T>
                T get_parameter_as( std::string_view name,
                                    const NCPA::units::Unit *units ) const {
                    return _config.template get_as<T>( name, units );
                }

                template<typename T>
                T get_parameter_as( std::string_view name,
                                    std::string_view units ) const {
                    return _config.template get_as<T>( name, units );
                }

                template<typename T>
                NCPA::units::WithUnits<T> get_parameter_with_units(
                    std::string_view name ) const {
                    return _config.template get_with_units<T>( name );
                }

                Derived& convert_parameter(
                    std::string_view name,
                    const NCPA::units::Unit *newunits ) {
                    _config.convert_units( name, newunits );
                    return _derived();
                }

                Derived& convert_parameter(
                    std::string_view name,
                    const NCPA::units::Unit& newunits ) {
                    _config.convert_units( name, newunits );
                    return _derived();
                }

                Derived& convert_parameter( std::string_view name,
                                            std::string_view newunits ) {
                    _config.convert_units( name, newunits );
                    return _derived();
                }

                template<typename OtherDerived>
                Derived& copy_parameters_from(
                    const Configurable<OtherDerived>& other,
                    bool overwrite = true ) {
                    _config.merge( other.config(), overwrite );
                    return _derived();
                }

                Derived& add_validation( std::string_view name,
                                         Validation validation ) {
                    _config.parameter( name ).add_validation(
                        std::move( validation ) );
                    return _derived();
                }

                ValidationResult validate() const {
                    return _config.validate();
                }

                ValidationResult validate( std::string_view name ) const {
                    return _config.validate( name );
                }

                bool is_valid() const { return _config.is_valid(); }

                bool passed() const { return _config.passed(); }

                bool failed() const { return _config.failed(); }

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

                std::string validation_report() const {
                    std::ostringstream oss;
                    validation_report( oss );
                    return oss.str();
                }

                std::ostream& help_text( std::ostream& os,
                                         const HelpOptions& opts = {} ) const {
                    return format_help_text( _config, os, opts );
                }

                std::string help_text( const HelpOptions& opts = {} ) const {
                    return format_help_text( _config, opts );
                }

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

#pragma once

#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/Parameter.hpp"
#include "NCPA/units.hpp"

#include <map>
#include <string>
#include <type_traits>

namespace NCPA {
    namespace config {
        class Configuration {
            public:
                bool contains( const std::string& name ) const {
                    return _parameters.find( name ) != _parameters.end();
                }

                template<typename T>
                T get( const std::string& name ) const {
                    return _parameters.at( name ).template as<T>();
                }

                template<typename T>
                NCPA::units::WithUnits<T> get_with_units(
                    const std::string& name ) const {
                    return _parameters.at( name ).template as_with_units<T>();
                }

                Parameter& parameter( const std::string& name ) {
                    return ( *this )[ name ];
                }

                const Parameter& parameter( const std::string& name ) const {
                    return ( *this )[ name ];
                }

                template<typename T,
                         typename = std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>>>
                Configuration& set( std::string name, T&& value ) {
                    return set( name,
                                Parameter( name, std::forward<T>( value ) ) );
                }

                Configuration& set( std::string name, Parameter&& p ) {
                    _parameters[ std::move( name ) ] = std::move( p );
                    return *this;
                }

                Configuration& set( std::string name, const Parameter& p ) {
                    _parameters[ name ] = p;
                    return *this;
                }

                Configuration& set( Parameter p ) {
                    if (p.tag().empty()) {
                        throw UnnamedParameter(
                            "Attempted to add nameless parameter" );
                    }
                    return this->set( p.tag(), std::move( p ) );
                }

                Parameter& operator[]( const std::string& name ) {
                    return _parameters[ name ];
                }

                const Parameter& operator[]( const std::string& name ) const {
                    return _parameters.at( name );
                }

            private:
                std::map<std::string, Parameter> _parameters;
        };
    }  // namespace config
}  // namespace NCPA

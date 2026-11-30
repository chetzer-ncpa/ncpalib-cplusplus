#pragma once

#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/Parameter.hpp"

#include <map>
#include <string>

namespace NCPA {
    namespace config {
        class Configuration {
            public:
                template<typename T>
                Configuration& set( std::string name, T value ) {
                    _parameters[ std::move( name ) ]
                        = Parameter( std::move( value ) );
                    return *this;
                }

                Parameter& operator[]( const std::string& name ) {
                    return _parameters.at( name );
                }

                const Parameter& operator[]( const std::string& name ) const {
                    return _parameters.at( name );
                }

                template<typename T>
                T get( const std::string& name ) const {
                    return _parameters.at( name ).template as<T>();
                }

                bool contains( const std::string& name ) const {
                    return _parameters.find( name ) != _parameters.end();
                }

            private:
                std::map<std::string, Parameter> _parameters;
        };
    }  // namespace config
}  // namespace NCPA

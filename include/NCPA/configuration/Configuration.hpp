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
        class Configuration {
            public:
                using map_type       = std::map<std::string, Parameter, std::less<>>;
                using iterator       = map_type::iterator;
                using const_iterator = map_type::const_iterator;

                Configuration()                                    = default;
                Configuration( const Configuration& )              = default;
                Configuration( Configuration&& ) noexcept          = default;
                Configuration& operator=( const Configuration& )   = default;
                Configuration& operator=( Configuration&& ) noexcept = default;

                bool contains( std::string_view name ) const {
                    return _parameters.find( name ) != _parameters.end();
                }

                size_t size() const noexcept { return _parameters.size(); }

                bool empty() const noexcept { return _parameters.empty(); }

                void clear() noexcept { _parameters.clear(); }

                bool erase( std::string_view name ) {
                    auto it = _parameters.find( name );
                    if (it == _parameters.end()) {
                        return false;
                    }
                    _parameters.erase( it );
                    return true;
                }

                std::vector<std::string> keys() const {
                    std::vector<std::string> out;
                    out.reserve( _parameters.size() );
                    for (const auto& kv : _parameters) {
                        out.push_back( kv.first );
                    }
                    return out;
                }

                iterator begin() noexcept { return _parameters.begin(); }
                iterator end() noexcept { return _parameters.end(); }
                const_iterator begin() const noexcept {
                    return _parameters.begin();
                }
                const_iterator end() const noexcept {
                    return _parameters.end();
                }
                const_iterator cbegin() const noexcept {
                    return _parameters.cbegin();
                }
                const_iterator cend() const noexcept {
                    return _parameters.cend();
                }

                template<typename T>
                T get( std::string_view name ) const {
                    return _find_or_throw( name ).template as<T>();
                }

                template<typename T>
                T get_as( std::string_view name,
                          const NCPA::units::Unit& units ) const {
                    return _find_or_throw( name )
                        .template as_with_units<T>()
                        .get_as( units );
                }

                template<typename T>
                T get_as( std::string_view name,
                          const NCPA::units::Unit *units ) const {
                    return _find_or_throw( name )
                        .template as_with_units<T>()
                        .get_as( units );
                }

                template<typename T>
                T get_as( std::string_view name,
                          std::string_view units ) const {
                    return get_as<T>(
                        name, *NCPA::units::Units::from_string( units ) );
                }

                template<typename T>
                NCPA::units::WithUnits<T> get_with_units(
                    std::string_view name ) const {
                    return _find_or_throw( name ).template as_with_units<T>();
                }

                Configuration& convert_units(
                    std::string_view name,
                    const NCPA::units::Unit *newunits ) {
                    _find_or_throw( name ).convert_units( newunits );
                    return *this;
                }

                Configuration& convert_units(
                    std::string_view name,
                    const NCPA::units::Unit& newunits ) {
                    _find_or_throw( name ).convert_units( newunits );
                    return *this;
                }

                Configuration& convert_units( std::string_view name,
                                              std::string_view newunits ) {
                    _find_or_throw( name ).convert_units( newunits );
                    return *this;
                }

                Parameter& parameter( std::string_view name ) {
                    return _find_or_throw( name );
                }

                const Parameter& parameter( std::string_view name ) const {
                    return _find_or_throw( name );
                }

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

                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Configuration& set( std::string_view name, T&& value,
                                    const NCPA::units::Unit& units ) {
                    return set( name, std::forward<T>( value ), &units );
                }

                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>,
                             int> = 0>
                Configuration& set( std::string_view name, T&& value,
                                    std::string_view units ) {
                    return set( name, std::forward<T>( value ),
                                NCPA::units::Units::from_string( units ) );
                }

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

                Configuration& set( Parameter p ) {
                    if (p.tag().empty()) {
                        throw UnnamedParameter(
                            "Attempted to add nameless parameter" );
                    }
                    std::string tag = p.tag();
                    return this->set( tag, std::move( p ) );
                }

                Configuration& merge( const Configuration& other,
                                      bool overwrite = true ) {
                    for (const auto& kv : other._parameters) {
                        if (overwrite || !contains( kv.first )) {
                            _parameters[ kv.first ] = kv.second;
                        }
                    }
                    return *this;
                }

                ValidationResult validate( std::string_view name ) const {
                    return _find_or_throw( name ).validate();
                }

                ValidationResult validate() const {
                    ValidationResult result = ValidationResult::pass();
                    for (const auto& kv : _parameters) {
                        result.merge( kv.second.validate() );
                    }
                    return result;
                }

                bool is_valid() const { return validate().passed; }

                bool passed() const { return validate().passed; }

                bool failed() const { return !validate().passed; }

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

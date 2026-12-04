#pragma once
#include "NCPA/arrays.hpp"
#include "NCPA/math.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/units/declarations.hpp"
#include "NCPA/units/exceptions.hpp"

#include <algorithm>
#include <iterator>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace NCPA {
    namespace units {
        using NCPA::types::is_unit_convertible;
        using NCPA::types::is_unit_convertible_container;
        using NCPA::types::is_unit_convertible_container_v;
        using NCPA::types::is_unit_convertible_v;
        using NCPA::types::supports_units_v;

        class Unit {
            public:
                Unit() = default;

                explicit Unit( std::string name,
                               std::vector<std::string> aliases = {},
                               const Unit *reference = nullptr,
                               double scale = 1.0, double prescale = 0.0,
                               double postscale = 0.0 ) :
                    _name { std::move( name ) },
                    _aliases { std::move( aliases ) },
                    _scale { scale },
                    _prescale_offset { prescale },
                    _postscale_offset { postscale },
                    _reference { reference } {}

                virtual ~Unit() = default;

                virtual std::string name() const { return _name; }

                virtual const std::vector<std::string>& aliases() const {
                    return _aliases;
                }

                virtual const Unit *reference() const {
                    return ( _reference == nullptr ? this : _reference );
                }

                virtual const Unit *base_reference() const {
                    if (is_base_reference()) {
                        return this;
                    } else {
                        return _reference->base_reference();
                    }
                }

                virtual bool equals( const Unit *other ) const {
                    if (other == nullptr) {
                        return false;
                    }
                    bool isbase1 = this->is_base_reference();
                    bool isbase2 = other->is_base_reference();

                    if (isbase1 != isbase2) {
                        return false;
                    } else if (isbase1 && isbase2) {
                        return ( this->name() == other->name() );
                    } else {
                        return ( this->reference()->equals(
                                   other->reference() ) )
                            && ( NCPA::math::within( this->_scale,
                                                     other->_scale, 1e-12 ) )
                            && ( NCPA::math::within( this->_prescale_offset,
                                                     other->_prescale_offset,
                                                     1e-12 ) )
                            && ( NCPA::math::within( this->_postscale_offset,
                                                     other->_postscale_offset,
                                                     1e-12 ) );
                    }
                }

                virtual bool equals( const Unit& other ) const {
                    return this->equals( &other );
                }

                virtual bool is_convertible_to( const Unit& other ) const {
                    return base_reference()->equals(
                        *( other.base_reference() ) );
                }

                virtual bool is_base_reference() const {
                    return ( _reference == nullptr );
                }

                InvalidConversion invalid_conversion(
                    const Unit& target ) const {
                    return InvalidConversion( "Cannot convert from "
                                              + this->to_string() + " to "
                                              + target.to_string() );
                }

                template<typename T>
                T convert_to( const T& value, std::string_view target ) const {
                    return convert_to<T>(
                        value, details::_units_from_string( target ) );
                }

                template<typename T>
                T convert_to( const T& value, const Unit *target ) const {
                    if (target == nullptr) {
                        throw UnitsNotSet(
                            "Null units passed to convert_to()" );
                    } else {
                        return convert_to<T>( value, *target );
                    }
                }

                template<typename T>
                T convert_to( const T& value, const Unit& target ) const {
                    static_assert( supports_units_v<T>,
                                   "Type does not support units" );

                    if (!this->is_convertible_to( target )) {
                        throw this->invalid_conversion( target );
                    }
                    if (target.equals( this )) {
                        return value;
                    }

                    const bool direct_to_ref = target.equals( reference() );
                    if constexpr (is_unit_convertible_container_v<T>) {
                        T converted;
                        if constexpr (NCPA::types::is_std_vector_v<T>) {
                            converted.reserve( value.size() );
                        }
                        std::transform(
                            value.begin(), value.end(),
                            std::back_inserter( converted ),
                            [ this, &target, direct_to_ref ]( const auto& v ) {
                                return this->_convert_scalar_unchecked(
                                    v, target, direct_to_ref );
                            } );
                        return converted;
                    } else {
                        return this->_convert_scalar_unchecked(
                            value, target, direct_to_ref );
                    }
                }

                template<typename InputIterator, typename OutputIterator>
                void convert_to( InputIterator ibegin, InputIterator iend,
                                 OutputIterator out,
                                 const Unit& target ) const {
                    if (!this->is_convertible_to( target )) {
                        throw this->invalid_conversion( target );
                    }
                    if (target.equals( this )) {
                        std::copy( ibegin, iend, out );
                        return;
                    }
                    const bool direct_to_ref = target.equals( reference() );
                    std::transform(
                        ibegin, iend, out,
                        [ this, &target, direct_to_ref ]( const auto& value ) {
                            return this->_convert_scalar_unchecked(
                                value, target, direct_to_ref );
                        } );
                }

                double to_reference( double value ) const {
                    return ( value + _prescale_offset ) * _scale
                         + _postscale_offset;
                }

                double to_base_reference( double value ) const {
                    if (is_base_reference()) {
                        return value;
                    } else {
                        return _reference->to_base_reference(
                            this->to_reference( value ) );
                    }
                }

                double from_reference( double value ) const {
                    return ( ( value - _postscale_offset ) / _scale )
                         - _prescale_offset;
                }

                double from_base_reference( double value ) const {
                    if (is_base_reference()) {
                        return value;
                    } else {
                        return from_reference(
                            _reference->from_base_reference( value ) );
                    }
                }

                friend std::ostream& operator<<( std::ostream& output,
                                                 const Unit& D ) {
                    output << D._name;
                    return output;
                }

                std::string to_string() const { return _name; }

            private:
                template<typename T>
                T _convert_scalar_unchecked( const T& value,
                                             const Unit& target,
                                             bool direct_to_ref ) const {
                    if constexpr (NCPA::types::is_complex_v<T>) {
                        using S = typename T::value_type;
                        if (direct_to_ref) {
                            return T {
                                static_cast<S>( this->to_reference(
                                    static_cast<double>( value.real() ) ) ),
                                static_cast<S>( this->to_reference(
                                    static_cast<double>( value.imag() ) ) )
                            };
                        } else {
                            return T {
                                static_cast<S>( target.from_base_reference(
                                    this->to_base_reference(
                                        static_cast<double>(
                                            value.real() ) ) ) ),
                                static_cast<S>( target.from_base_reference(
                                    this->to_base_reference(
                                        static_cast<double>(
                                            value.imag() ) ) ) )
                            };
                        }
                    } else {
                        if (direct_to_ref) {
                            return static_cast<T>( this->to_reference(
                                static_cast<double>( value ) ) );
                        } else {
                            return static_cast<T>( target.from_base_reference(
                                this->to_base_reference(
                                    static_cast<double>( value ) ) ) );
                        }
                    }
                }

                std::string _name;
                std::vector<std::string> _aliases;
                double _scale            = 1.0;
                double _prescale_offset  = 0.0;
                double _postscale_offset = 0.0;

                const Unit *_reference = nullptr;
        };

        // Standard units
        inline const Unit METERS( "m", { "meters" } );
        inline const Unit KELVIN( "K", { "Kelvin", "degK" } );
        inline const Unit METERS_PER_SECOND( "m/s",
                                             { "meters per second", "mps",
                                               "meters/second", "m/sec",
                                               "m s-1" } );
        inline const Unit PASCALS( "Pa", { "Pascals" } );
        inline const Unit KILOGRAMS_PER_CUBIC_METER(
            "kg/m3", { "kilograms per cubic meter", "kgpm3" } );
        inline const Unit DECIBELS_PER_METER( "dB/m", { "decibels per meter",
                                                        "dB/meter" } );
        inline const Unit KILOGRAMS( "kg", { "kilograms" } );
        inline const Unit SECONDS( "s", { "seconds", "sec" } );
        inline const Unit RADIANS( "rad", { "radians" } );

        // derived units
        inline const Unit KILOMETERS( "km", { "kilometers" }, &METERS,
                                      1000.0 );
        inline const Unit MILLIMETERS( "mm", { "millimeters" }, &METERS,
                                       0.001 );
        inline const Unit CENTIMETERS( "cm", { "centimeters" }, &METERS,
                                       0.01 );
        inline const Unit CELSIUS( "C", { "Celsius", "degrees C", "degC" },
                                   &KELVIN, 1.0, 273.15 );
        inline const Unit FAHRENHEIT( "F",
                                      { "degrees F", "Fahrenheit", "degF" },
                                      &CELSIUS, 5.0 / 9.0, -32.0 );
        inline const Unit KILOMETERS_PER_SECOND( "km/s",
                                                 { "kilometers per second",
                                                   "kmps", "km/sec",
                                                   "kilometers/second" },
                                                 &METERS_PER_SECOND, 1000.0 );
        inline const Unit HECTOPASCALS( "hPa", { "hectopascals" }, &PASCALS,
                                        100.0 );
        inline const Unit MILLIBARS( "mbar", { "millibars" }, &HECTOPASCALS,
                                     1.0 );
        inline const Unit ATMOSPHERES( "atm", { "atmospheres" }, &PASCALS,
                                       101325.0 );
        inline const Unit GRAMS_PER_CUBIC_CENTIMETER(
            "g/cm3", { "grams per cubic centimeter", "gpcm3" },
            &KILOGRAMS_PER_CUBIC_METER, 1000.0 );
        inline const Unit NEPERS_PER_METER( "np/m",
                                            { "nepers/meter",
                                              "nepers per meter" },
                                            &DECIBELS_PER_METER, 8.685889638 );
        inline const Unit DECIBELS_PER_KILOMETER(
            "dB/km", { "dB/kilometer", "dB per kilometer" },
            &DECIBELS_PER_METER, 0.001 );
        inline const Unit GRAMS( "g", { "grams" }, &KILOGRAMS, 0.001 );
        inline const Unit DAYS( "day", {}, &SECONDS, 86400.0 );
        inline const Unit MINUTES( "min", { "minutes" }, &SECONDS, 60.0 );
        inline const Unit HOURS( "hour", { "hr" }, &SECONDS, 3600.0 );
        inline const Unit DEGREES( "deg", { "degrees" }, &RADIANS,
                                   NCPA::constants::pi_v<double> / 180.0 );

        namespace details {
            class units_map_t
                : public std::unordered_map<std::string, const Unit *> {
                public:
                    units_map_t() { this->init_units(); }

                    void init_units() {
                        if (this->empty()) {
                            register_unit( METERS );
                            register_unit( KELVIN );
                            register_unit( METERS_PER_SECOND );
                            register_unit( PASCALS );
                            register_unit( KILOGRAMS_PER_CUBIC_METER );
                            register_unit( DECIBELS_PER_METER );
                            register_unit( KILOGRAMS );
                            register_unit( SECONDS );
                            register_unit( RADIANS );

                            register_unit( KILOMETERS );
                            register_unit( CENTIMETERS );
                            register_unit( MILLIMETERS );
                            register_unit( CELSIUS );
                            register_unit( FAHRENHEIT );
                            register_unit( KILOMETERS_PER_SECOND );
                            register_unit( HECTOPASCALS );
                            register_unit( MILLIBARS );
                            register_unit( ATMOSPHERES );
                            register_unit( GRAMS_PER_CUBIC_CENTIMETER );
                            register_unit( NEPERS_PER_METER );
                            register_unit( DECIBELS_PER_KILOMETER );
                            register_unit( GRAMS );
                            register_unit( DAYS );
                            register_unit( MINUTES );
                            register_unit( HOURS );
                            register_unit( DEGREES );
                        }
                    }

                    void register_unit( const Unit& u ) {
                        this->_add_unit_to_map( u.name(), &u );
                        for (const auto& alias : u.aliases()) {
                            this->_add_unit_to_map( alias, &u );
                        }
                    }

                    void _add_unit_to_map( const std::string& key,
                                           const Unit *u ) {
                        std::string capskey = NCPA::strings::to_upper( key );
                        if (this->find( capskey ) == this->end()) {
                            this->emplace( std::move( capskey ), u );
                            _registered_strings.push_back( key );
                        } else {
                            std::ostringstream oss;
                            oss << "Unit with name or alias " << key
                                << " is already registered";
                            throw std::invalid_argument( oss.str() );
                        }
                    }

                    const std::vector<std::string>& registered_strings()
                        const noexcept {
                        return _registered_strings;
                    }

                private:
                    std::vector<std::string> _registered_strings;
            };

            inline units_map_t& _units_map() {
                static units_map_t map;
                return map;
            }

            inline const Unit *_units_from_string( std::string_view key ) {
                return _units_map().at(
                    NCPA::strings::to_upper( std::string { key } ) );
            }

        }  // namespace details

        class Units {
            public:
                template<typename T,
                         typename = std::enable_if_t<
                             NCPA::types::is_iterable_v<T>>>
                static T convert( const T& values, std::string_view from,
                                  std::string_view to ) {
                    return Units::from_string( from )->convert_to<T>(
                        values, *( Units::from_string( to ) ) );
                }

                template<typename InputIterator, typename OutputIterator>
                static void convert( InputIterator ibegin, InputIterator iend,
                                     OutputIterator iout,
                                     std::string_view from,
                                     std::string_view to ) {
                    Units::from_string( from )->convert_to(
                        ibegin, iend, iout, *( Units::from_string( to ) ) );
                }

                // scalar version, string lookup
                static double convert( double value, std::string_view from,
                                       std::string_view to ) {
                    return Units::from_string( from )->convert_to(
                        value, *( Units::from_string( to ) ) );
                }

                static void register_unit( const Unit& u ) {
                    NCPA::units::details::_units_map().register_unit( u );
                }

                static const Unit *from_string( std::string_view key ) {
                    return details::_units_from_string( key );
                }

                static bool can_convert( std::string_view u1,
                                         std::string_view u2 ) {
                    return from_string( u1 )->is_convertible_to(
                        *from_string( u2 ) );
                }

                static std::vector<std::string> valid_strings(
                    std::string_view exclude_chars = "" ) {
                    const auto& all
                        = details::_units_map().registered_strings();
                    if (exclude_chars.empty()) {
                        return all;
                    }
                    std::vector<std::string> result;
                    result.reserve( all.size() );
                    for (const auto& s : all) {
                        if (s.find_first_of( exclude_chars )
                            == std::string::npos) {
                            result.push_back( s );
                        }
                    }
                    return result;
                }
        };

        using units_ptr_t = const NCPA::units::Unit *;
    }  // namespace units
}  // namespace NCPA

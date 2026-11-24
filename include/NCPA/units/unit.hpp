#pragma once
// #include "NCPA/defines.hpp"
#include "NCPA/math.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/units/declarations.hpp"
#include "NCPA/units/exceptions.hpp"

#include <iostream>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <vector>

namespace NCPA {
    namespace units {
        class Unit {
            public:
                Unit() = default;

                Unit( std::string name, std::vector<std::string> aliases = {},
                      const Unit *reference = nullptr, double scale = 1.0,
                      double prescale = 0.0, double postscale = 0.0 ) :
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
                    // return _reference;
                }

                virtual const Unit *base_reference() const {
                    if (is_base_reference()) {
                        return this;
                    } else {
                        return _reference->base_reference();
                    }
                }

                virtual bool equals( const Unit *other ) const {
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
                auto convert_to( const T& value, const Unit* target ) const {
                    if (target == nullptr) {
                        throw UnitsNotSet("Null units passed to convert_to()");
                    } else {
                        return convert_to<T>( value, *target );
                    }
                }

                template<typename T>
                auto convert_to( const T& value, const Unit& target ) const {
                    if constexpr (NCPA::types::is_iterable_v<T>) {
                        T converted;

                        std::transform( value.begin(), value.end(),
                                        std::back_inserter( converted ),
                                        [ & ]( const auto& v ) {
                                            return convert_to( v, target );
                                        } );

                        return converted;

                    } else if constexpr (std::is_arithmetic_v<T>) {
                        if (!this->is_convertible_to( target )) {
                            throw this->invalid_conversion( target );
                        }
                        if (target.equals( this )) {
                            return value;
                        } else if (target.equals( reference() )) {
                            return this->to_reference( value );
                        } else {
                            return target.from_base_reference(
                                this->to_base_reference( value ) );
                        }
                    } else {
                        static_assert( NCPA::types::always_false_v<T>,
                                       "convert_to<T>() requires arithmetic "
                                       "or iterable type" );
                    }
                }

                // template<typename T>
                // T convert_to( T value, const Unit& target ) const {
                //     if constexpr (NCPA::types::is_iterable_v<T>) {
                //         T converted;
                //         this->convert_to( value.begin(), value.end(),
                //                           std::back_inserter( converted ),
                //                           target );
                //         return converted;
                //     } else if constexpr (std::is_arithmetic_v<T>) {
                //         if (!this->is_convertible_to( target )) {
                //             throw this->invalid_conversion( target );
                //         }
                //         if (target.equals( this )) {
                //             return value;
                //         } else if (target.equals( reference() )) {
                //             return this->to_reference( value );
                //         } else {
                //             return target.from_base_reference(
                //                 this->to_base_reference( value ) );
                //         }
                //     } else {
                //         static_assert(
                //             NCPA::types::always_false_v<T>,
                //             "convert_to<T>() requires an arithmetic or "
                //             "iterable type" );
                //     }
                // }

                // double convert_to( double value, const Unit *target ) const
                // {
                //     return this->convert_to( value, *target );
                // }

                template<typename InputIterator, typename OutputIterator>
                void convert_to( InputIterator ibegin, InputIterator iend,
                                 OutputIterator out,
                                 const Unit& target ) const {
                    std::transform(
                        ibegin, iend, out, [ & ]( const auto& value ) {
                            return this->convert_to( value, target );
                        } );
                }

                // template<typename T, typename UnitType,
                //          ENABLE_FUNCTION_IF_ITERABLE( T )>
                // T convert_to( const T& values, UnitType target ) const {
                //     T converted;
                //     this->convert_to( values.begin(), values.end(),
                //                       std::back_inserter( converted ),
                //                       target );
                //     return converted;
                // }

                // template<typename T = double, ENABLE_FUNCTION_IF_REAL( T )>
                // void convert_to( size_t N, double *values, const Unit&
                // target,
                //                  double *& converted ) const {
                //     for (size_t i = 0; i < N; i++) {
                //         converted[ i ]
                //             = this->convert_to( values[ i ], target );
                //     }
                // }

                // template<typename T = double, ENABLE_FUNCTION_IF_REAL( T )>
                // void convert_to( size_t N, double *values, const Unit
                // *target,
                //                  double *& converted ) const {
                //     this->convert_to( N, values, *target, converted );
                // }

                // template<typename T = double, ENABLE_FUNCTION_IF_REAL( T )>
                double to_reference( double value ) const {
                    return ( value + _prescale_offset ) * _scale
                         + _postscale_offset;
                }

                // template<typename T = double, ENABLE_FUNCTION_IF_REAL( T )>
                double to_base_reference( double value ) const {
                    if (is_base_reference()) {
                        return value;
                    } else {
                        return _reference->to_base_reference(
                            this->to_reference( value ) );
                    }
                }

                // template<typename T = double, ENABLE_FUNCTION_IF_REAL( T )>
                double from_reference( double value ) const {
                    return ( ( value - _postscale_offset ) / _scale )
                         - _prescale_offset;
                }

                // template<typename T = double, ENABLE_FUNCTION_IF_REAL( T )>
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
                std::string _name;
                std::vector<std::string> _aliases;
                double _scale;
                double _prescale_offset;
                double _postscale_offset;

                const Unit *_reference = nullptr;
        };

        // class NullUnit : public Unit {
        //     public:
        //         NullUnit() {}
        //         virtual ~NullUnit() {}
        //         virtual const std::string& name() const override { return
        //         "N/A"; } virtual const std::vector<std::string>& aliases()
        //         const override { return std::vector<std::string>(); }
        //         virtual const Unit *reference() const override { return
        //         this; } virtual bool equals( const Unit *other ) const
        //         override { return false; } virtual bool is_convertible_to(
        //         const Unit& other ) const override { return false; } virtual
        //         bool is_base_reference() const override { return true; }

        // };

        // Standard units
        // const static NullUnit UNITLESS();
        inline const Unit METERS( "m", { "meters" } );
        inline const Unit KELVIN( "K", { "Kelvin", "degK" } );
        inline const Unit METERS_PER_SECOND( "m/s",
                                             { "meters per second", "mps",
                                               "meters/second", "m/sec" } );
        inline const Unit PASCALS( "Pa", { "Pascals" } );
        inline const Unit KILOGRAMS_PER_CUBIC_METER(
            "kg/m3", { "kilograms per cubic meter", "kgpm3" } );
        inline const Unit DECIBELS_PER_METER( "dB/m", { "decibels per meter",
                                                        "dB/meter" } );
        inline const Unit KILOGRAMS( "kg", { "kilograms" } );
        inline const Unit SECONDS( "s", { "seconds", "sec" } );
        inline const Unit RADIANS( "rad", { "radians" } );
        // inline const Unit HERTZ( "Hz", {"Hertz"} );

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
            &DECIBELS_PER_METER, 1000.0 );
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
                        if (this->size() == 0) {
                            // register_unit( UNITLESS );
                            register_unit( METERS );
                            register_unit( KELVIN );
                            register_unit( METERS_PER_SECOND );
                            register_unit( PASCALS );
                            register_unit( KILOGRAMS_PER_CUBIC_METER );
                            register_unit( DECIBELS_PER_METER );
                            register_unit( KILOGRAMS );
                            register_unit( SECONDS );
                            register_unit( RADIANS );
                            // register_unit( HERTZ);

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
                            // register_unit( AZIMUTH );
                            // register_unit( AZIMUTH_RADIANS );
                            // register_unit( ANGULAR_FREQUENCY );
                        }
                    }

                    void register_unit( const Unit& u ) {
                        this->_add_unit_to_map( u.name(), &u );
                        for (auto it = u.aliases().cbegin();
                             it != u.aliases().cend(); ++it) {
                            this->_add_unit_to_map( *it, &u );
                        }
                    }

                    void _add_unit_to_map( std::string key, const Unit *u ) {
                        std::string capskey = NCPA::strings::to_upper( key );
                        if (this->find( capskey ) == this->end()) {
                            this->insert( { capskey, u } );
                            // NCPA::units::details::_units_map[ capskey ] = u;
                        } else {
                            std::ostringstream oss;
                            oss << "Unit with name or alias " << key
                                << " is already registered";
                            throw std::invalid_argument( oss.str() );
                        }
                    }
            };

            // static std::unordered_map<std::string, const Unit *> _units_map;
            inline units_map_t _units_map;
        }  // namespace details

        class Units {
            public:
                template<typename T, ENABLE_FUNCTION_IF_ITERABLE( T )>
                static T convert( T values, std::string from,
                                  std::string to ) {
                    return Units::from_string( from )->convert_to<T>(
                        values, *( Units::from_string( to ) ) );
                }

                template<typename InputIterator, typename OutputIterator>
                static void convert( InputIterator ibegin, InputIterator iend,
                                     OutputIterator iout, std::string from,
                                     std::string to ) {
                    for (auto it = ibegin; it != iend; ++it) {
                        *iout = Units::from_string( from )->convert_to(
                            *it, *( Units::from_string( to ) ) );
                    }
                }

                // scalar version, string lookup
                // template<typename T, ENABLE_FUNCTION_IF_REAL( T )>
                static double convert( double value, std::string from,
                                       std::string to ) {
                    return Units::from_string( from )->convert_to(
                        value, *( Units::from_string( to ) ) );
                }

                // array version, string lookup
                // template<typename T, ENABLE_FUNCTION_IF_REAL( T )>
                // static void convert( size_t N, double *values,
                //                      std::string from, std::string to,
                //                      double *& converted ) {
                //     Units::from_string( from )->convert_to(
                //         N, values, *( Units::from_string( to ) ), converted
                //         );
                // }

                static void register_unit( const Unit& u ) {
                    NCPA::units::details::_units_map.register_unit( u );
                }

                static const Unit *from_string( const std::string& key ) {
                    // init_map();
                    return NCPA::units::details::_units_map.at(
                        NCPA::strings::to_upper( key ) );
                }

                static bool can_convert( const std::string& u1,
                                         const std::string& u2 ) {
                    return from_string( u1 )->is_convertible_to(
                        *from_string( u2 ) );
                }

            private:
                static void _add_unit_to_map( std::string key,
                                              const Unit *u ) {
                    std::string capskey = NCPA::strings::to_upper( key );
                    if (NCPA::units::details::_units_map.find( capskey )
                        == NCPA::units::details::_units_map.end()) {
                        NCPA::units::details::_units_map[ capskey ] = u;
                    } else {
                        std::ostringstream oss;
                        oss << "Unit with name or alias " << key
                            << " is already registered";
                        throw std::invalid_argument( oss.str() );
                    }
                }
        };

        using units_ptr_t = const NCPA::units::Unit *;
        // typedef const NCPA::units::Unit *units_ptr_t;
    }  // namespace units
}  // namespace NCPA

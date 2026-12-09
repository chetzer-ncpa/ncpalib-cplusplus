/**
 * @file NCPA/units/unit.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical
 * Acoustics, the University of Mississippi
 * @date December 8, 2026
 * @version 2.0.0
 * @brief Physical unit representation, built-in unit definitions, and global
 * conversion registry.
 *
 * Defines `NCPA::units::Unit` for representing base and derived physical units
 * using callable conversion functions (or multiplicative scale factors),
 * pre-defined standard and derived unit constants, and `NCPA::units::Units`
 * for case-insensitive string lookup and conversion.
 *
 * @code{.cpp}
 * #include "NCPA/units/unit.hpp"
 * #include <cmath>
 * #include <vector>
 *
 * using namespace NCPA::units;
 *
 * double speed_kmps = METERS_PER_SECOND.convert_to( 340.0,
 * KILOMETERS_PER_SECOND ); std::vector<double> temps_c = { 0.0, 20.0, 100.0 };
 * auto temps_f = Units::convert( temps_c, "C", "F" );
 *
 * // Custom derived unit defined with forward and inverse lambdas
 * Unit rankine( "R", { "Rankine" }, &KELVIN,
 *               []( double r ) { return r * 5.0 / 9.0; },
 *               []( double k ) { return k * 9.0 / 5.0; } );
 * @endcode
 */
#pragma once
#include "NCPA/arrays.hpp"
#include "NCPA/geographic.hpp"
#include "NCPA/math.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/units/declarations.hpp"
#include "NCPA/units/exceptions.hpp"

#include <algorithm>
#include <functional>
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

        /**
         * @brief Represents a physical unit and its conversion to and from a
         * reference unit.
         *
         * A `Unit` is either a base reference unit (`reference == nullptr`) or
         * a derived unit defined relative to another `Unit` via forward
         * (`to_reference`) and inverse (`from_reference`) conversion callables
         * (or a simple multiplicative scale factor). Conversions between any
         * two derived units sharing the same base reference unit are performed
         * automatically through the reference chain.
         */
        class Unit {
            public:
                /**
                 * @brief Callable type used for forward (`to_reference`) and
                 * inverse (`from_reference`) scalar unit conversions.
                 */
                using conversion_fn_t = std::function<double( double )>;

                /**
                 * @brief Default-constructs an unnamed base unit with identity
                 * conversion.
                 */
                Unit() = default;

                /**
                 * @brief Constructs a base reference physical unit.
                 * @param name Primary canonical name or symbol for the unit
                 * (e.g., `"m"`, `"K"`).
                 * @param aliases Alternative string names or symbols
                 * recognized for this unit.
                 */
                explicit Unit( std::string name,
                               std::vector<std::string> aliases = {} ) :
                    _name { std::move( name ) },
                    _aliases { std::move( aliases ) },
                    _reference { nullptr } {}

                /**
                 * @brief Constructs a derived physical unit defined by forward
                 * and inverse conversion callables.
                 * @param name Primary canonical name or symbol for the unit
                 * (e.g., `"C"`, `"F"`).
                 * @param aliases Alternative string names or symbols
                 * recognized for this unit.
                 * @param reference Pointer to the reference unit from which
                 * this unit is derived, or `nullptr` for a base unit.
                 * @param to_ref Callable converting a scalar value from this
                 * unit to `*reference`.
                 * @param from_ref Callable converting a scalar value from
                 * `*reference` into this unit.
                 * @throws std::invalid_argument If `reference != nullptr` and
                 * either `to_ref` or `from_ref` is empty.
                 */
                Unit( std::string name, std::vector<std::string> aliases,
                      const Unit *reference, conversion_fn_t to_ref,
                      conversion_fn_t from_ref ) :
                    _name { std::move( name ) },
                    _aliases { std::move( aliases ) },
                    _to_reference { std::move( to_ref ) },
                    _from_reference { std::move( from_ref ) },
                    _reference { reference } {
                    if (_reference != nullptr
                        && ( !_to_reference || !_from_reference )) {
                        throw std::invalid_argument(
                            "Derived Unit requires both to_reference and "
                            "from_reference conversion functions" );
                    }
                }

                /**
                 * @brief Convenience constructor for a derived physical unit
                 * related to its reference by a multiplicative scale factor.
                 *
                 * Defines `to_reference(v) = v * scale` and `from_reference(v)
                 * = v / scale`.
                 *
                 * @param name Primary canonical name or symbol for the unit
                 * (e.g., `"km"`, `"mm"`).
                 * @param aliases Alternative string names or symbols
                 * recognized for this unit.
                 * @param reference Pointer to the reference unit from which
                 * this unit is derived, or `nullptr` for a base unit.
                 * @param scale Non-zero multiplicative scale factor converting
                 * this unit to `*reference` (defaults to `1.0`).
                 * @throws std::invalid_argument If `scale == 0.0`.
                 */
                Unit( std::string name, std::vector<std::string> aliases,
                      const Unit *reference, double scale = 1.0 ) :
                    Unit( std::move( name ), std::move( aliases ), reference,
                          _make_scale_to_ref( scale ),
                          _make_scale_from_ref( scale ) ) {}

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~Unit() = default;

                /**
                 * @brief Returns the canonical name of this unit.
                 * @return The unit name string.
                 */
                virtual std::string name() const { return _name; }

                /**
                 * @brief Returns the list of alternative alias strings for
                 * this unit.
                 * @return Const reference to the vector of alias strings.
                 */
                virtual const std::vector<std::string>& aliases() const {
                    return _aliases;
                }

                /**
                 * @brief Returns the immediate reference unit, or `this` if
                 * this unit is a base unit.
                 * @return Pointer to the reference `Unit`.
                 */
                virtual const Unit *reference() const {
                    return ( _reference == nullptr ? this : _reference );
                }

                /**
                 * @brief Traverses the reference chain and returns the root
                 * base reference unit.
                 * @return Pointer to the base reference `Unit`.
                 */
                virtual const Unit *base_reference() const {
                    if (is_base_reference()) {
                        return this;
                    } else {
                        return _reference->base_reference();
                    }
                }

                /**
                 * @brief Tests whether this unit is equivalent to another unit
                 * pointer.
                 * @param other Pointer to the unit to compare against (returns
                 * `false` if `nullptr`).
                 * @return `true` if both pointers refer to the same `Unit`
                 * instance, or if both units share the same canonical name and
                 * equivalent reference chains.
                 */
                virtual bool equals( const Unit *other ) const {
                    if (other == nullptr) {
                        return false;
                    }
                    if (this == other) {
                        return true;
                    }
                    bool isbase1 = this->is_base_reference();
                    bool isbase2 = other->is_base_reference();

                    if (isbase1 != isbase2) {
                        return false;
                    } else if (isbase1 && isbase2) {
                        return ( this->name() == other->name() );
                    } else {
                        return ( this->name() == other->name() )
                            && ( this->reference()->equals(
                                other->reference() ) );
                    }
                }

                /**
                 * @brief Tests whether this unit is equivalent to another
                 * unit.
                 * @param other Reference to the unit to compare against.
                 * @return `true` if the two units are equivalent.
                 */
                virtual bool equals( const Unit& other ) const {
                    return this->equals( &other );
                }

                /**
                 * @brief Checks whether values in this unit can be converted
                 * to `other`.
                 * @param other Target unit to check compatibility with.
                 * @return `true` if both units share the same base reference
                 * unit.
                 */
                virtual bool is_convertible_to( const Unit& other ) const {
                    return base_reference()->equals(
                        *( other.base_reference() ) );
                }

                /**
                 * @brief Indicates whether this unit is a base reference unit.
                 * @return `true` if no parent reference unit is set.
                 */
                virtual bool is_base_reference() const {
                    return ( _reference == nullptr );
                }

                /**
                 * @brief Constructs an `InvalidConversion` exception
                 * describing a failed conversion to `target`.
                 * @param target The incompatible target unit.
                 * @return An `InvalidConversion` exception object with a
                 * descriptive message.
                 */
                InvalidConversion invalid_conversion(
                    const Unit& target ) const {
                    return InvalidConversion( "Cannot convert from "
                                              + this->to_string() + " to "
                                              + target.to_string() );
                }

                /**
                 * @brief Converts a scalar or iterable container from this
                 * unit to a unit identified by name.
                 * @tparam T A scalar or container type satisfying
                 * `supports_units_v<T>`.
                 * @param value Value or container of values in this unit.
                 * @param target Name or alias of the destination unit.
                 * @return The converted value or container.
                 * @throws std::out_of_range If `target` is not a registered
                 * unit string.
                 * @throws InvalidConversion If this unit cannot be converted
                 * to `target`.
                 */
                template<typename T>
                T convert_to( const T& value, std::string_view target ) const {
                    return convert_to<T>(
                        value, details::_units_from_string( target ) );
                }

                /**
                 * @brief Converts a scalar or iterable container from this
                 * unit to a target unit pointer.
                 * @tparam T A scalar or container type satisfying
                 * `supports_units_v<T>`.
                 * @param value Value or container of values in this unit.
                 * @param target Non-null pointer to the destination unit.
                 * @return The converted value or container.
                 * @throws UnitsNotSet If `target` is `nullptr`.
                 * @throws InvalidConversion If this unit cannot be converted
                 * to `*target`.
                 */
                template<typename T>
                T convert_to( const T& value, const Unit *target ) const {
                    if (target == nullptr) {
                        throw UnitsNotSet(
                            "Null units passed to convert_to()" );
                    } else {
                        return convert_to<T>( value, *target );
                    }
                }

                /**
                 * @brief Converts a scalar or iterable container from this
                 * unit to `target`.
                 * @tparam T A scalar or container type satisfying
                 * `supports_units_v<T>`.
                 * @param value Value or container of values in this unit.
                 * @param target Destination unit.
                 * @return The converted value or container.
                 * @throws InvalidConversion If this unit cannot be converted
                 * to `target`.
                 */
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

                /**
                 * @brief Converts a range of values from this unit to
                 * `target`, writing results to an output iterator.
                 * @tparam InputIterator Input iterator type over
                 * unit-convertible values.
                 * @tparam OutputIterator Output iterator type receiving the
                 * converted values.
                 * @param ibegin Iterator to the start of the input range.
                 * @param iend Past-the-end iterator for the input range.
                 * @param out Output iterator where converted values are
                 * written (may alias `ibegin` for in-place conversion).
                 * @param target Destination unit.
                 * @throws InvalidConversion If this unit cannot be converted
                 * to `target`.
                 */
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

                /**
                 * @brief Converts a scalar value from this unit to its
                 * immediate reference unit.
                 * @param value Value expressed in this unit.
                 * @return Equivalent value expressed in the immediate
                 * reference unit.
                 */
                double to_reference( double value ) const {
                    return _to_reference ? _to_reference( value ) : value;
                }

                /**
                 * @brief Converts a scalar value from this unit to its root
                 * base reference unit.
                 * @param value Value expressed in this unit.
                 * @return Equivalent value expressed in the base reference
                 * unit.
                 */
                double to_base_reference( double value ) const {
                    if (is_base_reference()) {
                        return value;
                    } else {
                        return _reference->to_base_reference(
                            this->to_reference( value ) );
                    }
                }

                /**
                 * @brief Converts a scalar value from the immediate reference
                 * unit into this unit.
                 * @param value Value expressed in the immediate reference
                 * unit.
                 * @return Equivalent value expressed in this unit.
                 */
                double from_reference( double value ) const {
                    return _from_reference ? _from_reference( value ) : value;
                }

                /**
                 * @brief Converts a scalar value from the root base reference
                 * unit into this unit.
                 * @param value Value expressed in the base reference unit.
                 * @return Equivalent value expressed in this unit.
                 */
                double from_base_reference( double value ) const {
                    if (is_base_reference()) {
                        return value;
                    } else {
                        return from_reference(
                            _reference->from_base_reference( value ) );
                    }
                }

                /**
                 * @brief Writes the canonical name of a `Unit` to an output
                 * stream.
                 * @param output Destination output stream.
                 * @param D Unit whose name is written.
                 * @return Reference to `output`.
                 */
                friend std::ostream& operator<<( std::ostream& output,
                                                 const Unit& D ) {
                    output << D._name;
                    return output;
                }

                /**
                 * @brief Returns the string representation (canonical name) of
                 * this unit.
                 * @return The unit name string.
                 */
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

                static conversion_fn_t _make_scale_to_ref( double scale ) {
                    if (scale == 0.0) {
                        throw std::invalid_argument(
                            "Unit scale factor cannot be zero" );
                    }
                    return [ scale ]( double value ) { return value * scale; };
                }

                static conversion_fn_t _make_scale_from_ref( double scale ) {
                    if (scale == 0.0) {
                        throw std::invalid_argument(
                            "Unit scale factor cannot be zero" );
                    }
                    return [ scale ]( double value ) { return value / scale; };
                }

                std::string _name;
                std::vector<std::string> _aliases;
                conversion_fn_t _to_reference;
                conversion_fn_t _from_reference;

                const Unit *_reference = nullptr;
        };

        // Standard units
        inline const Unit METERS(
            "m", { "meters" } );  ///< Base length unit: meters (`"m"`).
        inline const Unit KELVIN(
            "K", { "Kelvin",
                   "degK" } );  ///< Base temperature unit: Kelvin (`"K"`).
        inline const Unit METERS_PER_SECOND(
            "m/s", { "meters per second", "mps", "meters/second", "m/sec",
                     "m s-1" } );   ///< Base velocity unit: meters per second
                                    ///< (`"m/s"`).
        inline const Unit PASCALS(
            "Pa", { "Pascals" } );  ///< Base pressure unit: Pascals (`"Pa"`).
        inline const Unit KILOGRAMS_PER_CUBIC_METER(
            "kg/m3", { "kilograms per cubic meter",
                       "kgpm3" } );  ///< Base density unit: kilograms per
                                     ///< cubic meter (`"kg/m3"`).
        inline const Unit DECIBELS_PER_METER(
            "dB/m", { "decibels per meter",
                      "dB/meter" } );  ///< Base attenuation unit: decibels per
                                       ///< meter (`"dB/m"`).
        inline const Unit KILOGRAMS(
            "kg", { "kilograms" } );   ///< Base mass unit: kilograms (`"kg"`).
        inline const Unit SECONDS(
            "s", { "seconds", "sec" } );  ///< Base time unit: seconds (`"s"`).
        inline const Unit RADIANS(
            "rad", { "radians" } );  ///< Base angle unit: radians (`"rad"`).

        // derived units
        inline const Unit KILOMETERS(
            "km", { "kilometers" }, &METERS,
            1000.0 );  ///< Derived length unit: kilometers (`"km"`, 1000 m).
        inline const Unit MILLIMETERS(
            "mm", { "millimeters" }, &METERS,
            0.001 );  ///< Derived length unit: millimeters (`"mm"`, 0.001 m).
        inline const Unit CENTIMETERS(
            "cm", { "centimeters" }, &METERS,
            0.01 );  ///< Derived length unit: centimeters (`"cm"`, 0.01 m).
        inline const Unit HAVERSINE_DEGREES(
            "degH",
            { "degree_north", "degree_east", "degrees_north", "degrees_east" },
            &METERS,
            2000.0 * NCPA::constants::pi_v<double>
                * NCPA::geographic::earthradius() / 360.0 );
        inline const Unit CELSIUS(
            "C", { "Celsius", "degrees C", "degC" }, &KELVIN,
            []( double c ) { return c + 273.15; },
            []( double k ) {
                return k - 273.15;
            } );  ///< Derived temperature unit: degrees Celsius (`"C"`).
        inline const Unit FAHRENHEIT(
            "F", { "degrees F", "Fahrenheit", "degF" }, &CELSIUS,
            []( double f ) { return ( f - 32.0 ) * 5.0 / 9.0; },
            []( double c ) {
                return c * 9.0 / 5.0 + 32.0;
            } );  ///< Derived temperature unit: degrees Fahrenheit (`"F"`).
        inline const Unit KILOMETERS_PER_SECOND(
            "km/s",
            { "kilometers per second", "kmps", "km/sec", "kilometers/second" },
            &METERS_PER_SECOND,
            1000.0 );  ///< Derived velocity unit: kilometers per second
                       ///< (`"km/s"`).
        inline const Unit HECTOPASCALS(
            "hPa", { "hectopascals" }, &PASCALS,
            100.0 );  ///< Derived pressure unit: hectopascals (`"hPa"`, 100
                      ///< Pa).
        inline const Unit MILLIBARS(
            "mbar", { "millibars" }, &HECTOPASCALS,
            1.0 );  ///< Derived pressure unit: millibars (`"mbar"`, 1 hPa).
        inline const Unit ATMOSPHERES(
            "atm", { "atmospheres" }, &PASCALS,
            101325.0 );  ///< Derived pressure unit: standard atmospheres
                         ///< (`"atm"`, 101325 Pa).
        inline const Unit GRAMS_PER_CUBIC_CENTIMETER(
            "g/cm3", { "grams per cubic centimeter", "gpcm3" },
            &KILOGRAMS_PER_CUBIC_METER,
            1000.0 );  ///< Derived density unit: grams per cubic centimeter
                       ///< (`"g/cm3"`).
        inline const Unit NEPERS_PER_METER(
            "np/m", { "nepers/meter", "nepers per meter" },
            &DECIBELS_PER_METER,
            8.685889638 );  ///< Derived attenuation unit: nepers per meter
                            ///< (`"np/m"`).
        inline const Unit DECIBELS_PER_KILOMETER(
            "dB/km", { "dB/kilometer", "dB per kilometer" },
            &DECIBELS_PER_METER,
            0.001 );  ///< Derived attenuation unit: decibels per kilometer
                      ///< (`"dB/km"`).
        inline const Unit GRAMS(
            "g", { "grams" }, &KILOGRAMS,
            0.001 );  ///< Derived mass unit: grams (`"g"`, 0.001 kg).
        inline const Unit DAYS(
            "day", {}, &SECONDS,
            86400.0 );  ///< Derived time unit: days (`"day"`, 86400 s).
        inline const Unit MINUTES(
            "min", { "minutes" }, &SECONDS,
            60.0 );  ///< Derived time unit: minutes (`"min"`, 60 s).
        inline const Unit HOURS(
            "hour", { "hr" }, &SECONDS,
            3600.0 );  ///< Derived time unit: hours (`"hour"`, 3600 s).
        inline const Unit DEGREES(
            "deg", { "degrees" }, &RADIANS,
            NCPA::constants::pi_v<double>
                / 180.0 );  ///< Derived angle unit: degrees (`"deg"`).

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

        /**
         * @brief Static utility class providing global unit registration,
         * lookup, and conversion.
         *
         * Maintains a case-insensitive registry of all standard, derived, and
         * user-registered `Unit` instances and provides convenience methods to
         * convert scalars, containers, and iterator ranges by unit name.
         */
        class Units {
            public:
                /**
                 * @brief Converts all elements in an iterable container from
                 * one unit to another.
                 * @tparam T Iterable container type supporting unit
                 * conversion.
                 * @param values Container of values to convert.
                 * @param from Source unit name or alias.
                 * @param to Destination unit name or alias.
                 * @return New container holding the converted values.
                 * @throws std::out_of_range If either unit name is not
                 * registered.
                 * @throws InvalidConversion If the source and destination
                 * units are incompatible.
                 */
                template<typename T,
                         typename
                         = std::enable_if_t<NCPA::types::is_iterable_v<T>>>
                static T convert( const T& values, std::string_view from,
                                  std::string_view to ) {
                    return Units::from_string( from )->convert_to<T>(
                        values, *( Units::from_string( to ) ) );
                }

                /**
                 * @brief Converts a range of values between two named units
                 * and writes them to an output iterator.
                 * @tparam InputIterator Input iterator type.
                 * @tparam OutputIterator Output iterator type.
                 * @param ibegin Start of the input range.
                 * @param iend Past-the-end iterator of the input range.
                 * @param iout Output iterator receiving converted values.
                 * @param from Source unit name or alias.
                 * @param to Destination unit name or alias.
                 * @throws std::out_of_range If either unit name is not
                 * registered.
                 * @throws InvalidConversion If the source and destination
                 * units are incompatible.
                 */
                template<typename InputIterator, typename OutputIterator>
                static void convert( InputIterator ibegin, InputIterator iend,
                                     OutputIterator iout,
                                     std::string_view from,
                                     std::string_view to ) {
                    Units::from_string( from )->convert_to(
                        ibegin, iend, iout, *( Units::from_string( to ) ) );
                }

                /**
                 * @brief Converts a scalar `double` value between two named
                 * units.
                 * @param value Scalar value in the source unit.
                 * @param from Source unit name or alias.
                 * @param to Destination unit name or alias.
                 * @return Converted scalar value in the destination unit.
                 * @throws std::out_of_range If either unit name is not
                 * registered.
                 * @throws InvalidConversion If the source and destination
                 * units are incompatible.
                 */
                // scalar version, string lookup
                static double convert( double value, std::string_view from,
                                       std::string_view to ) {
                    return Units::from_string( from )->convert_to(
                        value, *( Units::from_string( to ) ) );
                }

                /**
                 * @brief Registers a custom `Unit` (and its aliases) in the
                 * global unit registry.
                 *
                 * The registered `Unit` object must remain alive for the
                 * lifetime of any lookups referencing it.
                 *
                 * @param u Unit instance to register.
                 * @throws std::invalid_argument If the unit name or any of its
                 * aliases is already registered.
                 */
                static void register_unit( const Unit& u ) {
                    NCPA::units::details::_units_map().register_unit( u );
                }

                /**
                 * @brief Looks up a registered `Unit` by name or alias
                 * (case-insensitive).
                 * @param key Unit name or alias string.
                 * @return Pointer to the matching `Unit`.
                 * @throws std::out_of_range If `key` is not found in the
                 * registry.
                 */
                static const Unit *from_string( std::string_view key ) {
                    return details::_units_from_string( key );
                }

                /**
                 * @brief Checks whether two named units are mutually
                 * convertible.
                 * @param u1 First unit name or alias.
                 * @param u2 Second unit name or alias.
                 * @return `true` if both units share the same base reference
                 * unit.
                 * @throws std::out_of_range If either unit string is not
                 * registered.
                 */
                static bool can_convert( std::string_view u1,
                                         std::string_view u2 ) {
                    return from_string( u1 )->is_convertible_to(
                        *from_string( u2 ) );
                }

                /**
                 * @brief Returns all registered unit names and aliases,
                 * optionally excluding strings containing specific characters.
                 * @param exclude_chars Characters to filter out; any string
                 * containing any character in `exclude_chars` is omitted.
                 * @return Vector of registered unit strings matching the
                 * filter.
                 */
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

        /**
         * @brief Convenience pointer alias for a non-owning pointer to a
         * `Unit`.
         */
        using units_ptr_t = const NCPA::units::Unit *;
    }  // namespace units
}  // namespace NCPA

#pragma once

#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/exceptions.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/types.hpp"
#include "NCPA/units.hpp"

#include <complex>
#include <cstdint>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

namespace NCPA {
    namespace config {
        using NCPA::types::is_complex_v;
        using NCPA::types::is_std_vector_v;
        using NCPA::units::supports_units_v;

        class Parameter {
            public:
                using complex_t = std::complex<double>;

                using value_type = std::variant<
                    bool, int64_t, uint64_t, double, std::string, complex_t,
                    std::vector<uint8_t>, std::vector<int64_t>,
                    std::vector<uint64_t>, std::vector<double>,
                    std::vector<std::string>, std::vector<complex_t>>;

                Parameter() = default;

                template<typename T>
                Parameter( T value ) {
                    set( std::move( value ) );
                }

                template<typename T>
                Parameter( const std::string& tag, T value ) {
                    set_tag( tag );
                    set( std::move( value ) );
                }

                template<typename T>
                Parameter( T value, NCPA::units::Unit *units ) {
                    set( value, units );
                }

                template<typename T>
                Parameter( const std::string& tag, T value,
                           NCPA::units::Unit *units ) {
                    set_tag( tag );
                    set( value, units );
                }

                template<typename T>
                Parameter( const std::string& tag, T value,
                           const std::string& units ) {
                    set_tag( tag );
                    set( value, units );
                }

                template<typename T>
                Parameter( const NCPA::units::WithUnits<T>& value ) {
                    set( value );
                }

                template<typename T>
                Parameter( const std::string& tag,
                           const NCPA::units::WithUnits<T>& value ) {
                    set_tag( tag );
                    set( value );
                }

                template<typename T>
                T as() const {
                    return convert<T>( _value );
                }

                template<typename T>
                NCPA::units::WithUnits<T> as_with_units() const {
                    return NCPA::units::WithUnits<T>( convert<T>( _value ),
                                                      units() );
                }

                Parameter& convert_units( const NCPA::units::Unit *newunits ) {
                    if (!has_units() || newunits == nullptr) {
                        return *this;
                    }

                    std::visit(
                        [ & ]( auto& val ) {
                            using T = std::decay_t<decltype( val )>;

                            if constexpr (supports_units_v<T>) {
                                val = _units->convert_to( val, newunits );
                            }
                        },
                        _value );

                    _units = newunits;
                    return *this;
                }

                Parameter& convert_units( const NCPA::units::Unit &newunits ) {
                    return this->convert_units( &newunits );
                }

                Parameter& convert_units( const std::string &newunits ) {
                    return this->convert_units( NCPA::units::Units::from_string(newunits) );
                }

                template<typename T>
                T get() const {
                    return as<T>();
                }

                bool has_units() const {
                    return _units != nullptr
                        && std::visit(
                               []( const auto& val ) {
                                   using T = std::decay_t<decltype( val )>;
                                   return supports_units_v<T>;
                               },
                               _value );
                }

                template<typename T>
                Parameter& set( NCPA::units::WithUnits<T> value ) {
                    using Stored = storage_type_t<T>;
                    _value       = canonicalize<Stored>( value.get() );
                    _units       = value.get_units();
                    return *this;
                }

                template<typename T>
                Parameter& set( T value ) {
                    using Stored = storage_type_t<T>;
                    _value       = canonicalize<Stored>( value );

                    if constexpr (!(supports_units_v<Stored>)) {
                        _units = nullptr;
                    }
                    return *this;
                }

                template<typename T>
                Parameter& set( T value, NCPA::units::Unit *units ) {
                    using Stored = storage_type_t<T>;
                    _value       = canonicalize<Stored>( value );
                    _units       = units;
                    return *this;
                }

                template<typename T>
                Parameter& set( T value, const std::string& units ) {
                    using Stored = storage_type_t<T>;
                    _value       = canonicalize<Stored>( value );
                    _units       = NCPA::units::Units::from_string( units );
                    return *this;
                }

                Parameter& set_description( const std::string& desc ) {
                    _description = desc;
                    return *this;
                }

                Parameter& set_units( const NCPA::units::Unit *newunits ) {
                    if (!supports_units()) {
                        throw UnitsNotSupported(
                            "Underlying type does not support units" );
                    }
                    _units = newunits;
                    return *this;
                }

                Parameter& set_tag( const std::string& tag ) {
                    _tag = tag;
                    return *this;
                }

                bool supports_units() const {
                    return std::visit(
                        []( const auto& value ) {
                            using Stored = std::decay_t<decltype( value )>;

                            return supports_units_v<Stored>;
                        },
                        _value );
                }

                std::string tag() const { return _tag; }

                const NCPA::units::Unit *units() const { return _units; }

                template<typename T>
                T& value() {
                    return std::get<T>( _value );
                }

                template<typename T>
                const T& value() const {
                    return std::get<T>( _value );
                }

                template<typename T>
                NCPA::units::WithUnits<T> value_with_units() const {
                    return NCPA::units::WithUnits<T> { std::get<T>( _value ),
                                                       units() };
                }

            private:
                std::string _tag = "";
                value_type _value;
                const NCPA::units::Unit *_units = nullptr;
                std::string _description        = "";

                template<typename T, typename = void>
                struct storage_type {
                        using type
                            = std::remove_cv_t<std::remove_reference_t<T>>;
                };

                template<typename T>
                struct storage_type<
                    T, std::enable_if_t<std::is_same_v<T, bool>>> {
                        using type = bool;
                };

                template<typename T>
                struct storage_type<T, std::enable_if_t<std::is_enum_v<T>>> {
                        using underlying = std::underlying_type_t<T>;
                        using type = typename storage_type<underlying>::type;
                };

                template<typename T>
                struct storage_type<T,
                                    std::enable_if_t<!std::is_same_v<T, bool>
                                                     && std::is_integral_v<T>
                                                     && std::is_signed_v<T>>> {
                        using type = int64_t;
                };

                template<typename T>
                struct storage_type<
                    T, std::enable_if_t<!std::is_same_v<T, bool>
                                        && std::is_integral_v<T>
                                        && std::is_unsigned_v<T>>> {
                        using type = uint64_t;
                };

                template<typename T>
                struct storage_type<
                    T, std::enable_if_t<std::is_floating_point_v<T>>> {
                        using type = double;
                };

                // template<typename T>
                // struct storage_type<std::vector<T>, void> {
                //         using type
                //             = std::vector<typename storage_type<T>::type>;
                // };

                template<typename T, typename Alloc>
                struct storage_type<std::vector<T, Alloc>, void> {
                        using type
                            = std::vector<typename storage_type<T>::type>;
                };

                template<typename T>
                using storage_type_t =
                    typename storage_type<std::decay_t<T>>::type;

                //
                // traits
                //
                template<typename T>
                struct vector_element {};

                template<typename T, typename Alloc>
                struct vector_element<std::vector<T, Alloc>> {
                        using type = T;
                };

                template<typename T>
                using vector_element_t = typename vector_element<T>::type;

                // parsing from string
                template<typename To>
                static void parse_scalar(
                    const std::string& s, To& parsed,
                    const NCPA::units::Unit *& parsed_units ) {
                    if constexpr (std::is_same_v<To, std::string>) {
                        parsed = s;

                        // string -> enum
                    } else if constexpr (std::is_enum_v<To>) {
                        from_string( s, parsed );

                        // string -> bool
                    } else if constexpr (std::is_same_v<To, bool>) {
                        parsed = ( s.front() == 'T' || s.front() == 't'
                                   || s.front() == 'Y' || s.front() == 'y' );

                        // string -> arithmetic
                    } else if constexpr (std::is_arithmetic_v<To>) {
                        std::istringstream iss( s );
                        std::string units_str = "";
                        iss >> parsed >> units_str;
                        if (!units_str.empty()) {
                            try {
                                parsed_units = NCPA::units::Units::from_string(
                                    units_str );
                            } catch (std::out_of_range& e) {
                                throw UnitsParsingError(
                                    "String remainder " + units_str
                                    + " cannot be parsed as supported units" );
                            }
                        }
                    } else if constexpr (is_complex_v<To>) {
                        std::string origs = s;
                        try {
                            parsed = NCPA::math::parse_complex<
                                typename To::value_type>( s );
                        } catch (std::invalid_argument& e) {
                            throw UnitsParsingError(
                                "Error parsing complex number from string \""
                                + s + "\": " + std::string { e.what() } );
                        }
                        if (s == origs) {
                            // nothing was removed therefore nothing was parsed
                            throw ComplexNumberParsingError(
                                "Couldn't parse complex number from " + s );
                        } else if (!s.empty()) {
                            try {
                                parsed_units
                                    = NCPA::units::Units::from_string( s );
                            } catch (std::out_of_range& e) {
                                throw UnitsParsingError(
                                    "String remainder " + s
                                    + " cannot be parsed as supported units" );
                            }
                        }
                    }
                }

                template<typename ToElem>
                static std::vector<ToElem> parse_vector_from_stream(
                    std::istream& src,
                    const NCPA::units::Unit *& parsed_units ) {
                    std::vector<ToElem> dst;
                    std::string word;
                    ToElem parsed;
                    const NCPA::units::Unit *new_units = nullptr;
                    while (src >> word) {
                        parse_scalar<ToElem>( word, parsed, new_units );
                        if (new_units != nullptr) {
                            if (parsed_units == nullptr) {
                                parsed_units = new_units;
                            } else if (new_units->is_convertible_to(
                                           *parsed_units )) {
                                parsed = new_units->convert_to(
                                    parsed, *parsed_units );
                            } else {
                                throw VectorElementUnitsMismatch(
                                    "Vector elements are given in "
                                    "incompatible units!" );
                            }
                        }
                        dst.push_back( parsed );
                    }
                    return dst;
                }

                // scalar conversion
                template<typename To, typename From>
                static To convert_scalar( const From& from ) {
                    // exact type
                    if constexpr (std::is_same_v<To, From>) {
                        return from;
                    }

                    // enum <- arithmetic
                    else if constexpr (std::is_enum_v<To>
                                       && std::is_arithmetic_v<From>) {
                        return static_cast<To>( from );
                    }

                    // arithmetic <- enum
                    else if constexpr (std::is_arithmetic_v<To>
                                       && std::is_enum_v<From>) {
                        return static_cast<To>( from );
                    }

                    // arithmetic <- arithmetic
                    else if constexpr (std::is_arithmetic_v<To>
                                       && std::is_arithmetic_v<From>) {
                        return static_cast<To>( from );
                    }

                    // string <- bool
                    else if constexpr (std::is_same_v<To, std::string>
                                       && std::is_same_v<From, bool>) {
                        return from ? "true" : "false";
                    }

                    // string <- arithmetic
                    else if constexpr (std::is_same_v<To, std::string>
                                       && std::is_arithmetic_v<From>) {
                        // return std::to_string( from );
                        return NCPA::strings::smart_decimal( from );
                    }

                    // int <- string
                    else if constexpr (std::is_integral_v<To>
                                       && std::is_same_v<From, std::string>) {
                        return static_cast<To>( std::stoll( from ) );
                    }

                    // floating <- string
                    else if constexpr (std::is_floating_point_v<To>
                                       && std::is_same_v<From, std::string>) {
                        return static_cast<To>( std::stod( from ) );
                    }

                    // string <- complex
                    else if constexpr (is_complex_v<From>
                                       && std::is_same_v<To, std::string>) {
                        std::ostringstream oss;
                        oss << NCPA::strings::smart_decimal( from.real() )
                            << ( from.imag() < 0.0 ? "-" : "+" )
                            << NCPA::strings::smart_decimal(
                                   std::abs( from.imag() ) )
                            << "i";
                        return oss.str();

                    }

                    // complex <- arithmetic
                    else if constexpr (is_complex_v<To>
                                       && std::is_arithmetic_v<From>) {
                        return To {
                            static_cast<typename To::value_type>( from ), 0.0
                        };
                    }

                    // complex <- complex
                    else if constexpr (is_complex_v<To>
                                       && is_complex_v<From>) {
                        return To { static_cast<typename To::value_type>(
                                        from.real() ),
                                    static_cast<typename To::value_type>(
                                        from.imag() ) };
                    }

                    // complex <- string
                    else if constexpr (is_complex_v<To>
                                       && std::is_same_v<From, std::string>) {
                        return NCPA::math::parse_complex<
                            typename To::value_type>( from );
                    }

                    // complex <- enum we let fall through
                    else {
                        throw std::bad_cast {};
                    }
                }

                //
                // vector conversion
                //

                template<typename ToVector, typename FromVector>
                static ToVector convert_vector( const FromVector& src ) {
                    using ToElem = typename vector_element<ToVector>::type;

                    using FromElem = typename vector_element<FromVector>::type;

                    ToVector dst;
                    dst.reserve( src.size() );

                    for (const auto& value : src) {
                        dst.push_back(
                            convert_scalar<ToElem, FromElem>( value ) );
                    }

                    return dst;
                }

                // variant dispatcher
                template<typename T>
                static T convert( const value_type& value ) {
                    if constexpr (is_std_vector_v<T>) {
                        return std::visit(
                            []( const auto& stored ) -> T {
                                using Stored
                                    = std::decay_t<decltype( stored )>;

                                if constexpr (is_std_vector_v<Stored>) {
                                    return convert_vector<T>( stored );
                                } else {
                                    using Elem =
                                        typename vector_element<T>::type;

                                    return T { convert_scalar<Elem>(
                                        stored ) };
                                }
                            },
                            value );

                    } else {
                        return std::visit(
                            []( const auto& stored ) -> T {
                                using Stored
                                    = std::decay_t<decltype( stored )>;

                                if constexpr (is_std_vector_v<Stored>) {
                                    return stored.empty()
                                             ? convert_scalar<T>( 0 )
                                             : convert_vector<std::vector<T>>(
                                                   stored )
                                                   .front();
                                } else {
                                    return convert_scalar<T>( stored );
                                }
                            },
                            value );
                    }
                }

                // template<typename T>
                // static T convert( const value_type& value ) {
                //     return std::visit(
                //         []( const auto& stored ) -> T {
                //             using Stored = std::decay_t<decltype( stored )>;

                //             //
                //             // exact match
                //             //
                //             if constexpr (std::is_same_v<T, Stored>) {
                //                 return stored;
                //             }

                //             //
                //             // vector -> vector
                //             //
                //             else if constexpr (is_std_vector_v<T>
                //                                && is_std_vector_v<Stored>) {
                //                 return convert_vector<T>( stored );
                //             }

                //             // scalar -> scalar
                //             else if constexpr (!is_std_vector_v<T>
                //                                && !is_std_vector_v<Stored>)
                //                                {
                //                 return convert_scalar<T>( stored );
                //             }

                //             // scalar -> vector
                //             else if constexpr (is_std_vector_v<T>
                //                                && !is_std_vector_v<Stored>)
                //                                {
                //                 return T {
                //                 convert_scalar<vector_element_t<T>>(
                //                     stored ) };
                //                 // using Elem = typename
                //                 // vector_element<T>::type; return T {
                //                 // convert_scalar<Elem>( stored ) };
                //             }

                //             // vector -> scalar
                //             else if constexpr (!is_std_vector_v<T>
                //                                && is_std_vector_v<Stored>) {
                //                 return stored.empty()
                //                          ? convert_scalar<T>( 0 )
                //                          : convert_vector<std::vector<T>>(
                //                                stored )
                //                                .front();
                //             }

                //             // reject vector/scalar mixing
                //             else {
                //                 throw std::bad_cast {};
                //             }
                //         },
                //         value );
                // }

                template<typename To, typename From>
                static To canonicalize( const From& from ) {
                    if constexpr (std::is_same_v<To, From>) {
                        return from;
                    } else if constexpr (is_std_vector_v<To>
                                         && is_std_vector_v<From>) {
                        To result;
                        result.reserve( from.size() );

                        for (auto const& v : from) {
                            result.push_back( typename To::value_type( v ) );
                        }
                        return result;
                        // return To( from.begin(), from.end() );
                    } else {
                        return static_cast<To>( from );
                    }
                }
        };
    }  // namespace config
}  // namespace NCPA

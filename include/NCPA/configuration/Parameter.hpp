#pragma once

#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/exceptions.hpp"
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
        using NCPA::types::is_std_vector_v;

        class Parameter {
            public:
                using complex_t = std::complex<double>;

                using value_type
                    = std::variant<bool, int64_t, double, std::string,
                                   complex_t, std::vector<uint8_t>,
                                   std::vector<int64_t>, std::vector<double>,
                                   std::vector<std::string>,
                                   std::vector<complex_t>>;

                Parameter() = default;

                template<typename T>
                Parameter( T value ) : _value( std::move( value ) ) {}

                template<typename T>
                Parameter( T value, NCPA::units::Unit *units ) :
                    _value( std::move( value ) ), _units { units } {}

                template<typename T>
                Parameter( const NCPA::units::WithUnits<T>& value ) :
                    _value { value.get() }, _units { value.get_units() } {}

                template<typename T>
                void set( NCPA::units::WithUnits<T> value ) {
                    _value = value.get();
                    _units = value.get_units();
                }

                template<typename T>
                void set( T value ) {
                    _value = std::move( value );
                }

                template<typename T>
                void set( T value, NCPA::units::Unit *units ) {
                    _value = std::move( value );
                    _units = units;
                }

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
                    return NCPA::units::WithUnits<T>( std::get<T>( _value ),
                                                      _units );
                }

                bool has_units() const { return ( _units != nullptr ); }

                template<typename T>
                T as() const {
                    return convert<T>( _value );
                }

                template<typename T>
                NCPA::units::WithUnits<T> as_with_units() const {
                    return NCPA::units::WithUnits<T>( convert<T>( _value ),
                                                      _units );
                }

                void convert_units( const NCPA::units::Unit *newunits ) {
                    if (has_units() && newunits != nullptr) {
                        value_type newval = this->value<value_type>();
                        _units->convert_to( newval, newunits );
                        _value = newval;
                        _units = newunits;
                    }
                }


            private:
                value_type _value;
                const NCPA::units::Unit *_units = nullptr;

                size_t _last_parse = 0;

                //
                // traits
                //
                template<typename T>
                struct vector_element {};

                template<typename T, typename Alloc>
                struct vector_element<std::vector<T, Alloc>> {
                        using type = T;
                };

                // parsing from string
                template<typename To>
                static void parse_scalar(
                    const std::string& s, To& parsed,
                    const NCPA::units::Unit *& parsed_units = nullptr ) {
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
                                _units = NCPA::units::Units::from_string(
                                    units_str );
                            } catch (std::out_of_range& e) {
                                throw UnitsParsingError(
                                    "String remainder " + units_str
                                    + " cannot be parsed as supported units" );
                            }
                        }
                    } else if constexpr (NCPA::types::is_complex_v<To>) {
                        std::string origs = s;
                        try {
                            parsed = NCPA::math::parse_complex( s );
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
                                _units = NCPA::units::Units::from_string( s );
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
                    const std::istream& src,
                    const NCPA::units::Unit *& parsed_units = nullptr ) {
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
                                new_units->convert_to( parsed, *parsed_units );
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

                //
                // scalar conversion
                //

                template<typename To, typename From>
                static To convert_scalar( const From& from ) {
                    //
                    // exact type
                    //
                    if constexpr (std::is_same_v<To, From>) {
                        return from;
                    }

                    //
                    // enum <- arithmetic
                    //
                    else if constexpr (std::is_enum_v<To>
                                       && std::is_arithmetic_v<From>) {
                        return static_cast<To>( from );
                    }

                    //
                    // arithmetic <- enum
                    //
                    else if constexpr (std::is_arithmetic_v<To>
                                       && std::is_enum_v<From>) {
                        return static_cast<To>( from );
                    }

                    //
                    // arithmetic <- arithmetic
                    //
                    else if constexpr (std::is_arithmetic_v<To>
                                       && std::is_arithmetic_v<From>) {
                        return static_cast<To>( from );
                    }

                    //
                    // string <- bool
                    //
                    else if constexpr (std::is_same_v<To, std::string>
                                       && std::is_same_v<From, bool>) {
                        return from ? "true" : "false";
                    }

                    //
                    // string <- arithmetic
                    //
                    else if constexpr (std::is_same_v<To, std::string>
                                       && std::is_arithmetic_v<From>) {
                        return std::to_string( from );
                    }

                    //
                    // int <- string
                    //
                    else if constexpr (std::is_integral_v<To>
                                       && std::is_same_v<From, std::string>) {
                        return static_cast<To>( std::stoll( from ) );
                    }

                    //
                    // floating <- string
                    //
                    else if constexpr (std::is_floating_point_v<To>
                                       && std::is_same_v<From, std::string>) {
                        return static_cast<To>( std::stod( from ) );
                    } else {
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

                //
                // variant dispatcher
                //
                template<typename T>
                static T convert( const value_type& value ) {
                    return std::visit(
                        []( const auto& stored ) -> T {
                            using Stored = std::decay_t<decltype( stored )>;

                            //
                            // exact match
                            //
                            if constexpr (std::is_same_v<T, Stored>) {
                                return stored;
                            }

                            //
                            // vector -> vector
                            //
                            else if constexpr (is_std_vector_v<T>
                                               && is_std_vector_v<Stored>) {
                                return convert_vector<T>( stored );
                            }

                            //
                            // scalar -> scalar
                            //
                            else if constexpr (!is_std_vector_v<T>
                                               && !is_std_vector_v<Stored>) {
                                return convert_scalar<T>( stored );
                            }

                            //
                            // scalar -> vector
                            else if constexpr (is_std_vector_v<T>
                                               && !is_std_vector_v<Stored>) {
                                return T {
                                    convert_scalar<typename T::value_type>(
                                        stored )
                                };
                            }

                            //
                            // vector -> scalar
                            //
                            else if constexpr (!is_std_vector_v<T>
                                               && is_std_vector_v<Stored>) {
                                return stored.empty()
                                         ? convert_scalar<T>( 0 )
                                         : convert_vector<std::vector<T>>(
                                               stored )
                                               .front();
                            }

                            //
                            // reject vector/scalar mixing
                            //
                            else {
                                throw std::bad_cast {};
                            }
                        },
                        value );
                }
        };
    }  // namespace config
}  // namespace NCPA

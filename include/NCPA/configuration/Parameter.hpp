#pragma once

#include "NCPA/configuration/declarations.hpp"
#include "NCPA/units.hpp"

#include <complex>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

namespace NCPA {
    namespace config {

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
                void set( T value ) {
                    _value = std::move( value );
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
                T as() const {
                    return convert<T>( _value );
                }

            private:
                value_type _value;

                //
                // traits
                //

                template<typename>
                struct is_std_vector : std::false_type {};

                template<typename T, typename Alloc>
                struct is_std_vector<std::vector<T, Alloc>> : std::true_type {
                };

                template<typename T>
                static constexpr bool is_std_vector_v
                    = is_std_vector<T>::value;

                template<typename T>
                struct vector_element {};

                template<typename T, typename Alloc>
                struct vector_element<std::vector<T, Alloc>> {
                        using type = T;
                };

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

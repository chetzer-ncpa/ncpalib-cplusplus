/**
 * @file NCPA/configuration/Parameter.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical
 * Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Type-erased configuration parameter with optional units, enum
 *        mapping, string parsing, and attached validations.
 *
 * Defines `NCPA::config::Parameter`, which stores arbitrary configuration
 * values (`bool`, signed/unsigned integers, floating-point scalars,
 * `std::complex`, `std::string`, `enum class`, and `std::vector`s thereof) in
 * a `std::variant`, alongside a tag, human-readable description, optional
 * `NCPA::units::Unit`, and a list of `NCPA::config::Validation` checks.
 *
 * Also defines the `NCPA::config::EnumMapping<E>` trait (with automatic
 * fallback to ADL `from_string` / `to_string` free functions) for converting
 * `enum class` values to and from strings.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 *
 * using namespace NCPA::config;
 * using namespace NCPA::units;
 *
 * // 1. Optional bidirectional enum mapping (enables string <-> enum
 * //    conversion, automatic validation, and help-text choices).
 * enum class SolverType { CG, GMRES, BiCGSTAB };
 *
 * template<>
 * struct NCPA::config::EnumMapping<SolverType> {
 *     static constexpr std::pair<SolverType, std::string_view> entries[] = {
 *         { SolverType::CG, "CG" },
 *         { SolverType::GMRES, "GMRES" },
 *         { SolverType::BiCGSTAB, "BiCGSTAB" }
 *     };
 * };
 *
 * // 2. Create parameters directly or parse from strings (including units).
 * Parameter alt( "altitude", 2.0, KILOMETERS );
 * alt.set_description( "Source altitude above ground level." )
 *    .add_validation( validators::is_positive<double>() );
 * alt.convert_units( METERS );
 * double alt_m = alt.as<double>();  // 2000.0
 *
 * Parameter dist   = Parameter::from_string<double>( "range", "120 km" );
 * Parameter depths = Parameter::from_string<std::vector<double>>(
 *     "depths", "1km 500m" );  // { 1.0, 0.5 } in km
 * Parameter solver = Parameter::from_string<SolverType>( "solver", "gmres" );
 * SolverType s     = solver.as<SolverType>();  // SolverType::GMRES
 * @endcode
 */
#pragma once

#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/exceptions.hpp"
#include "NCPA/configuration/Validation.hpp"
#include "NCPA/math.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/types.hpp"
#include "NCPA/units.hpp"

#include <algorithm>
#include <cctype>
#include <complex>
#include <cstdint>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace NCPA {
    namespace config {
        using NCPA::types::is_complex_v;
        using NCPA::types::is_std_vector_v;
        using NCPA::units::supports_units_v;

        /**
         * @brief Customization point mapping enum values to canonical strings.
         *
         * Specialize this struct for an enum type `E` with a static `entries`
         * array of `std::pair<E, std::string_view>` to enable bidirectional
         * string conversion, enum name enumeration, and
         * `validators::is_valid_enum<E>()`.
         *
         * @tparam E Enumeration type to map.
         */
        template<typename E, typename>
        struct EnumMapping {};

        /**
         * @brief Type trait checking whether `EnumMapping<E>` defines an
         * `entries` table.
         * @tparam E Type to inspect.
         */
        template<typename E, typename = void>
        struct has_enum_mapping : std::false_type {};

        /**
         * @brief Partial specialization of `has_enum_mapping` when
         * `EnumMapping<E>` defines `entries`.
         * @tparam E Enumeration type with a valid `EnumMapping<E>`
         * specialization.
         */
        template<typename E>
        struct has_enum_mapping<
            E, std::void_t<decltype( EnumMapping<E>::entries )>>
            : std::true_type {};

        /**
         * @brief Convenience variable template equal to the boolean value of
         * `has_enum_mapping<E>`.
         * @tparam E Type to inspect.
         */
        template<typename E>
        inline constexpr bool has_enum_mapping_v = has_enum_mapping<E>::value;

        namespace details {
            inline bool iequals( std::string_view a, std::string_view b ) {
                if (a.size() != b.size()) {
                    return false;
                }
                for (size_t i = 0; i < a.size(); ++i) {
                    if (std::tolower( static_cast<unsigned char>( a[ i ] ) )
                        != std::tolower(
                            static_cast<unsigned char>( b[ i ] ) )) {
                        return false;
                    }
                }
                return true;
            }

            template<typename E, typename = void>
            struct has_adl_from_string_sv : std::false_type {};

            template<typename E>
            struct has_adl_from_string_sv<
                E,
                std::void_t<decltype( from_string(
                    std::declval<std::string_view>(), std::declval<E&>() ) )>>
                : std::true_type {};

            template<typename E, typename = void>
            struct has_adl_from_string_str : std::false_type {};

            template<typename E>
            struct has_adl_from_string_str<
                E, std::void_t<decltype( from_string(
                       std::declval<const std::string&>(),
                       std::declval<E&>() ) )>> : std::true_type {};

            template<typename E, typename = void>
            struct has_adl_to_string : std::false_type {};

            template<typename E>
            struct has_adl_to_string<
                E,
                std::enable_if_t<std::is_convertible_v<
                    decltype( to_string( std::declval<E>() ) ), std::string>>>
                : std::true_type {};

            inline bool parse_bool_string( std::string_view s ) {
                std::string trimmed = NCPA::strings::deblank( s );
                if (iequals( trimmed, "true" ) || iequals( trimmed, "t" )
                    || iequals( trimmed, "yes" ) || iequals( trimmed, "y" )
                    || iequals( trimmed, "on" ) || trimmed == "1") {
                    return true;
                }
                if (iequals( trimmed, "false" ) || iequals( trimmed, "f" )
                    || iequals( trimmed, "no" ) || iequals( trimmed, "n" )
                    || iequals( trimmed, "off" ) || trimmed == "0") {
                    return false;
                }
                throw std::invalid_argument( "Cannot parse boolean from \""
                                             + trimmed + "\"" );
            }
        }  // namespace details

        /**
         * @brief Parses a string into an enum value using `EnumMapping<E>` or
         * ADL `from_string`.
         * @tparam E Enumeration type.
         * @param s String representation of the enum value (leading/trailing
         * whitespace is trimmed).
         * @param case_insensitive Whether matching against `EnumMapping<E>`
         * ignores ASCII case.
         * @return Parsed enumeration value.
         * @throws InvalidEnum If no mapping exists or `s` does not match any
         * known enumerator.
         */
        template<typename E>
        std::enable_if_t<std::is_enum_v<E>, E> enum_from_string(
            std::string_view s, bool case_insensitive = true ) {
            std::string trimmed = NCPA::strings::deblank( s );
            if constexpr (has_enum_mapping_v<E>) {
                for (const auto& entry : EnumMapping<E>::entries) {
                    const bool match
                        = case_insensitive
                            ? details::iequals( trimmed, entry.second )
                            : ( std::string_view( trimmed ) == entry.second );
                    if (match) {
                        return entry.first;
                    }
                }
                throw InvalidEnum( "Unknown enum value \"" + trimmed + "\"" );
            } else if constexpr (details::has_adl_from_string_sv<E>::value) {
                E out {};
                if constexpr (std::is_convertible_v<
                                  decltype( from_string(
                                      std::string_view( trimmed ), out ) ),
                                  bool>) {
                    if (!from_string( std::string_view( trimmed ), out )) {
                        throw InvalidEnum( "Unknown enum value \"" + trimmed
                                           + "\"" );
                    }
                } else {
                    from_string( std::string_view( trimmed ), out );
                }
                return out;
            } else if constexpr (details::has_adl_from_string_str<E>::value) {
                E out {};
                if constexpr (std::is_convertible_v<decltype( from_string(
                                                        trimmed, out ) ),
                                                    bool>) {
                    if (!from_string( trimmed, out )) {
                        throw InvalidEnum( "Unknown enum value \"" + trimmed
                                           + "\"" );
                    }
                } else {
                    from_string( trimmed, out );
                }
                return out;
            } else {
                throw InvalidEnum( "No string mapping defined for enum (input "
                                   "\""
                                   + trimmed + "\")" );
            }
        }

        /**
         * @brief Converts an enum value to a string using `EnumMapping<E>`,
         * ADL `to_string`, or its underlying integer.
         * @tparam E Enumeration type.
         * @param value Enumerator value to convert.
         * @return String name or numeric string representation of `value`.
         * @throws InvalidEnum If `EnumMapping<E>` is defined but does not
         * contain `value`.
         */
        template<typename E>
        std::enable_if_t<std::is_enum_v<E>, std::string> enum_to_string(
            E value ) {
            if constexpr (has_enum_mapping_v<E>) {
                for (const auto& entry : EnumMapping<E>::entries) {
                    if (entry.first == value) {
                        return std::string( entry.second );
                    }
                }
                throw InvalidEnum(
                    "Enum value "
                    + std::to_string(
                        static_cast<std::underlying_type_t<E>>( value ) )
                    + " not found in EnumMapping" );
            } else if constexpr (details::has_adl_to_string<E>::value) {
                return std::string( to_string( value ) );
            } else {
                return std::to_string(
                    static_cast<std::underlying_type_t<E>>( value ) );
            }
        }

        /**
         * @brief Returns all registered canonical string names from
         * `EnumMapping<E>`.
         * @tparam E Enumeration type specializing `EnumMapping<E>`.
         * @return Vector of canonical enumerator name strings in declaration
         * order.
         */
        template<typename E>
        std::enable_if_t<std::is_enum_v<E> && has_enum_mapping_v<E>,
                         std::vector<std::string>>
            enum_names() {
            std::vector<std::string> names;
            for (const auto& entry : EnumMapping<E>::entries) {
                names.emplace_back( entry.second );
            }
            return names;
        }

        /**
         * @brief Checks whether an enum value is present in `EnumMapping<E>`.
         * @tparam E Enumeration type specializing `EnumMapping<E>`.
         * @param value Enumerator value to test.
         * @return `true` if `value` appears in `EnumMapping<E>`, `false`
         * otherwise.
         */
        template<typename E>
        std::enable_if_t<std::is_enum_v<E> && has_enum_mapping_v<E>, bool>
            is_valid_enum_value( E value ) {
            for (const auto& entry : EnumMapping<E>::entries) {
                if (entry.first == value) {
                    return true;
                }
            }
            return false;
        }

        /**
         * @brief Type-erased configuration parameter with optional units,
         * metadata, and validations.
         *
         * Stores scalar or vector values in a canonical `std::variant`,
         * supports lossless or explicit conversions via `as<T>()`, attaches
         * optional `NCPA::units::Unit` pointers for unit-capable types, and
         * evaluates attached `Validation` checks.
         */
        class Parameter {
            public:
                /** @brief Canonical complex scalar storage type
                 * (`std::complex<double>`). */
                using complex_t = std::complex<double>;

                /** @brief Variant of all canonical scalar and vector value
                 * types stored by `Parameter`. */
                using value_type = std::variant<
                    bool, int64_t, uint64_t, double, std::string, complex_t,
                    std::vector<uint8_t>, std::vector<int64_t>,
                    std::vector<uint64_t>, std::vector<double>,
                    std::vector<std::string>, std::vector<complex_t>>;

                /** @brief Default-constructs an untagged boolean parameter
                 * initialized to `false`. */
                Parameter()                                  = default;
                /** @brief Copy-constructs a parameter, including its value,
                 * units, metadata, and validations. */
                Parameter( const Parameter& )                = default;
                /** @brief Move-constructs a parameter. */
                Parameter( Parameter&& ) noexcept            = default;
                /** @brief Copy-assigns a parameter. */
                Parameter& operator=( const Parameter& )     = default;
                /** @brief Move-assigns a parameter. */
                Parameter& operator=( Parameter&& ) noexcept = default;

                /**
                 * @brief Constructs an untagged parameter from an initial
                 * value.
                 * @tparam T Value type convertible to a supported canonical
                 * storage type.
                 * @param value Initial parameter value.
                 */
                template<typename T,
                         std::enable_if_t<
                             !std::is_same_v<std::decay_t<T>, Parameter>, int>
                         = 0>
                Parameter( T value ) {
                    set( std::move( value ) );
                }

                /**
                 * @brief Constructs a tagged parameter from a name and initial
                 * value.
                 * @tparam T Value type convertible to a supported canonical
                 * storage type.
                 * @param tag Parameter identifier name.
                 * @param value Initial parameter value.
                 */
                template<
                    typename T,
                    std::enable_if_t<
                        !std::is_same_v<std::decay_t<T>, NCPA::units::Unit>
                            && !std::is_same_v<std::decay_t<T>,
                                               const NCPA::units::Unit *>
                            && !std::is_same_v<std::decay_t<T>,
                                               NCPA::units::Unit *>,
                        int> = 0>
                Parameter( std::string_view tag, T value ) {
                    set_tag( tag );
                    set( std::move( value ) );
                }

                /**
                 * @brief Constructs an untagged parameter with a value and
                 * unit pointer.
                 * @tparam T Value type.
                 * @param value Initial parameter value.
                 * @param units Pointer to the physical unit (or `nullptr` for
                 * unitless).
                 * @throws UnitsNotSupported If `units != nullptr` and the
                 * stored type does not support units.
                 */
                template<typename T>
                Parameter( T value, const NCPA::units::Unit *units ) {
                    set( std::move( value ), units );
                }

                /**
                 * @brief Constructs an untagged parameter with a value and
                 * unit reference.
                 * @tparam T Value type.
                 * @param value Initial parameter value.
                 * @param units Reference to the physical unit.
                 * @throws UnitsNotSupported If the stored type does not
                 * support units.
                 */
                template<typename T>
                Parameter( T value, const NCPA::units::Unit& units ) {
                    set( std::move( value ), &units );
                }

                /**
                 * @brief Constructs a tagged parameter with a value and unit
                 * pointer.
                 * @tparam T Value type.
                 * @param tag Parameter identifier name.
                 * @param value Initial parameter value.
                 * @param units Pointer to the physical unit (or `nullptr` for
                 * unitless).
                 * @throws UnitsNotSupported If `units != nullptr` and the
                 * stored type does not support units.
                 */
                template<typename T>
                Parameter( std::string_view tag, T value,
                           const NCPA::units::Unit *units ) {
                    set_tag( tag );
                    set( std::move( value ), units );
                }

                /**
                 * @brief Constructs a tagged parameter with a value and unit
                 * reference.
                 * @tparam T Value type.
                 * @param tag Parameter identifier name.
                 * @param value Initial parameter value.
                 * @param units Reference to the physical unit.
                 * @throws UnitsNotSupported If the stored type does not
                 * support units.
                 */
                template<typename T>
                Parameter( std::string_view tag, T value,
                           const NCPA::units::Unit& units ) {
                    set_tag( tag );
                    set( std::move( value ), &units );
                }

                /**
                 * @brief Constructs a tagged parameter with a value and unit
                 * string.
                 * @tparam T Value type.
                 * @param tag Parameter identifier name.
                 * @param value Initial parameter value.
                 * @param units Unit string parsed via
                 * `NCPA::units::Units::from_string()`.
                 * @throws UnitsNotSupported If the stored type does not
                 * support units.
                 * @throws std::out_of_range If `units` is not a recognized
                 * unit string.
                 */
                template<typename T>
                Parameter( std::string_view tag, T value,
                           std::string_view units ) {
                    set_tag( tag );
                    set( std::move( value ), units );
                }

                /**
                 * @brief Constructs an untagged parameter from a
                 * `WithUnits<T>` value.
                 * @tparam T Underlying value type wrapped by `WithUnits`.
                 * @param value Unit-bearing value to store.
                 * @throws UnitsNotSupported If `value` carries units not
                 * supported by the canonical type.
                 */
                template<typename T>
                Parameter( const NCPA::units::WithUnits<T>& value ) {
                    set( value );
                }

                /**
                 * @brief Constructs a tagged parameter from a `WithUnits<T>`
                 * value.
                 * @tparam T Underlying value type wrapped by `WithUnits`.
                 * @param tag Parameter identifier name.
                 * @param value Unit-bearing value to store.
                 * @throws UnitsNotSupported If `value` carries units not
                 * supported by the canonical type.
                 */
                template<typename T>
                Parameter( std::string_view tag,
                           const NCPA::units::WithUnits<T>& value ) {
                    set_tag( tag );
                    set( value );
                }

                /**
                 * @brief Creates an untagged parameter by parsing a string as
                 * type `T`.
                 * @tparam T Target value type (scalar, enum, complex, or
                 * `std::vector`).
                 * @param s String to parse (may include units for
                 * floating-point/complex types).
                 * @return Newly constructed `Parameter`.
                 * @throws std::invalid_argument If parsing fails or unexpected
                 * trailing characters exist.
                 * @throws InvalidEnum If `T` is an enum and `s` is not a valid
                 * enumerator name.
                 */
                template<typename T>
                static Parameter from_string( std::string_view s ) {
                    Parameter p;
                    p.set_from_string<T>( s );
                    return p;
                }

                /**
                 * @brief Creates a tagged parameter by parsing a string as
                 * type `T`.
                 * @tparam T Target value type (scalar, enum, complex, or
                 * `std::vector`).
                 * @param tag Parameter identifier name.
                 * @param s String to parse (may include units for
                 * floating-point/complex types).
                 * @return Newly constructed `Parameter` with its tag set to
                 * `tag`.
                 * @throws std::invalid_argument If parsing fails or unexpected
                 * trailing characters exist.
                 * @throws InvalidEnum If `T` is an enum and `s` is not a valid
                 * enumerator name.
                 */
                template<typename T>
                static Parameter from_string( std::string_view tag,
                                              std::string_view s ) {
                    Parameter p;
                    p.set_tag( tag );
                    p.set_from_string<T>( s );
                    return p;
                }

                /**
                 * @brief Parses a string as type `T` and assigns the resulting
                 * value (and optional units).
                 * @tparam T Target type to parse (`std::string`, `bool`, enum,
                 * integral, floating-point, complex, or `std::vector`).
                 * @param s String representation to parse.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::invalid_argument If `s` cannot be parsed as
                 * `T`.
                 * @throws InvalidEnum If `T` is an enum and `s` does not match
                 * a known enumerator.
                 */
                template<typename T>
                Parameter& set_from_string( std::string_view s ) {
                    if constexpr (std::is_same_v<T, std::string>) {
                        set( std::string( s ) );
                    } else if constexpr (std::is_same_v<T, bool>) {
                        set( details::parse_bool_string( s ) );
                    } else if constexpr (std::is_enum_v<T>) {
                        set( enum_from_string<T>( s ) );
                    } else if constexpr (std::is_floating_point_v<T>
                                         || is_complex_v<T>) {
                        auto parsed
                            = NCPA::units::WithUnits<T>::from_string( s );
                        if (parsed.has_units()) {
                            set( parsed );
                        } else {
                            set( parsed.get() );
                        }
                    } else if constexpr (std::is_integral_v<T>) {
                        std::string trimmed = NCPA::strings::deblank( s );
                        size_t pos          = 0;
                        if constexpr (std::is_unsigned_v<T>) {
                            unsigned long long v
                                = std::stoull( trimmed, &pos );
                            if (pos != trimmed.size()) {
                                throw std::invalid_argument(
                                    "Unexpected trailing characters in \""
                                    + trimmed + "\"" );
                            }
                            set( static_cast<T>( v ) );
                        } else {
                            long long v = std::stoll( trimmed, &pos );
                            if (pos != trimmed.size()) {
                                throw std::invalid_argument(
                                    "Unexpected trailing characters in \""
                                    + trimmed + "\"" );
                            }
                            set( static_cast<T>( v ) );
                        }
                    } else if constexpr (is_std_vector_v<T>) {
                        using Elem = typename T::value_type;
                        if constexpr (std::is_floating_point_v<Elem>
                                      || is_complex_v<Elem>) {
                            auto parsed
                                = NCPA::units::WithUnits<T>::from_string( s );
                            if (parsed.has_units()) {
                                set( parsed );
                            } else {
                                set( parsed.get() );
                            }
                        } else {
                            auto tokens = NCPA::strings::split(
                                NCPA::strings::deblank( s ) );
                            std::vector<Elem> vals;
                            vals.reserve( tokens.size() );
                            for (const auto& tok : tokens) {
                                vals.push_back(
                                    Parameter::from_string<Elem>( tok )
                                        .template as<Elem>() );
                            }
                            set( std::move( vals ) );
                        }
                    } else {
                        static_assert( NCPA::types::always_false_v<T>,
                                       "Unsupported type in "
                                       "Parameter::set_from_string()" );
                    }
                    return *this;
                }

                /**
                 * @brief Retrieves the stored value converted to type `T`.
                 * @tparam T Desired output type (scalar, enum, complex,
                 * string, or `std::vector`).
                 * @return Converted value of type `T`.
                 * @throws std::bad_cast If no conversion exists from the
                 * stored type to `T`.
                 * @throws std::invalid_argument If string-to-value conversion
                 * fails.
                 */
                template<typename T>
                T as() const {
                    return convert<T>( _value );
                }

                /**
                 * @brief Retrieves the stored value converted to type `T`,
                 * paired with this parameter's units.
                 * @tparam T Desired underlying value type.
                 * @return `NCPA::units::WithUnits<T>` holding the converted
                 * value and unit pointer.
                 * @throws std::bad_cast If conversion to `T` is not supported.
                 */
                template<typename T>
                NCPA::units::WithUnits<T> as_with_units() const {
                    return NCPA::units::WithUnits<T>( convert<T>( _value ),
                                                      units() );
                }

                /**
                 * @brief Converts the stored value in place to new physical
                 * units.
                 *
                 * Does nothing if this parameter has no units or `newunits` is
                 * `nullptr`.
                 *
                 * @param newunits Target unit pointer.
                 * @return Reference to `*this` for method chaining.
                 * @throws NCPA::units::UnitsNotConvertible If the current
                 * units cannot be converted to `newunits`.
                 */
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

                /**
                 * @brief Converts the stored value in place to new physical
                 * units.
                 * @param newunits Reference to the target unit.
                 * @return Reference to `*this` for method chaining.
                 */
                Parameter& convert_units( const NCPA::units::Unit& newunits ) {
                    return this->convert_units( &newunits );
                }

                /**
                 * @brief Converts the stored value in place to units parsed
                 * from a string.
                 * @param newunits Unit string parsed via
                 * `NCPA::units::Units::from_string()`.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If `newunits` is not a recognized
                 * unit string.
                 */
                Parameter& convert_units( std::string_view newunits ) {
                    return this->convert_units(
                        NCPA::units::Units::from_string( newunits ) );
                }

                /**
                 * @brief Returns the human-readable description of this
                 * parameter.
                 * @return Const reference to the description string.
                 */
                const std::string& description() const noexcept {
                    return _description;
                }

                /**
                 * @brief Alias for `as<T>()`.
                 * @tparam T Desired output type.
                 * @return Converted value of type `T`.
                 */
                template<typename T>
                T get() const {
                    return as<T>();
                }

                /**
                 * @brief Checks whether physical units are currently attached
                 * to this parameter.
                 * @return `true` if a non-null unit is set and the stored type
                 * supports units.
                 */
                bool has_units() const {
                    return _units != nullptr && supports_units();
                }

                /**
                 * @brief Checks whether the stored value is a `std::vector`.
                 * @return `true` if the active variant alternative is a vector
                 * type.
                 */
                bool is_vector() const {
                    return std::visit(
                        []( const auto& v ) {
                            return is_std_vector_v<
                                std::decay_t<decltype( v )>>;
                        },
                        _value );
                }

                /**
                 * @brief Returns the number of elements stored in this
                 * parameter.
                 * @return Vector length for vector-valued parameters, or `1`
                 * for scalars.
                 */
                size_t size() const {
                    return std::visit(
                        []( const auto& v ) -> size_t {
                            using T = std::decay_t<decltype( v )>;
                            if constexpr (is_std_vector_v<T>) {
                                return v.size();
                            } else {
                                return 1;
                            }
                        },
                        _value );
                }

                /**
                 * @brief Assigns both value and units from a `WithUnits<T>`
                 * instance.
                 * @tparam T Underlying value type.
                 * @param value Unit-bearing value to assign.
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If `value` has units but the
                 * canonical type does not support units.
                 */
                template<typename T>
                Parameter& set( const NCPA::units::WithUnits<T>& value ) {
                    using Stored = storage_type_t<T>;
                    _value       = canonicalize<Stored>( value.get() );
                    if (value.get_units() != nullptr
                        && !supports_units_v<Stored>) {
                        throw UnitsNotSupported(
                            "Underlying type does not support units" );
                    }
                    _units = value.get_units();
                    return *this;
                }

                /**
                 * @brief Assigns a new value, preserving existing units if the
                 * new type supports them.
                 * @tparam T Value type.
                 * @param value New value to store.
                 * @return Reference to `*this` for method chaining.
                 */
                template<typename T>
                Parameter& set( T value ) {
                    using Stored = storage_type_t<T>;
                    _value       = canonicalize<Stored>( value );

                    if constexpr (!supports_units_v<Stored>) {
                        _units = nullptr;
                    }
                    return *this;
                }

                /**
                 * @brief Assigns a new value together with a physical unit
                 * pointer.
                 * @tparam T Value type.
                 * @param value New value to store.
                 * @param units Pointer to the physical unit (or `nullptr` for
                 * unitless).
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If `units != nullptr` and the
                 * stored type does not support units.
                 */
                template<typename T>
                Parameter& set( T value, const NCPA::units::Unit *units ) {
                    using Stored = storage_type_t<T>;
                    if (units != nullptr && !supports_units_v<Stored>) {
                        throw UnitsNotSupported(
                            "Underlying type does not support units" );
                    }
                    _value = canonicalize<Stored>( value );
                    _units = units;
                    return *this;
                }

                /**
                 * @brief Assigns a new value together with a physical unit
                 * reference.
                 * @tparam T Value type.
                 * @param value New value to store.
                 * @param units Reference to the physical unit.
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If the stored type does not
                 * support units.
                 */
                template<typename T>
                Parameter& set( T value, const NCPA::units::Unit& units ) {
                    return set( std::move( value ), &units );
                }

                /**
                 * @brief Assigns a new value together with units parsed from a
                 * string.
                 * @tparam T Value type.
                 * @param value New value to store.
                 * @param units Unit string parsed via
                 * `NCPA::units::Units::from_string()`.
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If the stored type does not
                 * support units.
                 * @throws std::out_of_range If `units` is not a recognized
                 * unit string.
                 */
                template<typename T>
                Parameter& set( T value, std::string_view units ) {
                    return set( std::move( value ),
                                NCPA::units::Units::from_string( units ) );
                }

                /**
                 * @brief Sets the human-readable description string.
                 * @param desc Description text used in help formatting.
                 * @return Reference to `*this` for method chaining.
                 */
                Parameter& set_description( std::string_view desc ) {
                    _description = std::string( desc );
                    return *this;
                }

                /**
                 * @brief Sets or clears the attached physical unit without
                 * converting the stored numerical value.
                 * @param newunits Pointer to the unit to attach (or `nullptr`
                 * to clear).
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If `newunits != nullptr` and the
                 * stored type does not support units.
                 */
                Parameter& set_units( const NCPA::units::Unit *newunits ) {
                    if (newunits != nullptr && !supports_units()) {
                        throw UnitsNotSupported(
                            "Underlying type does not support units" );
                    }
                    _units = newunits;
                    return *this;
                }

                /**
                 * @brief Sets the attached physical unit without converting
                 * the stored numerical value.
                 * @param newunits Reference to the unit to attach.
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If the stored type does not
                 * support units.
                 */
                Parameter& set_units( const NCPA::units::Unit& newunits ) {
                    return set_units( &newunits );
                }

                /**
                 * @brief Sets the attached physical unit from a string without
                 * converting the stored value.
                 * @param newunits Unit string parsed via
                 * `NCPA::units::Units::from_string()`.
                 * @return Reference to `*this` for method chaining.
                 * @throws UnitsNotSupported If the stored type does not
                 * support units.
                 * @throws std::out_of_range If `newunits` is not a recognized
                 * unit string.
                 */
                Parameter& set_units( std::string_view newunits ) {
                    return set_units(
                        NCPA::units::Units::from_string( newunits ) );
                }

                /**
                 * @brief Sets the identifier tag for this parameter.
                 * @param tag Parameter name/tag.
                 * @return Reference to `*this` for method chaining.
                 */
                Parameter& set_tag( std::string_view tag ) {
                    _tag = std::string( tag );
                    return *this;
                }

                /**
                 * @brief Copies only the value (and units, if present) from
                 * another parameter.
                 *
                 * Preserves this parameter's existing tag, description, and
                 * validations.
                 *
                 * @param other Source parameter whose value is copied.
                 * @return Reference to `*this` for method chaining.
                 */
                Parameter& assign_value_from( const Parameter& other ) {
                    _value = other._value;
                    if (other.has_units()) {
                        _units = other._units;
                    } else if (!supports_units()) {
                        _units = nullptr;
                    }
                    return *this;
                }

                /**
                 * @brief Checks whether the currently stored value type
                 * supports physical units.
                 * @return `true` if the active variant alternative supports
                 * units.
                 */
                bool supports_units() const {
                    return std::visit(
                        []( const auto& value ) {
                            using Stored = std::decay_t<decltype( value )>;
                            return supports_units_v<Stored>;
                        },
                        _value );
                }

                /**
                 * @brief Returns the parameter's identifier tag.
                 * @return Const reference to the tag string.
                 */
                const std::string& tag() const noexcept { return _tag; }

                /**
                 * @brief Returns the pointer to the attached physical unit, or
                 * `nullptr` if none.
                 * @return Non-owning pointer to `NCPA::units::Unit`, or
                 * `nullptr`.
                 */
                const NCPA::units::Unit *units() const noexcept {
                    return _units;
                }

                /**
                 * @brief Returns a concise string name for the currently
                 * stored canonical type.
                 * @return Type label such as `"bool"`, `"int"`, `"uint"`,
                 * `"double"`, `"string"`, `"complex"`, or `"list<...>"`.
                 */
                std::string_view type_name() const noexcept {
                    return std::visit(
                        []( const auto& v ) -> std::string_view {
                            using T = std::decay_t<decltype( v )>;
                            if constexpr (std::is_same_v<T, bool>) {
                                return "bool";
                            } else if constexpr (std::is_same_v<T, int64_t>) {
                                return "int";
                            } else if constexpr (std::is_same_v<T, uint64_t>) {
                                return "uint";
                            } else if constexpr (std::is_same_v<T, double>) {
                                return "double";
                            } else if constexpr (std::is_same_v<T,
                                                                std::string>) {
                                return "string";
                            } else if constexpr (std::is_same_v<T,
                                                                complex_t>) {
                                return "complex";
                            } else if constexpr (std::is_same_v<
                                                     T,
                                                     std::vector<uint8_t>>) {
                                return "list<bool>";
                            } else if constexpr (std::is_same_v<
                                                     T,
                                                     std::vector<int64_t>>) {
                                return "list<int>";
                            } else if constexpr (std::is_same_v<
                                                     T,
                                                     std::vector<uint64_t>>) {
                                return "list<uint>";
                            } else if constexpr (std::is_same_v<
                                                     T, std::vector<double>>) {
                                return "list<double>";
                            } else if constexpr (std::is_same_v<
                                                     T, std::vector<
                                                            std::string>>) {
                                return "list<string>";
                            } else if constexpr (std::is_same_v<
                                                     T,
                                                     std::vector<complex_t>>) {
                                return "list<complex>";
                            } else {
                                return "unknown";
                            }
                        },
                        _value );
                }

                /**
                 * @brief Formats the stored value (and units, if attached) as
                 * a human-readable string.
                 * @return Formatted string representation (e.g., `"2 km"`,
                 * `"[1, 2, 3]"`, `"\"text\""`).
                 */
                inline std::string format_value() const;

                /**
                 * @brief Returns a mutable reference to the exact stored
                 * variant alternative `T`.
                 * @tparam T Exact canonical alternative type stored in
                 * `value_type`.
                 * @return Mutable reference to the stored value.
                 * @throws std::bad_variant_access If `T` is not the currently
                 * active alternative.
                 */
                template<typename T>
                T& value() {
                    return std::get<T>( _value );
                }

                /**
                 * @brief Returns a const reference to the exact stored variant
                 * alternative `T`.
                 * @tparam T Exact canonical alternative type stored in
                 * `value_type`.
                 * @return Const reference to the stored value.
                 * @throws std::bad_variant_access If `T` is not the currently
                 * active alternative.
                 */
                template<typename T>
                const T& value() const {
                    return std::get<T>( _value );
                }

                /**
                 * @brief Returns the exact stored alternative `T` wrapped with
                 * this parameter's units.
                 * @tparam T Exact canonical alternative type stored in
                 * `value_type`.
                 * @return `NCPA::units::WithUnits<T>` constructed from
                 * `std::get<T>(_value)` and `units()`.
                 * @throws std::bad_variant_access If `T` is not the currently
                 * active alternative.
                 */
                template<typename T>
                NCPA::units::WithUnits<T> value_with_units() const {
                    return NCPA::units::WithUnits<T> { std::get<T>( _value ),
                                                       units() };
                }

                /**
                 * @brief Appends a validation rule to this parameter.
                 * @param validation Validation predicate to attach.
                 * @return Reference to `*this` for method chaining.
                 */
                Parameter& add_validation( Validation validation ) {
                    _validations.push_back( std::move( validation ) );
                    return *this;
                }

                /**
                 * @brief Appends multiple validation rules to this parameter.
                 * @param validations Vector of validation predicates to
                 * attach.
                 * @return Reference to `*this` for method chaining.
                 */
                Parameter& add_validations(
                    std::vector<Validation> validations ) {
                    for (auto& v : validations) {
                        _validations.push_back( std::move( v ) );
                    }
                    return *this;
                }

                /**
                 * @brief Removes all attached validation rules from this
                 * parameter.
                 * @return Reference to `*this` for method chaining.
                 */
                Parameter& clear_validations() {
                    _validations.clear();
                    return *this;
                }

                /**
                 * @brief Returns the list of attached validation rules.
                 * @return Const reference to the vector of `Validation`
                 * objects.
                 */
                const std::vector<Validation>& validations() const noexcept {
                    return _validations;
                }

                /**
                 * @brief Runs all attached validations and aggregates their
                 * outcomes.
                 * @return Combined `ValidationResult` containing all failure
                 * messages.
                 */
                ValidationResult validate() const {
                    ValidationResult result = ValidationResult::pass();
                    for (const auto& v : _validations) {
                        result.merge( v.test( *this ) );
                    }
                    return result;
                }

                /**
                 * @brief Checks whether all attached validations pass.
                 * @return `true` if `validate().passed` is `true`.
                 */
                bool is_valid() const { return validate().passed; }

                /**
                 * @brief Alias for `is_valid()`.
                 * @return `true` if all attached validations pass.
                 */
                bool passed() const { return validate().passed; }

                /**
                 * @brief Checks whether any attached validation fails.
                 * @return `true` if at least one attached validation fails.
                 */
                bool failed() const { return !validate().passed; }

            private:
                std::string _tag                = "";
                value_type _value               = false;
                const NCPA::units::Unit *_units = nullptr;
                std::string _description        = "";
                std::vector<Validation> _validations;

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

                template<typename T>
                struct storage_type<T, std::enable_if_t<is_complex_v<T>>> {
                        using type = complex_t;
                };

                template<typename T>
                struct storage_type<
                    T,
                    std::enable_if_t<std::is_same_v<T, const char *>
                                     || std::is_same_v<T, char *>
                                     || std::is_same_v<T, std::string_view>>> {
                        using type = std::string;
                };

                template<typename Alloc>
                struct storage_type<std::vector<bool, Alloc>, void> {
                        using type = std::vector<uint8_t>;
                };

                template<typename T, typename Alloc>
                struct storage_type<std::vector<T, Alloc>, void> {
                        using type = std::vector<
                            typename storage_type<std::decay_t<T>>::type>;
                };

                template<typename T>
                using storage_type_t =
                    typename storage_type<std::decay_t<T>>::type;

                template<typename T>
                struct vector_element {};

                template<typename T, typename Alloc>
                struct vector_element<std::vector<T, Alloc>> {
                        using type = T;
                };

                template<typename T>
                using vector_element_t = typename vector_element<T>::type;

                // scalar conversion
                template<typename To, typename From>
                static To convert_scalar( const From& from ) {
                    // exact type
                    if constexpr (std::is_same_v<To, From>) {
                        return from;
                    }

                    // bool <- string (must precede is_integral_v<To>)
                    else if constexpr (std::is_same_v<To, bool>
                                       && std::is_same_v<From, std::string>) {
                        return details::parse_bool_string( from );
                    }

                    // enum <- string
                    else if constexpr (std::is_enum_v<To>
                                       && std::is_same_v<From, std::string>) {
                        return enum_from_string<To>( from );
                    }

                    // string <- enum
                    else if constexpr (std::is_same_v<To, std::string>
                                       && std::is_enum_v<From>) {
                        return enum_to_string( from );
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
                        return NCPA::strings::smart_decimal( from );
                    }

                    // unsigned int <- string
                    else if constexpr (std::is_integral_v<To>
                                       && std::is_unsigned_v<To>
                                       && std::is_same_v<From, std::string>) {
                        return static_cast<To>( std::stoull( from ) );
                    }

                    // signed int <- string
                    else if constexpr (std::is_integral_v<To>
                                       && std::is_signed_v<To>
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
                    } else {
                        throw std::bad_cast {};
                    }
                }

                // vector conversion
                template<typename ToVector, typename FromVector>
                static ToVector convert_vector( const FromVector& src ) {
                    using ToElem   = typename vector_element<ToVector>::type;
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
                                    if (stored.empty()) {
                                        return T {};
                                    }
                                    return convert_scalar<T>( stored.front() );
                                } else {
                                    return convert_scalar<T>( stored );
                                }
                            },
                            value );
                    }
                }

                template<typename To, typename From>
                static To canonicalize( const From& from ) {
                    if constexpr (std::is_same_v<To, From>) {
                        return from;
                    } else if constexpr (
                        std::is_same_v<To, std::string>
                        && (std::is_same_v<std::decay_t<From>, const char *>
                            || std::is_same_v<std::decay_t<From>, char *>
                            || std::is_same_v<std::decay_t<From>,
                                              std::string_view>)) {
                        return std::string( from );
                    } else if constexpr (is_complex_v<To>
                                         && is_complex_v<From>) {
                        return To { static_cast<typename To::value_type>(
                                        from.real() ),
                                    static_cast<typename To::value_type>(
                                        from.imag() ) };
                    } else if constexpr (is_std_vector_v<To>
                                         && is_std_vector_v<From>) {
                        using ToElem = typename To::value_type;
                        To result;
                        result.reserve( from.size() );
                        for (auto v : from) {
                            result.push_back( canonicalize<ToElem>( v ) );
                        }
                        return result;
                    } else {
                        return static_cast<To>( from );
                    }
                }
        };

        inline std::string Parameter::format_value() const {
            std::string out = std::visit(
                []( const auto& v ) -> std::string {
                    using T = std::decay_t<decltype( v )>;
                    if constexpr (std::is_same_v<T, std::string>) {
                        return "\"" + v + "\"";
                    } else if constexpr (std::is_same_v<
                                             T, std::vector<uint8_t>>) {
                        std::string s = "[";
                        for (size_t i = 0; i < v.size(); ++i) {
                            if (i > 0) {
                                s += ", ";
                            }
                            s += ( v[ i ] != 0 ? "true" : "false" );
                        }
                        s += "]";
                        return s;
                    } else if constexpr (is_std_vector_v<T>) {
                        // if more than N elements, use ellipsis
                        size_t list_head_size = 3;
                        size_t list_tail_size = 2;
                        size_t max_size_for_full
                            = list_head_size + list_tail_size + 1;
                        bool print_all = ( v.size() <= max_size_for_full );
                        size_t index_after_ellipsis
                            = v.size() >= list_tail_size
                                ? v.size() - list_tail_size
                                : 0;
                        std::string s = "[";
                        for (size_t i = 0; i < v.size(); ++i) {
                            if (i > 0) {
                                s += ", ";
                            }
                            if (print_all || i < list_head_size
                                || i >= index_after_ellipsis) {
                                if constexpr (std::is_same_v<
                                                  typename T::value_type,
                                                  std::string>) {
                                    s += "\"" + v[ i ] + "\"";
                                } else {
                                    s += convert_scalar<std::string>( v[ i ] );
                                }
                            } else if (i == list_head_size) {
                                s += "... ";
                            }
                        }
                        s += "]";
                        return s;
                    } else {
                        return convert_scalar<std::string>( v );
                    }
                },
                _value );
            if (has_units()) {
                out += " " + _units->to_string();
            }
            return out;
        }
    }  // namespace config
}  // namespace NCPA

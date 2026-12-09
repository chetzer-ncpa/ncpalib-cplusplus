/**
 * @file NCPA/units/WithUnits.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Generic wrapper associating physical units with scalar or iterable container values.
 *
 * Defines the `NCPA::units::WithUnits` template class, unit-aware arithmetic
 * and comparison operators, the `SmartVectorWithUnits` alias, and the
 * `NCPA::types::has_units` trait.
 *
 * @code{.cpp}
 * #include "NCPA/units/WithUnits.hpp"
 * #include <vector>
 *
 * using namespace NCPA::units;
 *
 * WithUnits<double> d1( 1.5, KILOMETERS );
 * WithUnits<double> d2( 500.0, METERS );
 * auto total = d1 + d2; // 2.0 km
 *
 * auto depths = WithUnits<std::vector<double>>::from_string( "1.0 2.0 3.0 km" );
 * depths.convert_units( METERS );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/math.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/types.hpp"
#include "NCPA/units/unit.hpp"

#include <algorithm>
#include <iterator>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#ifndef NCPA_UNITS_WITHUNITS_STRICT_DEFAULT
/**
 * @brief Default strict-unit-checking mode for `NCPA::units::WithUnits` instances.
 *
 * When `true`, operations that require units throw `UnitsNotSet` if no unit has
 * been assigned. Can be overridden before including this header.
 */
#  define NCPA_UNITS_WITHUNITS_STRICT_DEFAULT false
#endif

namespace NCPA {
    namespace units {
        using NCPA::types::is_iterable_v;
        using NCPA::types::is_numeric_v;

        /**
         * @brief Wraps a scalar or iterable container value together with an optional physical `Unit`.
         *
         * Supports in-place and copy-based unit conversions, string parsing,
         * container forwarding (`begin`, `end`, `operator*`, `operator->`,
         * `at`, `operator[]`), and unit-aware arithmetic and comparison
         * operators for numeric types.
         *
         * @tparam BaseType Underlying value type (numeric scalar or iterable container of numeric values).
         */
        template<typename BaseType>
        class WithUnits {
            public:
                /** @brief Underlying value type stored by this wrapper. */
                using value_type = BaseType;

                /**
                 * @brief Default-constructs a value-initialized wrapper with no units set.
                 */
                WithUnits() : _value {}, _units { nullptr } {}

                /**
                 * @brief Constructs a wrapper holding `value` with no units set.
                 * @param value Underlying value to store.
                 */
                WithUnits( BaseType value ) :
                    _value { std::move( value ) },
                    _units { nullptr },
                    _strict { NCPA_UNITS_WITHUNITS_STRICT_DEFAULT } {}

                /**
                 * @brief Constructs a wrapper holding `value` and a unit pointer.
                 * @param value Underlying value to store.
                 * @param u Pointer to the physical unit (may be `nullptr`).
                 * @param strict Whether strict unit checking is enabled.
                 */
                WithUnits( BaseType value, const Unit *u,
                           bool strict
                           = NCPA_UNITS_WITHUNITS_STRICT_DEFAULT ) :
                    _value { std::move( value ) },
                    _units { u },
                    _strict { strict } {}

                /**
                 * @brief Constructs a wrapper holding `value` and a unit reference.
                 * @param value Underlying value to store.
                 * @param u Reference to the physical unit.
                 * @param strict Whether strict unit checking is enabled.
                 */
                WithUnits( BaseType value, const Unit& u,
                           bool strict
                           = NCPA_UNITS_WITHUNITS_STRICT_DEFAULT ) :
                    _value { std::move( value ) },
                    _units { &u },
                    _strict { strict } {}

                /**
                 * @brief Constructs a wrapper holding `value` and a unit resolved by name.
                 * @param value Underlying value to store.
                 * @param u Unit name or alias looked up via `Units::from_string`.
                 * @param strict Whether strict unit checking is enabled.
                 * @throws std::out_of_range If `u` is not a registered unit name or alias.
                 */
                WithUnits( BaseType value, std::string_view u,
                           bool strict
                           = NCPA_UNITS_WITHUNITS_STRICT_DEFAULT ) :
                    _value { std::move( value ) },
                    _units { Units::from_string( u ) },
                    _strict { strict } {}

                /**
                 * @brief Converting constructor from a `WithUnits<T>` with convertible base type.
                 * @tparam T Source base type convertible to `BaseType`.
                 * @param other Source `WithUnits<T>` instance.
                 */
                template<
                    typename T,
                    std::enable_if_t<std::is_convertible_v<T, BaseType>
                                         && !std::is_same_v<T, BaseType>,
                                     int> = 0>
                WithUnits( const WithUnits<T>& other ) :
                    _value( other.get() ),
                    _units { other.get_units() },
                    _strict { other.strict() } {}

                /**
                 * @brief Constructs a container-backed `WithUnits` containing a single element from a scalar `WithUnits`.
                 * @tparam T Container base type (defaults to `BaseType`).
                 * @param other Scalar `WithUnits` whose value, units, and strictness are copied.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                WithUnits( const WithUnits<typename T::value_type>& other ) :
                    _value { other.get() },
                    _units { other.get_units() },
                    _strict { other.strict() } {}

                /** @brief Default copy constructor. */
                WithUnits( const WithUnits& )                 = default;
                /**
                 * @brief Default move constructor.
                 * @param other Source object to move from.
                 */
                WithUnits( WithUnits<BaseType>&& other ) noexcept = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Source object passed by value.
                 * @return Reference to `*this`.
                 */
                WithUnits<BaseType>& operator=( WithUnits<BaseType> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Assigns a new underlying value while preserving existing units and strictness.
                 * @param other New underlying value.
                 * @return Reference to `*this`.
                 */
                WithUnits<BaseType>& operator=( BaseType other ) {
                    _value = std::move( other );
                    return *this;
                }

                /**
                 * @brief Swaps the value, unit pointer, and strictness flag of two `WithUnits` instances.
                 * @param a First instance.
                 * @param b Second instance.
                 */
                friend void swap( WithUnits<BaseType>& a,
                                  WithUnits<BaseType>& b ) noexcept {
                    using std::swap;
                    swap( a._value, b._value );
                    swap( a._units, b._units );
                    swap( a._strict, b._strict );
                }

                /**
                 * @brief Parses a string representation of a value (or whitespace-delimited vector) and optional unit.
                 *
                 * Supports floating-point scalars (e.g., `"12.5 km"`), complex
                 * scalars, and `std::vector` containers (with per-element or
                 * trailing shared units, automatically converting mixed
                 * compatible element units to the first encountered unit).
                 *
                 * @param s Input string to parse.
                 * @param strict Strict-checking flag for the resulting wrapper.
                 * @return Parsed `WithUnits<BaseType>` instance.
                 * @throws std::invalid_argument If `s` is empty or cannot be parsed numerically.
                 * @throws std::out_of_range If a unit token is not registered.
                 * @throws InvalidConversion If elements in a vector specify incompatible units.
                 */
                static WithUnits<BaseType> from_string(
                    std::string_view s,
                    bool strict = NCPA_UNITS_WITHUNITS_STRICT_DEFAULT ) {
                    std::string trimmed = NCPA::strings::deblank( s );
                    if (trimmed.empty()) {
                        throw std::invalid_argument(
                            "WithUnits::from_string: empty input string" );
                    }

                    if constexpr (std::is_floating_point_v<BaseType>) {
                        size_t pos    = 0;
                        double parsed = std::stod( trimmed, &pos );
                        std::string unit_str = NCPA::strings::deblank(
                            std::string_view( trimmed ).substr( pos ) );
                        const Unit *u = unit_str.empty()
                                          ? nullptr
                                          : Units::from_string( unit_str );
                        return WithUnits<BaseType>(
                            static_cast<BaseType>( parsed ), u, strict );
                    } else if constexpr (NCPA::types::is_complex_v<BaseType>) {
                        std::string rem = trimmed;
                        BaseType parsed = NCPA::math::parse_complex<
                            typename BaseType::value_type>( rem );
                        std::string unit_str = NCPA::strings::deblank( rem );
                        const Unit *u        = unit_str.empty()
                                                 ? nullptr
                                                 : Units::from_string( unit_str );
                        return WithUnits<BaseType>( parsed, u, strict );
                    } else if constexpr (NCPA::types::is_std_vector_v<
                                             BaseType>) {
                        using Elem  = typename BaseType::value_type;
                        auto tokens = NCPA::strings::split( trimmed );
                        BaseType vals;
                        vals.reserve( tokens.size() );
                        const Unit *common_units = nullptr;
                        for (size_t i = 0; i < tokens.size(); ++i) {
                            const auto& tok = tokens[ i ];
                            if (i == tokens.size() - 1 && !vals.empty()
                                && common_units == nullptr) {
                                try {
                                    common_units = Units::from_string( tok );
                                    break;
                                } catch (const std::out_of_range&) {}
                            }
                            auto elem
                                = WithUnits<Elem>::from_string( tok, false );
                            if (elem.has_units()) {
                                if (common_units == nullptr) {
                                    common_units = elem.get_units();
                                } else if (!elem.get_units()->equals(
                                               common_units )) {
                                    elem.convert_units( *common_units );
                                }
                            }
                            vals.push_back( elem.get() );
                        }
                        return WithUnits<BaseType>( std::move( vals ),
                                                    common_units, strict );
                    } else {
                        static_assert(
                            NCPA::types::always_false_v<BaseType>,
                            "WithUnits::from_string() requires floating-point, "
                            "complex, or std::vector base type" );
                    }
                }

                /**
                 * @brief Returns a copy converted to the specified target unit.
                 * @param units Target physical unit.
                 * @return New `WithUnits<BaseType>` expressed in `units` (or an unmodified copy if units are unset and not strict).
                 * @throws UnitsNotSet If strict checking is enabled and units are not set.
                 * @throws InvalidConversion If current units cannot be converted to `units`.
                 */
                WithUnits<BaseType> as( const Unit& units ) const {
                    _check_units_pointer();
                    if (_units != nullptr) {
                        WithUnits<BaseType> converted( *this );
                        converted.convert_units( units );
                        return converted;
                    } else {
                        return *this;
                    }
                }

                /**
                 * @brief Returns a copy converted to the target unit pointed to by `units`.
                 * @param units Non-null pointer to the target unit.
                 * @return New `WithUnits<BaseType>` expressed in `*units`.
                 * @throws UnitsNotSet If `units` is `nullptr`, or if strict checking is enabled and current units are unset.
                 * @throws InvalidConversion If current units cannot be converted to `*units`.
                 */
                WithUnits<BaseType> as( const Unit *units ) const {
                    if (units == nullptr) {
                        throw UnitsNotSet( "Can't convert to a null unit" );
                    }
                    return this->as( *units );
                }

                /**
                 * @brief Returns a copy converted to the unit identified by name.
                 * @param units Target unit name or alias.
                 * @return New `WithUnits<BaseType>` expressed in the requested unit.
                 * @throws std::out_of_range If `units` is not registered.
                 * @throws UnitsNotSet If strict checking is enabled and current units are unset.
                 * @throws InvalidConversion If current units cannot be converted to the target unit.
                 */
                WithUnits<BaseType> as( std::string_view units ) const {
                    return this->as( Units::from_string( units ) );
                }

                /**
                 * @brief Bounds-checked mutable element access (index 0 for scalars, `at(n)` for containers).
                 * @param n Zero-based element index.
                 * @return Mutable reference to the requested element.
                 * @throws std::out_of_range If `n` is out of bounds.
                 */
                auto& at( size_t n ) {
                    if constexpr (is_numeric_v<BaseType>) {
                        if (n != 0) {
                            throw std::out_of_range(
                                "Requested non-zero index from scalar "
                                "value!" );
                        }
                        return _value;
                    } else if constexpr (is_iterable_v<BaseType>) {
                        return _value.at( n );
                    } else {
                        static_assert( NCPA::types::always_false_v<BaseType>,
                                       "at<T>() requires numeric "
                                       "or iterable type" );
                    }
                }

                /**
                 * @brief Bounds-checked read-only element access (index 0 for scalars, `at(n)` for containers).
                 * @param n Zero-based element index.
                 * @return Const reference to the requested element.
                 * @throws std::out_of_range If `n` is out of bounds.
                 */
                const auto& at( size_t n ) const {
                    if constexpr (is_numeric_v<BaseType>) {
                        if (n != 0) {
                            throw std::out_of_range(
                                "Requested non-zero index from scalar "
                                "value!" );
                        }
                        return _value;
                    } else if constexpr (is_iterable_v<BaseType>) {
                        return _value.at( n );
                    } else {
                        static_assert( NCPA::types::always_false_v<BaseType>,
                                       "at<T>() requires numeric "
                                       "or iterable type" );
                    }
                }

                // Forwarding for container ergonomics (Option A)
                /**
                 * @brief Dereferences to a mutable reference to the underlying value.
                 * @return Mutable reference to the stored `BaseType`.
                 */
                BaseType& operator*() noexcept { return _value; }

                /**
                 * @brief Dereferences to a const reference to the underlying value.
                 * @return Const reference to the stored `BaseType`.
                 */
                const BaseType& operator*() const noexcept { return _value; }

                /**
                 * @brief Member access forwarding to the underlying class-type value.
                 * @tparam T Underlying class type (defaults to `BaseType`).
                 * @return Pointer to the stored `BaseType`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<std::is_class_v<T>, int> = 0>
                BaseType *operator->() noexcept {
                    return &_value;
                }

                /**
                 * @brief Const member access forwarding to the underlying class-type value.
                 * @tparam T Underlying class type (defaults to `BaseType`).
                 * @return Const pointer to the stored `BaseType`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<std::is_class_v<T>, int> = 0>
                const BaseType *operator->() const noexcept {
                    return &_value;
                }

                /**
                 * @brief Explicit conversion to a const reference to the underlying value.
                 * @return Const reference to the stored `BaseType`.
                 */
                explicit operator const BaseType&() const noexcept {
                    return _value;
                }

                /**
                 * @brief Returns a mutable iterator to the beginning of an iterable base value.
                 * @tparam T Iterable base type (defaults to `BaseType`).
                 * @return Iterator to the first element.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto begin() {
                    return _value.begin();
                }

                /**
                 * @brief Returns a mutable past-the-end iterator for an iterable base value.
                 * @tparam T Iterable base type (defaults to `BaseType`).
                 * @return Past-the-end iterator.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto end() {
                    return _value.end();
                }

                /**
                 * @brief Returns a const iterator to the beginning of an iterable base value.
                 * @tparam T Iterable base type (defaults to `BaseType`).
                 * @return Const iterator to the first element.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto begin() const {
                    return _value.begin();
                }

                /**
                 * @brief Returns a const past-the-end iterator for an iterable base value.
                 * @tparam T Iterable base type (defaults to `BaseType`).
                 * @return Const past-the-end iterator.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto end() const {
                    return _value.end();
                }

                /**
                 * @brief Returns a const iterator to the beginning of an iterable base value.
                 * @tparam T Iterable base type (defaults to `BaseType`).
                 * @return Const iterator to the first element.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto cbegin() const {
                    return _value.cbegin();
                }

                /**
                 * @brief Returns a const past-the-end iterator for an iterable base value.
                 * @tparam T Iterable base type (defaults to `BaseType`).
                 * @return Const past-the-end iterator.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto cend() const {
                    return _value.cend();
                }

                /**
                 * @brief Checks whether the underlying iterable container is empty.
                 * @tparam T Iterable base type (defaults to `BaseType`).
                 * @return `true` if the container has no elements.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                bool empty() const {
                    return _value.empty();
                }

                /**
                 * @brief Converts the stored value in-place to `new_units` and updates the active unit.
                 * @param new_units Destination physical unit.
                 * @throws UnitsNotSet If strict checking is enabled and units are not set.
                 * @throws InvalidConversion If the current unit cannot be converted to `new_units`.
                 */
                void convert_units( const Unit& new_units ) {
                    _check_units_pointer();
                    if constexpr (is_numeric_v<BaseType>) {
                        if (_units != nullptr) {
                            if (!new_units.equals( *_units )) {
                                _value
                                    = _units->convert_to( _value, new_units );
                                _units = &new_units;
                            }
                        }
                    } else if constexpr (is_iterable_v<BaseType>) {
                        if (_units != nullptr) {
                            if (!new_units.equals( *_units )) {
                                _units->convert_to( _value.begin(),
                                                    _value.end(),
                                                    _value.begin(), new_units );
                                _units = &new_units;
                            }
                        }
                    } else {
                        static_assert(
                            NCPA::types::always_false_v<BaseType>,
                            "convert_units<T>() requires numeric "
                            "or iterable base type" );
                    }
                }

                /**
                 * @brief Converts the stored value in-place to the unit pointed to by `new_units`.
                 * @param new_units Non-null pointer to the destination physical unit.
                 * @throws UnitsNotSet If `new_units` is `nullptr`, or if strict checking is enabled and current units are unset.
                 * @throws InvalidConversion If the current unit cannot be converted to `*new_units`.
                 */
                void convert_units( const Unit *new_units ) {
                    _check_units_pointer();
                    if (new_units == nullptr) {
                        throw UnitsNotSet(
                            "Passed null pointer for new units" );
                    }
                    this->convert_units( *new_units );
                }

                /**
                 * @brief Converts the stored value in-place to the named unit.
                 * @param new_units Destination unit name or alias.
                 * @throws std::out_of_range If `new_units` is not registered.
                 * @throws UnitsNotSet If strict checking is enabled and units are not set.
                 * @throws InvalidConversion If the current unit cannot be converted to `new_units`.
                 */
                void convert_units( std::string_view new_units ) {
                    this->convert_units( *Units::from_string( new_units ) );
                }

                /**
                 * @brief Returns a mutable reference to the underlying value.
                 * @return Mutable reference to the stored `BaseType`.
                 */
                BaseType& get() { return _value; }

                /**
                 * @brief Returns a const reference to the underlying value.
                 * @return Const reference to the stored `BaseType`.
                 */
                const BaseType& get() const { return _value; }

                /**
                 * @brief Returns the underlying value converted to the unit pointed to by `units` without modifying `*this`.
                 * @param units Non-null pointer to the target unit.
                 * @return Converted `BaseType` value.
                 * @throws UnitsNotSet If current units or `units` are `nullptr`.
                 * @throws InvalidConversion If the conversion is not valid.
                 */
                BaseType get_as( const Unit *units ) const {
                    _check_units_pointer( true );
                    if (units == nullptr) {
                        throw UnitsNotSet( "Target units are null" );
                    }
                    return this->get_units()->convert_to( _value, *units );
                }

                /**
                 * @brief Returns the underlying value converted to `units` without modifying `*this`.
                 * @param units Target physical unit.
                 * @return Converted `BaseType` value.
                 * @throws UnitsNotSet If current units are not set.
                 * @throws InvalidConversion If the conversion is not valid.
                 */
                BaseType get_as( const Unit& units ) const {
                    return this->get_as( &units );
                }

                /**
                 * @brief Extracts a scalar `WithUnits` at index `ind` (must be 0 for scalar base types).
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param ind Element index (must be `0`).
                 * @return Copy of `*this`.
                 * @throws std::out_of_range If `ind != 0`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> get_scalar( size_t ind ) const {
                    if (ind != 0) {
                        throw std::out_of_range(
                            "Requested non-zero index from scalar value!" );
                    }
                    return *this;
                }

                /**
                 * @brief Extracts a scalar `WithUnits` for element `ind` of an iterable base type.
                 * @tparam T Iterable base type (defaults to `BaseType`).
                 * @param ind Zero-based element index.
                 * @return A `WithUnits` wrapping the element at `ind` with the same units and strictness.
                 * @throws std::out_of_range If `ind` is out of bounds.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                WithUnits<typename T::value_type> get_scalar(
                    size_t ind ) const {
                    return WithUnits<typename T::value_type>(
                        _value.at( ind ), this->get_units(), this->strict() );
                }

                /**
                 * @brief Returns the pointer to the currently associated `Unit` (or `nullptr` if unset).
                 * @return Non-owning pointer to the active `Unit`.
                 */
                const Unit *get_units() const { return _units; }

                /**
                 * @brief Checks whether a physical unit is currently assigned.
                 * @return `true` if `get_units() != nullptr`.
                 */
                bool has_units() const { return ( _units != nullptr ); }

                /**
                 * @brief Sets the underlying value, keeping the current units.
                 * @param val New value to assign.
                 * @return Reference to `*this`.
                 */
                WithUnits<BaseType>& set( const BaseType& val ) {
                    return this->set_value( val );
                }

                /**
                 * @brief Sets both the underlying value and the associated unit pointer.
                 * @param val New value to assign.
                 * @param u Pointer to the new unit (may be `nullptr`).
                 * @return Reference to `*this`.
                 */
                WithUnits<BaseType>& set( const BaseType& val,
                                          const Unit *u ) {
                    this->set_value( val );
                    this->set_units( u );
                    return *this;
                }

                /**
                 * @brief Sets both the underlying value and the associated unit reference.
                 * @param val New value to assign.
                 * @param u Reference to the new unit.
                 * @return Reference to `*this`.
                 */
                WithUnits<BaseType>& set( const BaseType& val,
                                          const Unit& u ) {
                    return this->set( val, &u );
                }

                /**
                 * @brief Sets the associated unit pointer without converting the stored value.
                 * @param u Pointer to the unit (may be `nullptr`).
                 * @return Reference to `*this`.
                 */
                WithUnits<BaseType>& set_units( const Unit *u ) {
                    _units = u;
                    return *this;
                }

                /**
                 * @brief Sets the associated unit without converting the stored value.
                 * @param u Reference to the unit.
                 * @return Reference to `*this`.
                 */
                WithUnits<BaseType>& set_units( const Unit& u ) {
                    return this->set_units( &u );
                }

                /**
                 * @brief Sets the associated unit by name without converting the stored value.
                 * @param u Unit name or alias looked up via `Units::from_string`.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `u` is not registered.
                 */
                WithUnits<BaseType>& set_units( std::string_view u ) {
                    return this->set_units( Units::from_string( u ) );
                }

                /**
                 * @brief Replaces the stored underlying value without changing units.
                 * @param val New value to store.
                 * @return Reference to `*this`.
                 */
                WithUnits<BaseType>& set_value( const BaseType& val ) {
                    _value = val;
                    return *this;
                }

                /**
                 * @brief Returns the number of elements (`1` for scalars, or `_value.size()` for containers).
                 * @return Element count.
                 */
                size_t size() const {
                    if constexpr (is_numeric_v<BaseType>) {
                        return 1;
                    } else if constexpr (is_iterable_v<BaseType>) {
                        return _value.size();
                    } else {
                        static_assert( NCPA::types::always_false_v<BaseType>,
                                       "size<T>() requires numeric "
                                       "or iterable base type" );
                    }
                }

                /**
                 * @brief Copies the underlying value(s) into a flat `std::vector`.
                 * @return Single-element vector for scalars, or a `std::vector` copy of elements for iterables.
                 */
                auto to_vector() const {
                    if constexpr (is_numeric_v<BaseType>) {
                        return std::vector<BaseType> { _value };
                    } else if constexpr (is_iterable_v<BaseType>) {
                        std::vector<typename BaseType::value_type> out;
                        out.reserve( this->size() );
                        std::copy( _value.begin(), _value.end(),
                                   std::back_inserter( out ) );
                        return out;
                    } else {
                        static_assert( NCPA::types::always_false_v<BaseType>,
                                       "to_vector<T>() requires numeric "
                                       "or iterable base type" );
                    }
                }

                /**
                 * @brief Returns whether strict unit checking is enabled.
                 * @return `true` if strict unit checking is active.
                 */
                bool strict() const { return _strict; }

                /**
                 * @brief Enables or disables strict unit checking.
                 * @param tf `true` to enable strict unit checking, `false` to disable it.
                 */
                void strict( bool tf ) { _strict = tf; }

                /**
                 * @brief Mutable indexed element access (delegates to `at(n)`).
                 * @param n Zero-based element index.
                 * @return Mutable reference to the element at `n`.
                 * @throws std::out_of_range If `n` is out of bounds.
                 */
                auto& operator[]( size_t n ) { return this->at( n ); }

                /**
                 * @brief Const indexed element access (delegates to `at(n)`).
                 * @param n Zero-based element index.
                 * @return Const reference to the element at `n`.
                 * @throws std::out_of_range If `n` is out of bounds.
                 */
                const auto& operator[]( size_t n ) const {
                    return this->at( n );
                }

                /**
                 * @brief Unit-aware addition of two numeric `WithUnits` values, converting `second` to `*this`'s units.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Right-hand operand.
                 * @return Sum expressed in `*this`'s units.
                 * @throws UnitsNotSet If units are missing and strict checking is enabled on either operand.
                 * @throws InvalidConversion If the operands have incompatible units.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator+( const WithUnits<T>& second ) const {
                    WithUnits<T> temp1( *this );
                    temp1 += second;
                    return temp1;
                }

                /**
                 * @brief Adds a raw scalar (assumed to be in `*this`'s units) to a numeric `WithUnits`.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Raw scalar addend.
                 * @return New `WithUnits<T>` holding the sum.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator+( T second ) const {
                    WithUnits<T> temp1( *this );
                    temp1._value += second;
                    return temp1;
                }

                /**
                 * @brief Unit-aware compound addition, converting `second` into `*this`'s units before adding.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Right-hand operand.
                 * @return Reference to `*this`.
                 * @throws UnitsNotSet If units are missing and strict checking is enabled on either operand.
                 * @throws InvalidConversion If the operands have incompatible units.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator+=( const WithUnits<T>& second ) {
                    _check_units_pointer();
                    if (!has_units() || !second.has_units()) {
                        if (!( this->strict() || second.strict() )) {
                            this->_value += second.get();
                            return *this;
                        } else {
                            throw UnitsNotSet( "One or more units not set and "
                                               "strict checking enabled" );
                        }
                    } else if (this->_units->is_convertible_to(
                                   *( second._units ) )) {
                        this->_value += second.get_as( *( this->_units ) );
                        return *this;
                    }
                    throw this->_units->invalid_conversion( *second._units );
                }

                /**
                 * @brief Compound addition with a raw scalar in `*this`'s units.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param val Raw scalar addend.
                 * @return Reference to `*this`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator+=( T val ) {
                    this->_value += val;
                    return *this;
                }

                /**
                 * @brief Unit-aware subtraction of two numeric `WithUnits` values, converting `second` to `*this`'s units.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Subtrahend.
                 * @return Difference expressed in `*this`'s units.
                 * @throws UnitsNotSet If units are missing and strict checking is enabled on either operand.
                 * @throws InvalidConversion If the operands have incompatible units.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator-( const WithUnits<T>& second ) const {
                    WithUnits<T> temp1( *this );
                    temp1 -= second;
                    return temp1;
                }

                /**
                 * @brief Subtracts a raw scalar (assumed to be in `*this`'s units) from a numeric `WithUnits`.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Raw scalar subtrahend.
                 * @return New `WithUnits<T>` holding the difference.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator-( T second ) const {
                    WithUnits<T> temp1( *this );
                    temp1._value -= second;
                    return temp1;
                }

                /**
                 * @brief Unit-aware compound subtraction, converting `second` into `*this`'s units before subtracting.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Subtrahend.
                 * @return Reference to `*this`.
                 * @throws UnitsNotSet If units are missing and strict checking is enabled on either operand.
                 * @throws InvalidConversion If the operands have incompatible units.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator-=( const WithUnits<T>& second ) {
                    _check_units_pointer();
                    if (!has_units() || !second.has_units()) {
                        if (!( this->strict() || second.strict() )) {
                            this->_value -= second.get();
                            return *this;
                        } else {
                            throw UnitsNotSet( "One or more units not set and "
                                               "strict checking enabled" );
                        }
                    } else if (this->_units->is_convertible_to(
                                   *( second._units ) )) {
                        this->_value -= second.get_as( *( this->_units ) );
                        return *this;
                    }
                    throw this->_units->invalid_conversion( *second._units );
                }

                /**
                 * @brief Compound subtraction with a raw scalar in `*this`'s units.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Raw scalar subtrahend.
                 * @return Reference to `*this`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator-=( T second ) {
                    this->_value -= second;
                    return *this;
                }

                /**
                 * @brief Scales the stored numeric value in-place by a dimensionless scalar factor.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param factor Multiplicative scalar factor.
                 * @return Reference to `*this`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator*=( T factor ) {
                    this->_value *= factor;
                    return *this;
                }

                /**
                 * @brief Compound multiplication with another `WithUnits`, converting `second` into `*this`'s units first.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Right-hand operand.
                 * @return Reference to `*this`.
                 * @throws UnitsNotSet If units are missing and strict checking is enabled on either operand.
                 * @throws InvalidConversion If the operands have incompatible units.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator*=( const WithUnits<T>& second ) {
                    _check_units_pointer();
                    if (!has_units() || !second.has_units()) {
                        if (!( this->strict() || second.strict() )) {
                            this->_value *= second.get();
                            return *this;
                        } else {
                            throw UnitsNotSet( "One or more units not set and "
                                               "strict checking enabled" );
                        }
                    } else if (this->_units->is_convertible_to(
                                   *( second._units ) )) {
                        this->_value *= second.get_as( *( this->_units ) );
                        return *this;
                    }
                    throw this->_units->invalid_conversion( *second._units );
                }

                /**
                 * @brief Returns a copy scaled by a dimensionless scalar factor.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param factor Multiplicative scalar factor.
                 * @return New scaled `WithUnits<T>`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator*( T factor ) const {
                    WithUnits<T> temp( *this );
                    temp *= factor;
                    return temp;
                }

                /**
                 * @brief Divides the stored numeric value in-place by a dimensionless scalar factor.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param factor Scalar divisor.
                 * @return Reference to `*this`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator/=( T factor ) {
                    this->_value /= factor;
                    return *this;
                }

                /**
                 * @brief Compound division by another `WithUnits`, converting `second` into `*this`'s units first.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param second Divisor operand.
                 * @return Reference to `*this`.
                 * @throws UnitsNotSet If units are missing and strict checking is enabled on either operand.
                 * @throws InvalidConversion If the operands have incompatible units.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator/=( const WithUnits<T>& second ) {
                    _check_units_pointer();
                    if (!has_units() || !second.has_units()) {
                        if (!( this->strict() || second.strict() )) {
                            this->_value /= second.get();
                            return *this;
                        } else {
                            throw UnitsNotSet( "One or more units not set and "
                                               "strict checking enabled" );
                        }
                    } else if (this->_units->is_convertible_to(
                                   *( second._units ) )) {
                        this->_value /= second.get_as( *( this->_units ) );
                        return *this;
                    }
                    throw this->_units->invalid_conversion( *second._units );
                }

                /**
                 * @brief Returns a copy divided by a dimensionless scalar factor.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @param factor Scalar divisor.
                 * @return New divided `WithUnits<T>`.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator/( T factor ) const {
                    WithUnits<T> temp( *this );
                    temp /= factor;
                    return temp;
                }

                /**
                 * @brief Unary negation preserving units and strictness.
                 * @tparam T Numeric base type (defaults to `BaseType`).
                 * @return New `WithUnits<T>` with negated value.
                 */
                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator-() const {
                    WithUnits<T> temp1( *this );
                    temp1._value = -temp1._value;
                    return temp1;
                }

            private:
                BaseType _value;
                const Unit *_units = nullptr;
                bool _strict       = NCPA_UNITS_WITHUNITS_STRICT_DEFAULT;

                void _check_units_pointer() const {
                    _check_units_pointer( _strict );
                }

                void _check_units_pointer( bool force_strict ) const {
                    if (force_strict && _units == nullptr) {
                        throw UnitsNotSet();
                    }
                }
        };

        /**
         * @brief Unit-aware equality comparison for numeric `WithUnits` values.
         * @tparam T Numeric value type.
         * @param a Left-hand operand.
         * @param b Right-hand operand.
         * @return `true` if `a` and `b` have convertible units and equal values after unit conversion; `false` if units are incompatible.
         * @throws UnitsNotSet If either operand has null units.
         */
        template<typename T>
        std::enable_if_t<is_numeric_v<T>, bool> operator==(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            if (a.get_units() == nullptr || b.get_units() == nullptr) {
                throw UnitsNotSet(
                    "One or both units in equality test is null" );
            } else if (a.get_units()->is_convertible_to(
                           *( b.get_units() ) )) {
                return NCPA::math::equals( a.get(),
                                           b.get_as( *( a.get_units() ) ) );
            } else {
                return false;
            }
        }

        /**
         * @brief Unit-aware inequality comparison for numeric `WithUnits` values.
         * @tparam T Numeric value type.
         * @param a Left-hand operand.
         * @param b Right-hand operand.
         * @return `true` if `!(a == b)`.
         * @throws UnitsNotSet If either operand has null units.
         */
        template<typename T>
        std::enable_if_t<is_numeric_v<T>, bool> operator!=(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            return !( a == b );
        }

        /**
         * @brief Unit-aware greater-than-or-equal comparison for arithmetic `WithUnits` values.
         * @tparam T Arithmetic value type.
         * @param a Left-hand operand.
         * @param b Right-hand operand.
         * @return `true` if `a` is greater than or equal to `b` after unit conversion.
         * @throws UnitsNotSet If either operand has null units.
         * @throws InvalidConversion If the operands have incompatible units.
         */
        template<typename T>
        std::enable_if_t<std::is_arithmetic_v<T>, bool> operator>=(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            return !( a < b );
        }

        /**
         * @brief Unit-aware less-than-or-equal comparison for arithmetic `WithUnits` values.
         * @tparam T Arithmetic value type.
         * @param a Left-hand operand.
         * @param b Right-hand operand.
         * @return `true` if `a` is less than or equal to `b` after unit conversion.
         * @throws UnitsNotSet If either operand has null units.
         * @throws InvalidConversion If the operands have incompatible units.
         */
        template<typename T>
        std::enable_if_t<std::is_arithmetic_v<T>, bool> operator<=(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            return !( a > b );
        }

        /**
         * @brief Unit-aware greater-than comparison for arithmetic `WithUnits` values.
         * @tparam T Arithmetic value type.
         * @param a Left-hand operand.
         * @param b Right-hand operand.
         * @return `true` if `a` is strictly greater than `b` after unit conversion.
         * @throws UnitsNotSet If either operand has null units.
         * @throws InvalidConversion If the operands have incompatible units.
         */
        template<typename T>
        std::enable_if_t<std::is_arithmetic_v<T>, bool> operator>(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            if (a.get_units() == nullptr || b.get_units() == nullptr) {
                throw UnitsNotSet(
                    "One or both units is null in comparison" );
            } else if (a.get_units()->is_convertible_to(
                           *( b.get_units() ) )) {
                return a.get() > b.get_as( *( a.get_units() ) );
            }
            throw a.get_units()->invalid_conversion( *b.get_units() );
        }

        /**
         * @brief Unit-aware less-than comparison for arithmetic `WithUnits` values.
         * @tparam T Arithmetic value type.
         * @param a Left-hand operand.
         * @param b Right-hand operand.
         * @return `true` if `a` is strictly less than `b` after unit conversion.
         * @throws UnitsNotSet If either operand has null units.
         * @throws InvalidConversion If the operands have incompatible units.
         */
        template<typename T>
        std::enable_if_t<std::is_arithmetic_v<T>, bool> operator<(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            if (a.get_units() == nullptr || b.get_units() == nullptr) {
                throw UnitsNotSet(
                    "One or both units is null in comparison" );
            } else if (a.get_units()->is_convertible_to(
                           *( b.get_units() ) )) {
                return a.get() < b.get_as( *( a.get_units() ) );
            }
            throw a.get_units()->invalid_conversion( *b.get_units() );
        }

        /**
         * @brief Convenience alias for a `NCPA::arrays::SmartVector<T>` associated with physical units.
         * @tparam T Element type (defaults to `double`).
         */
        template<typename T = double>
        using SmartVectorWithUnits = WithUnits<NCPA::arrays::SmartVector<T>>;
    }  // namespace units

    namespace types {
        /**
         * @brief Type trait evaluating to `true` if `T` is a specialization of `NCPA::units::WithUnits`.
         * @tparam T The type to inspect.
         */
        template<typename T>
        struct has_units : std::false_type {};

        /**
         * @brief Partial specialization of `has_units` for `NCPA::units::WithUnits<T>`.
         * @tparam T Underlying value type wrapped by `WithUnits`.
         */
        template<typename T>
        struct has_units<NCPA::units::WithUnits<T>> : std::true_type {};

        /**
         * @brief Convenience variable template equal to the boolean value of `has_units<T>`.
         * @tparam T The type to inspect.
         */
        template<typename T>
        inline constexpr bool has_units_v = has_units<T>::value;
    }  // namespace types
}  // namespace NCPA
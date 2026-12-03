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
#  define NCPA_UNITS_WITHUNITS_STRICT_DEFAULT false
#endif

namespace NCPA {
    namespace units {
        using NCPA::types::is_iterable_v;
        using NCPA::types::is_numeric_v;

        template<typename BaseType>
        class WithUnits {
            public:
                using value_type = BaseType;

                WithUnits() : _value {}, _units { nullptr } {}

                WithUnits( BaseType value ) :
                    _value { std::move( value ) },
                    _units { nullptr },
                    _strict { NCPA_UNITS_WITHUNITS_STRICT_DEFAULT } {}

                WithUnits( BaseType value, const Unit *u,
                           bool strict
                           = NCPA_UNITS_WITHUNITS_STRICT_DEFAULT ) :
                    _value { std::move( value ) },
                    _units { u },
                    _strict { strict } {}

                WithUnits( BaseType value, const Unit& u,
                           bool strict
                           = NCPA_UNITS_WITHUNITS_STRICT_DEFAULT ) :
                    _value { std::move( value ) },
                    _units { &u },
                    _strict { strict } {}

                WithUnits( BaseType value, std::string_view u,
                           bool strict
                           = NCPA_UNITS_WITHUNITS_STRICT_DEFAULT ) :
                    _value { std::move( value ) },
                    _units { Units::from_string( u ) },
                    _strict { strict } {}

                template<
                    typename T,
                    std::enable_if_t<std::is_convertible_v<T, BaseType>
                                         && !std::is_same_v<T, BaseType>,
                                     int> = 0>
                WithUnits( const WithUnits<T>& other ) :
                    _value( other.get() ),
                    _units { other.get_units() },
                    _strict { other.strict() } {}

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                WithUnits( const WithUnits<typename T::value_type>& other ) :
                    _value { other.get() },
                    _units { other.get_units() },
                    _strict { other.strict() } {}

                WithUnits( const WithUnits& )                 = default;
                WithUnits( WithUnits<BaseType>&& other ) noexcept = default;

                WithUnits<BaseType>& operator=( WithUnits<BaseType> other ) {
                    swap( *this, other );
                    return *this;
                }

                WithUnits<BaseType>& operator=( BaseType other ) {
                    _value = std::move( other );
                    return *this;
                }

                friend void swap( WithUnits<BaseType>& a,
                                  WithUnits<BaseType>& b ) noexcept {
                    using std::swap;
                    swap( a._value, b._value );
                    swap( a._units, b._units );
                    swap( a._strict, b._strict );
                }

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

                WithUnits<BaseType> as( const Unit *units ) const {
                    if (units == nullptr) {
                        throw UnitsNotSet( "Can't convert to a null unit" );
                    }
                    return this->as( *units );
                }

                WithUnits<BaseType> as( std::string_view units ) const {
                    return this->as( Units::from_string( units ) );
                }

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
                BaseType& operator*() noexcept { return _value; }

                const BaseType& operator*() const noexcept { return _value; }

                template<typename T = BaseType,
                         std::enable_if_t<std::is_class_v<T>, int> = 0>
                BaseType *operator->() noexcept {
                    return &_value;
                }

                template<typename T = BaseType,
                         std::enable_if_t<std::is_class_v<T>, int> = 0>
                const BaseType *operator->() const noexcept {
                    return &_value;
                }

                explicit operator const BaseType&() const noexcept {
                    return _value;
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto begin() {
                    return _value.begin();
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto end() {
                    return _value.end();
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto begin() const {
                    return _value.begin();
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto end() const {
                    return _value.end();
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto cbegin() const {
                    return _value.cbegin();
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                auto cend() const {
                    return _value.cend();
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                bool empty() const {
                    return _value.empty();
                }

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

                void convert_units( const Unit *new_units ) {
                    _check_units_pointer();
                    if (new_units == nullptr) {
                        throw UnitsNotSet(
                            "Passed null pointer for new units" );
                    }
                    this->convert_units( *new_units );
                }

                void convert_units( std::string_view new_units ) {
                    this->convert_units( *Units::from_string( new_units ) );
                }

                BaseType& get() { return _value; }

                const BaseType& get() const { return _value; }

                BaseType get_as( const Unit *units ) const {
                    _check_units_pointer( true );
                    if (units == nullptr) {
                        throw UnitsNotSet( "Target units are null" );
                    }
                    return this->get_units()->convert_to( _value, *units );
                }

                BaseType get_as( const Unit& units ) const {
                    return this->get_as( &units );
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> get_scalar( size_t ind ) const {
                    if (ind != 0) {
                        throw std::out_of_range(
                            "Requested non-zero index from scalar value!" );
                    }
                    return *this;
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_iterable_v<T>, int> = 0>
                WithUnits<typename T::value_type> get_scalar(
                    size_t ind ) const {
                    return WithUnits<typename T::value_type>(
                        _value.at( ind ), this->get_units(), this->strict() );
                }

                const Unit *get_units() const { return _units; }

                bool has_units() const { return ( _units != nullptr ); }

                WithUnits<BaseType>& set( const BaseType& val ) {
                    return this->set_value( val );
                }

                WithUnits<BaseType>& set( const BaseType& val,
                                          const Unit *u ) {
                    this->set_value( val );
                    this->set_units( u );
                    return *this;
                }

                WithUnits<BaseType>& set( const BaseType& val,
                                          const Unit& u ) {
                    return this->set( val, &u );
                }

                WithUnits<BaseType>& set_units( const Unit *u ) {
                    _units = u;
                    return *this;
                }

                WithUnits<BaseType>& set_units( const Unit& u ) {
                    return this->set_units( &u );
                }

                WithUnits<BaseType>& set_units( std::string_view u ) {
                    return this->set_units( Units::from_string( u ) );
                }

                WithUnits<BaseType>& set_value( const BaseType& val ) {
                    _value = val;
                    return *this;
                }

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

                bool strict() const { return _strict; }

                void strict( bool tf ) { _strict = tf; }

                auto& operator[]( size_t n ) { return this->at( n ); }

                const auto& operator[]( size_t n ) const {
                    return this->at( n );
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator+( const WithUnits<T>& second ) const {
                    WithUnits<T> temp1( *this );
                    temp1 += second;
                    return temp1;
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator+( T second ) const {
                    WithUnits<T> temp1( *this );
                    temp1._value += second;
                    return temp1;
                }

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

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator+=( T val ) {
                    this->_value += val;
                    return *this;
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator-( const WithUnits<T>& second ) const {
                    WithUnits<T> temp1( *this );
                    temp1 -= second;
                    return temp1;
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator-( T second ) const {
                    WithUnits<T> temp1( *this );
                    temp1._value -= second;
                    return temp1;
                }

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

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator-=( T second ) {
                    this->_value -= second;
                    return *this;
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator*=( T factor ) {
                    this->_value *= factor;
                    return *this;
                }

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

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator*( T factor ) const {
                    WithUnits<T> temp( *this );
                    temp *= factor;
                    return temp;
                }

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T>& operator/=( T factor ) {
                    this->_value /= factor;
                    return *this;
                }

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

                template<typename T = BaseType,
                         std::enable_if_t<is_numeric_v<T>, int> = 0>
                WithUnits<T> operator/( T factor ) const {
                    WithUnits<T> temp( *this );
                    temp /= factor;
                    return temp;
                }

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

        template<typename T>
        std::enable_if_t<is_numeric_v<T>, bool> operator!=(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            return !( a == b );
        }

        template<typename T>
        std::enable_if_t<std::is_arithmetic_v<T>, bool> operator>=(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            return !( a < b );
        }

        template<typename T>
        std::enable_if_t<std::is_arithmetic_v<T>, bool> operator<=(
            const WithUnits<T>& a, const WithUnits<T>& b ) {
            return !( a > b );
        }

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

        template<typename T = double>
        using SmartVectorWithUnits = WithUnits<NCPA::arrays::SmartVector<T>>;
    }  // namespace units

    namespace types {
        template<typename T>
        struct has_units : std::false_type {};

        template<typename T>
        struct has_units<NCPA::units::WithUnits<T>> : std::true_type {};

        template<typename T>
        inline constexpr bool has_units_v = has_units<T>::value;
    }  // namespace types
}  // namespace NCPA
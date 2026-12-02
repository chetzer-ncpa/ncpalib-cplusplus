#pragma once

#include "NCPA/types.hpp"

namespace NCPA {
    namespace units {
        class Unit;
        class Units;
        template<typename>
        class WithUnits;

        template<typename T = double,
                 std::enable_if_t<std::is_floating_point_v<T>, int> ENABLER
                 = 0>
        class ScalarWithUnits;

        template<typename T = double,
                 std::enable_if_t<std::is_floating_point_v<T>, int> ENABLER
                 = 0>
        class VectorWithUnits;

        template<typename T = double,
                 std::enable_if_t<std::is_floating_point_v<T>, int> ENABLER
                 = 0>
        class Vector2DWithUnits;

        template<typename T = double,
                 std::enable_if_t<std::is_floating_point_v<T>, int> ENABLER
                 = 0>
        class Vector3DWithUnits;

        namespace details {
            static const Unit *_units_from_string( const std::string& key );
        }
    }  // namespace units

    namespace types {
        template<typename T>
        struct is_unit_convertible
            : std::bool_constant<std::is_floating_point_v<T>> {};

        template<typename T>
        struct is_unit_convertible<std::complex<T>>
            : std::bool_constant<std::is_floating_point_v<T>> {};

        template<typename T>
        inline constexpr bool is_unit_convertible_v
            = is_unit_convertible<T>::value;

        template<typename T, typename = void>
        struct is_unit_convertible_container : std::false_type {};

        template<typename T>
        using iterable_value_t
            = std::decay_t<decltype( *std::begin( std::declval<T&>() ) )>;

        template<typename T>
        struct is_unit_convertible_container<
            T,
            std::enable_if_t<is_iterable_v<T>
                             && !std::is_same_v<std::decay_t<T>, std::string>>>
            : std::bool_constant<is_unit_convertible_v<iterable_value_t<T>>> {
        };

        template<typename T>
        inline constexpr bool is_unit_convertible_container_v
            = is_unit_convertible_container<T>::value;

        template<typename T>
        inline constexpr bool supports_units_v
            = is_unit_convertible_v<T> || is_unit_convertible_container_v<T>;

    }  // namespace types
}  // namespace NCPA

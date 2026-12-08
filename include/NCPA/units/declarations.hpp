/**
 * @file NCPA/units/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Forward declarations and unit-compatibility type traits for the units module.
 *
 * Declares the primary classes of `NCPA::units` and defines compile-time type
 * traits in `NCPA::types` that detect whether a scalar or container type
 * supports physical unit conversions.
 *
 * @code{.cpp}
 * #include "NCPA/units/declarations.hpp"
 * #include <complex>
 * #include <vector>
 *
 * static_assert( NCPA::types::is_unit_convertible_v<double> );
 * static_assert( NCPA::types::is_unit_convertible_v<std::complex<double>> );
 * static_assert( NCPA::types::is_unit_convertible_container_v<std::vector<double>> );
 * static_assert( NCPA::types::supports_units_v<std::vector<float>> );
 * @endcode
 */
#pragma once

#include "NCPA/types.hpp"

#include <string_view>

namespace NCPA {
    namespace units {
        class Unit;
        class Units;
        template<typename>
        class WithUnits;

        template<typename T = double,
                 std::enable_if_t<std::is_floating_point_v<T>, int> = 0>
        class ScalarWithUnits;

        template<typename T = double,
                 std::enable_if_t<std::is_floating_point_v<T>, int> = 0>
        class VectorWithUnits;

        template<typename T = double,
                 std::enable_if_t<std::is_floating_point_v<T>, int> = 0>
        class Vector2DWithUnits;

        template<typename T = double,
                 std::enable_if_t<std::is_floating_point_v<T>, int> = 0>
        class Vector3DWithUnits;

        namespace details {
            inline const Unit *_units_from_string( std::string_view key );
        }
    }  // namespace units

    namespace types {
        /**
         * @brief Type trait evaluating to `true` if scalar type `T` supports unit conversion.
         *
         * Evaluates to `true` for floating-point types and specializations of
         * `std::complex` with floating-point components.
         *
         * @tparam T The type to inspect.
         */
        template<typename T>
        struct is_unit_convertible
            : std::bool_constant<std::is_floating_point_v<T>> {};

        /**
         * @brief Partial specialization of `is_unit_convertible` for `std::complex<T>`.
         * @tparam T Component type of the complex number.
         */
        template<typename T>
        struct is_unit_convertible<std::complex<T>>
            : std::bool_constant<std::is_floating_point_v<T>> {};

        /**
         * @brief Convenience variable template equal to the boolean value of `is_unit_convertible<T>`.
         * @tparam T The type to inspect.
         */
        template<typename T>
        inline constexpr bool is_unit_convertible_v
            = is_unit_convertible<T>::value;

        /**
         * @brief Type trait evaluating to `true` if `T` is a non-string iterable container of unit-convertible elements.
         * @tparam T The container type to inspect.
         */
        template<typename T, typename = void>
        struct is_unit_convertible_container : std::false_type {};

        /**
         * @brief Deduces the decayed value type yielded by dereferencing `std::begin` on `T`.
         * @tparam T An iterable type.
         */
        template<typename T>
        using iterable_value_t
            = std::decay_t<decltype( *std::begin( std::declval<T&>() ) )>;

        /**
         * @brief Partial specialization of `is_unit_convertible_container` for non-string iterable types.
         * @tparam T The iterable container type to inspect.
         */
        template<typename T>
        struct is_unit_convertible_container<
            T,
            std::enable_if_t<is_iterable_v<T>
                             && !std::is_same_v<std::decay_t<T>, std::string>>>
            : std::bool_constant<is_unit_convertible_v<iterable_value_t<T>>> {
        };

        /**
         * @brief Convenience variable template equal to the boolean value of `is_unit_convertible_container<T>`.
         * @tparam T The container type to inspect.
         */
        template<typename T>
        inline constexpr bool is_unit_convertible_container_v
            = is_unit_convertible_container<T>::value;

        /**
         * @brief Evaluates to `true` if `T` is either a unit-convertible scalar or container.
         * @tparam T The type to inspect.
         */
        template<typename T>
        inline constexpr bool supports_units_v
            = is_unit_convertible_v<T> || is_unit_convertible_container_v<T>;

    }  // namespace types
}  // namespace NCPA

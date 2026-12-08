/**
 * @file NCPA/types.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Custom C++17 type traits extending `<type_traits>`.
 *
 * Defines SFINAE-friendly type traits and @c _v variable templates in
 * @ref NCPA::types for detecting complex and numeric types, STL containers
 * and strings, iterable ranges, streamability, dereferenceability, and
 * string conversion capabilities.
 *
 * @code{.cpp}
 * #include "NCPA/types.hpp"
 * #include <complex>
 * #include <vector>
 *
 * static_assert( NCPA::types::is_complex_v<std::complex<double>> );
 * static_assert( NCPA::types::is_numeric_v<std::complex<float>> );
 * static_assert( NCPA::types::is_iterable_of_v<std::vector<int>, double> );
 * static_assert( NCPA::types::has_output_operator_v<std::string> );
 * @endcode
 */


#pragma once

#include <complex>
#include <ostream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    /**
     * @namespace NCPA::types
     * @brief Custom compile-time type traits and variable templates.
     */
    namespace types {

        /** @brief Re-export of @c std::void_t for SFINAE detection idioms. */
        using std::void_t;

        /**
         * @brief Dependent false constant useful in @c static_assert within
         *        @c if constexpr branches.
         */
        template<class>
        inline constexpr bool always_false_v = false;

        // decltype( *std::declval<T>() ):
        // declval<T>.method() lets you get a dummy instance of t.method()
        // without having to actually create an object.  It can't be actually
        // evaluated but you can use decltype() to get the type that the method
        // returns.  In this case, we are getting the type returned by the *
        // operator.  If the type actually exists (i.e. the dereference
        // operator is implemented by T), then the void_t template will exist
        // and the template function will be used.  If it doesn't, then the
        // void_t template can't be built, and we will default to the first
        // template, which always evaluates false.
        /**
         * @brief Type trait checking whether an expression of type @p T can be
         *        dereferenced with unary @c operator*.
         * @tparam T Type to test.
         */
        template<typename T, typename = void>
        struct is_dereferenceable : std::false_type {};

        /**
         * @brief Specialization of @ref is_dereferenceable for dereferenceable
         *        types.
         * @tparam T Type supporting unary @c operator*.
         */
        template<typename T>
        struct is_dereferenceable<T, void_t<decltype( *std::declval<T>() )>>
            : std::true_type {};

        /**
         * @brief Convenience variable template for @ref is_dereferenceable.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool is_dereferenceable_v
            = is_dereferenceable<T>::value;

        /**
         * @brief Type trait checking whether @p T is an instantiation of
         *        @c std::basic_string.
         * @tparam T Type to test.
         */
        template<typename T>
        struct is_std_string : std::false_type {};

        /**
         * @brief Specialization of @ref is_std_string for
         *        @c std::basic_string.
         * @tparam CharT Character type.
         * @tparam Traits Character traits type.
         * @tparam Alloc Allocator type.
         */
        template<typename CharT, typename Traits, typename Alloc>
        struct is_std_string<std::basic_string<CharT, Traits, Alloc>>
            : std::true_type {};

        /**
         * @brief Convenience variable template for @ref is_std_string.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool is_std_string_v = is_std_string<T>::value;

        /**
         * @brief Type trait checking whether @p T is an instantiation of
         *        @c std::complex.
         * @tparam T Type to test.
         */
        template<typename T>
        struct is_complex : std::false_type {};

        /**
         * @brief Specialization of @ref is_complex for @c std::complex.
         * @tparam T Underlying scalar type of @c std::complex.
         */
        template<typename T>
        struct is_complex<std::complex<T>> : std::true_type {};

        /**
         * @brief Convenience variable template for @ref is_complex.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool is_complex_v = is_complex<T>::value;

        /**
         * @brief Type trait checking whether a type supports stream insertion
         *        into @c std::ostream via @c operator<<.
         */
        template<typename, typename = void>
        struct has_output_operator : std::false_type {};

        /**
         * @brief Specialization of @ref has_output_operator for types
         *        supporting @c std::ostream::operator<<.
         * @tparam T Type supporting stream insertion.
         */
        template<typename T>
        struct has_output_operator<
            T, std::void_t<decltype( std::declval<std::ostream&>()
                                     << std::declval<const T&>() )>>
            : std::true_type {};

        /**
         * @brief Convenience variable template for @ref has_output_operator.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool has_output_operator_v
            = has_output_operator<T>::value;

        /**
         * @brief Type trait checking whether @p T is an arithmetic type or
         *        @c std::complex.
         * @tparam T Type to test.
         */
        template<typename T>
        struct is_numeric
            : std::bool_constant<std::is_arithmetic_v<T> || is_complex_v<T>> {
        };

        /**
         * @brief Convenience variable template for @ref is_numeric.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool is_numeric_v = is_numeric<T>::value;

        /**
         * @brief Type trait checking whether a type supports @c std::begin and
         *        @c std::end.
         */
        template<typename, typename = void>
        struct is_iterable : std::false_type {};

        /**
         * @brief Specialization of @ref is_iterable for iterable types.
         * @tparam T Type supporting @c std::begin and @c std::end.
         */
        template<typename T>
        struct is_iterable<
            T, std::void_t<decltype( std::begin( std::declval<T>() ) ),
                           decltype( std::end( std::declval<T>() ) )>>
            : std::true_type {};

        /**
         * @brief Convenience variable template for @ref is_iterable.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool is_iterable_v = is_iterable<T>::value;

        // template<typename T>
        // using iterable_value_t
        //     = std::decay_t<decltype( *std::begin( std::declval<T&>() ) )>;

        /**
         * @brief Type trait checking whether a type is iterable and its
         *        decayed element type is convertible to a target type.
         */
        template<typename, typename, typename = void>
        struct is_iterable_of : std::false_type {};

        /**
         * @brief Specialization of @ref is_iterable_of for iterable types
         *        whose elements are tested for convertibility to @p U.
         * @tparam T Iterable container or range type.
         * @tparam U Target element type.
         */
        template<typename T, typename U>
        struct is_iterable_of<T, U, std::enable_if_t<is_iterable_v<T>>>
            : std::is_convertible<
                  std::decay_t<decltype( *std::begin( std::declval<T>() ) )>,
                  U> {};

        /**
         * @brief Convenience variable template for @ref is_iterable_of.
         * @tparam T Iterable container or range type.
         * @tparam U Target element type.
         */
        template<typename T, typename U>
        inline constexpr bool is_iterable_of_v = is_iterable_of<T, U>::value;

        /**
         * @brief Type trait checking whether a type is an instantiation of
         *        @c std::vector.
         */
        template<typename>
        struct is_std_vector : std::false_type {};

        /**
         * @brief Specialization of @ref is_std_vector for @c std::vector.
         * @tparam T Element type.
         * @tparam Alloc Allocator type.
         */
        template<typename T, typename Alloc>
        struct is_std_vector<std::vector<T, Alloc>> : std::true_type {};

        /**
         * @brief Convenience variable template for @ref is_std_vector.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool is_std_vector_v = is_std_vector<T>::value;

        /**
         * @brief Type trait checking whether unqualified @c to_string(x) is
         *        callable via ADL or visible declarations.
         */
        template<typename, typename = void>
        struct can_use_to_string : std::false_type {};

        /**
         * @brief Specialization of @ref can_use_to_string for types supporting
         *        unqualified @c to_string().
         * @tparam T Type to test.
         */
        template<typename T>
        struct can_use_to_string<
            T, std::void_t<decltype( to_string( std::declval<T>() ) )>>
            : std::true_type {};

        /**
         * @brief Convenience variable template for @ref can_use_to_string.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool can_use_to_string_v
            = can_use_to_string<T>::value;

        /**
         * @brief Type trait checking whether @c std::to_string(x) is valid for
         *        a type.
         */
        template<typename, typename = void>
        struct can_use_std_to_string : std::false_type {};

        /**
         * @brief Specialization of @ref can_use_std_to_string for types
         *        accepted by @c std::to_string().
         * @tparam T Type to test.
         */
        template<typename T>
        struct can_use_std_to_string<
            T, std::void_t<decltype( std::to_string( std::declval<T>() ) )>>
            : std::true_type {};

        /**
         * @brief Convenience variable template for @ref can_use_std_to_string.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool can_use_std_to_string_v
            = can_use_std_to_string<T>::value;

        template<typename T>
        struct [[deprecated(
            "Use std::is_destructible_v and type traits directly" )]]
        is_deleteable
            : std::bool_constant<std::is_destructible_v<T>
                                 && !std::is_fundamental_v<T>
                                 && !is_complex_v<T>> {};

        /**
         * @brief Type trait checking whether a type defines a zero-argument
         *        @c to_string() member function.
         */
        template<typename, typename = void>
        struct has_to_string : std::false_type {};

        /**
         * @brief Specialization of @ref has_to_string for types providing a
         *        @c to_string() member function.
         * @tparam T Type to test.
         */
        template<typename T>
        struct has_to_string<
            T, std::void_t<decltype( std::declval<T>().to_string() )>>
            : std::true_type {};

        /**
         * @brief Convenience variable template for @ref has_to_string.
         * @tparam T Type to test.
         */
        template<typename T>
        inline constexpr bool has_to_string_v = has_to_string<T>::value;

        /**
         * @brief Type trait checking whether every decayed type in @p Ts is
         *        arithmetic.
         * @tparam Ts Parameter pack of types to check.
         */
        template<typename... Ts>
        struct all_arithmetic
            : std::bool_constant<(
                  ... && std::is_arithmetic_v<std::decay_t<Ts>> )> {};

        // template<typename T>
        // inline constexpr bool all_arithmetic_v = all_arithmetic<T>::value;
        /**
         * @brief Convenience variable template for @ref all_arithmetic.
         * @tparam Ts Parameter pack of types to check.
         */
        template<typename... Ts>
        inline constexpr bool all_arithmetic_v = all_arithmetic<Ts...>::value;

    }  // namespace types
}  // namespace NCPA

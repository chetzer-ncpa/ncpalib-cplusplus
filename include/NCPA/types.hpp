/**
 * Type traits library, to extend <type_traits>.
 *
 * This library defines some custom type_traits for specializing templates,
 * etc.
 */


#pragma once

#include <complex>
#include <ostream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace types {

        using std::void_t;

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
        template<typename T, typename = void>
        struct is_dereferenceable : std::false_type {};

        template<typename T>
        struct is_dereferenceable<T, void_t<decltype( *std::declval<T>() )>>
            : std::true_type {};

        template<typename T>
        inline constexpr bool is_dereferenceable_v
            = is_dereferenceable<T>::value;

        template<typename T>
        struct is_std_string : std::false_type {};

        template<typename CharT, typename Traits, typename Alloc>
        struct is_std_string<std::basic_string<CharT, Traits, Alloc>>
            : std::true_type {};

        template<typename T>
        inline constexpr bool is_std_string_v = is_std_string<T>::value;

        template<typename T>
        struct is_complex : std::false_type {};

        template<typename T>
        struct is_complex<std::complex<T>> : std::true_type {};

        template<typename T>
        inline constexpr bool is_complex_v = is_complex<T>::value;

        template<typename, typename = void>
        struct has_output_operator : std::false_type {};

        template<typename T>
        struct has_output_operator<
            T, std::void_t<decltype( std::declval<std::ostream&>()
                                     << std::declval<const T&>() )>>
            : std::true_type {};

        template<typename T>
        inline constexpr bool has_output_operator_v
            = has_output_operator<T>::value;

        template<typename T>
        struct is_numeric
            : std::bool_constant<std::is_arithmetic_v<T> || is_complex_v<T>> {
        };

        template<typename T>
        inline constexpr bool is_numeric_v = is_numeric<T>::value;

        template<typename, typename = void>
        struct is_iterable : std::false_type {};

        template<typename T>
        struct is_iterable<
            T, std::void_t<decltype( std::begin( std::declval<T>() ) ),
                           decltype( std::end( std::declval<T>() ) )>>
            : std::true_type {};

        template<typename T>
        inline constexpr bool is_iterable_v = is_iterable<T>::value;

        // template<typename T>
        // using iterable_value_t
        //     = std::decay_t<decltype( *std::begin( std::declval<T&>() ) )>;

        template<typename, typename, typename = void>
        struct is_iterable_of : std::false_type {};

        template<typename T, typename U>
        struct is_iterable_of<T, U, std::enable_if_t<is_iterable_v<T>>>
            : std::is_convertible<
                  std::decay_t<decltype( *std::begin( std::declval<T>() ) )>,
                  U> {};

        template<typename T, typename U>
        inline constexpr bool is_iterable_of_v = is_iterable_of<T, U>::value;

        template<typename>
        struct is_std_vector : std::false_type {};

        template<typename T, typename Alloc>
        struct is_std_vector<std::vector<T, Alloc>> : std::true_type {};

        template<typename T>
        inline constexpr bool is_std_vector_v = is_std_vector<T>::value;

        template<typename, typename = void>
        struct can_use_to_string : std::false_type {};

        template<typename T>
        struct can_use_to_string<
            T, std::void_t<decltype( to_string( std::declval<T>() ) )>>
            : std::true_type {};

        template<typename T>
        inline constexpr bool can_use_to_string_v
            = can_use_to_string<T>::value;

        template<typename, typename = void>
        struct can_use_std_to_string : std::false_type {};

        template<typename T>
        struct can_use_std_to_string<
            T, std::void_t<decltype( std::to_string( std::declval<T>() ) )>>
            : std::true_type {};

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

        template<typename, typename = void>
        struct has_to_string : std::false_type {};

        template<typename T>
        struct has_to_string<
            T, std::void_t<decltype( std::declval<T>().to_string() )>>
            : std::true_type {};

        template<typename T>
        inline constexpr bool has_to_string_v = has_to_string<T>::value;

        template<typename... Ts>
        struct all_arithmetic
            : std::bool_constant<(
                  ... && std::is_arithmetic_v<std::decay_t<Ts>> )> {};

        // template<typename T>
        // inline constexpr bool all_arithmetic_v = all_arithmetic<T>::value;
        template<typename... Ts>
        inline constexpr bool all_arithmetic_v = all_arithmetic<Ts...>::value;

    }  // namespace types
}  // namespace NCPA

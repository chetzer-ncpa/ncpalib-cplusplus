/**
 * @file NCPA/arrays/operators.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Element-wise arithmetic and stream insertion operators for `std::vector`.
 *
 * Provides global operator overloads (`+`, `-`, `*`, `/`, unary `-`, and `<<`)
 * enabling concise element-wise arithmetic and formatted stream output on
 * `std::vector<T>` instances.
 *
 * @code{.cpp}
 * #include "NCPA/arrays/operators.hpp"
 * #include <iostream>
 * #include <vector>
 *
 * std::vector<double> a = { 1.0, 2.0, 3.0 };
 * std::vector<double> b = { 4.0, 5.0, 6.0 };
 * auto c = ( a + b ) * 2.0;
 * std::cout << c << '\n'; // { 10, 14, 18 }
 * @endcode
 */
#pragma once

#include "NCPA/arrays/declarations.hpp"
#include "NCPA/arrays/functions.hpp"
#include "NCPA/constants.hpp"

#include <algorithm>
#include <functional>
#include <ostream>
#include <type_traits>
#include <vector>

/**
 * @brief Element-wise addition of two `std::vector` instances.
 * @tparam T Element value type.
 * @param a First addend vector.
 * @param b Second addend vector.
 * @return Vector containing the element-wise sum.
 */
template<typename T>
std::vector<T> operator+( const std::vector<T>& a, const std::vector<T>& b ) {
    return NCPA::arrays::add_vectors<std::vector<T>>( a, b );
}

/**
 * @brief Adds a scalar offset to every element of a `std::vector`.
 * @tparam T Element value type.
 * @param a Input vector.
 * @param b Scalar value to add to each element.
 * @return Vector with each element increased by `b`.
 */
template<typename T>
std::vector<T> operator+( const std::vector<T>& a, const T& b ) {
    return NCPA::arrays::offset_vector<std::vector<T>>( a, b );
}

/**
 * @brief Element-wise subtraction of two `std::vector` instances.
 * @tparam T Element value type.
 * @param a Minuend vector.
 * @param b Subtrahend vector.
 * @return Vector containing the element-wise difference `a - b`.
 */
template<typename T>
std::vector<T> operator-( const std::vector<T>& a, const std::vector<T>& b ) {
    return NCPA::arrays::subtract_vectors<std::vector<T>>( a, b );
}

/**
 * @brief Subtracts a scalar value from every element of a `std::vector`.
 * @tparam T Element value type.
 * @param a Input vector.
 * @param b Scalar value to subtract from each element.
 * @return Vector with each element decreased by `b`.
 */
template<typename T>
std::vector<T> operator-( const std::vector<T>& a, const T& b ) {
    return NCPA::arrays::offset_vector<std::vector<T>>( a, -b );
}

/**
 * @brief Element-wise multiplication (Hadamard product) of two `std::vector` instances.
 * @tparam T Element value type.
 * @param a First factor vector.
 * @param b Second factor vector.
 * @return Vector containing the element-wise product.
 */
template<typename T>
std::vector<T> operator*( const std::vector<T>& a, const std::vector<T>& b ) {
    return NCPA::arrays::multiply_vectors<std::vector<T>>( a, b );
}

/**
 * @brief Multiplies every element of a `std::vector` by a scalar factor.
 * @tparam T Element value type.
 * @param a Input vector.
 * @param b Scalar multiplier.
 * @return Scaled vector.
 */
template<typename T>
std::vector<T> operator*( const std::vector<T>& a, const T& b ) {
    return NCPA::arrays::scale_vector<std::vector<T>>( a, b );
}

/**
 * @brief Divides every element of a `std::vector` by a scalar divisor.
 * @tparam T Element value type.
 * @param a Input vector.
 * @param b Scalar divisor.
 * @return Vector with each element divided by `b`.
 */
template<typename T>
std::vector<T> operator/( const std::vector<T>& a, const T& b ) {
    if constexpr (std::is_integral_v<T>) {
        std::vector<T> out;
        out.reserve( a.size() );
        for (const auto& elem : a) {
            out.push_back( elem / b );
        }
        return out;
    } else {
        return NCPA::arrays::scale_vector<std::vector<T>>(
            a, NCPA::constants::one<T>() / b );
    }
}

/**
 * @brief Unary negation of every element in a `std::vector`.
 * @tparam T Element value type.
 * @param a Input vector.
 * @return Vector with every element negated.
 */
template<typename T>
std::vector<T> operator-( const std::vector<T>& a ) {
    std::vector<T> out( a.size() );
    std::transform( a.begin(), a.end(), out.begin(), std::negate<> {} );
    return out;
}

/**
 * @brief Stream insertion operator formatting a `std::vector` as `{ e0, e1, ... }`.
 * @tparam T Element value type (must support `operator<<`).
 * @param os Destination output stream.
 * @param v Vector to format.
 * @return Reference to `os`.
 */
template<typename T>
std::ostream& operator<<( std::ostream& os, const std::vector<T>& v ) {
    os << "{ ";
    for (auto it = v.cbegin(); it != v.cend(); ++it) {
        if (it != v.cbegin()) {
            os << ", ";
        }
        os << *it;
    }
    os << " }";
    return os;
}

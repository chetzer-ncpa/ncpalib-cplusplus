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
 * @brief Operator overload for vector-vector addition.
 */
template<typename T>
std::vector<T> operator+( const std::vector<T>& a, const std::vector<T>& b ) {
    return NCPA::arrays::add_vectors<std::vector<T>>( a, b );
}

/**
 * @brief Operator overload for vector-scalar addition.
 */
template<typename T>
std::vector<T> operator+( const std::vector<T>& a, const T& b ) {
    return NCPA::arrays::offset_vector<std::vector<T>>( a, b );
}

/**
 * @brief Operator overload for vector-vector subtraction.
 */
template<typename T>
std::vector<T> operator-( const std::vector<T>& a, const std::vector<T>& b ) {
    return NCPA::arrays::subtract_vectors<std::vector<T>>( a, b );
}

/**
 * @brief Operator overload for vector-scalar subtraction.
 */
template<typename T>
std::vector<T> operator-( const std::vector<T>& a, const T& b ) {
    return NCPA::arrays::offset_vector<std::vector<T>>( a, -b );
}

/**
 * @brief Operator overload for element-wise vector-vector multiplication.
 */
template<typename T>
std::vector<T> operator*( const std::vector<T>& a, const std::vector<T>& b ) {
    return NCPA::arrays::multiply_vectors<std::vector<T>>( a, b );
}

/**
 * @brief Operator overload for vector scaling.
 */
template<typename T>
std::vector<T> operator*( const std::vector<T>& a, const T& b ) {
    return NCPA::arrays::scale_vector<std::vector<T>>( a, b );
}

/**
 * @brief Operator overload for vector-scalar division.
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
 * @brief Operator overload for unary vector negation.
 */
template<typename T>
std::vector<T> operator-( const std::vector<T>& a ) {
    std::vector<T> out( a.size() );
    std::transform( a.begin(), a.end(), out.begin(), std::negate<> {} );
    return out;
}

/**
 * @brief Stream operator for std::vector.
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

/**
 * @file NCPA/arrays/functions.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Utility functions for raw C-style arrays and STL iterable containers.
 *
 * Provides dynamic 1-D/2-D/3-D raw array allocation and deallocation, circular
 * shifting, reversal, sort permutation generation and application, formatted
 * stream writing, element-wise vector/array arithmetic, type casting, and
 * indexed extraction helpers.
 *
 * @code{.cpp}
 * #include "NCPA/arrays/functions.hpp"
 * #include <vector>
 *
 * using namespace NCPA::arrays;
 *
 * std::vector<double> values = { 30.0, 10.0, 20.0 };
 * auto perm   = sort_permutation_increasing( values );
 * auto sorted = apply_permutation( values, perm ); // { 10.0, 20.0, 30.0 }
 * auto scaled = scale_vector( sorted, 2.0 );       // { 20.0, 40.0, 60.0 }
 * @endcode
 */
#pragma once

#include "NCPA/arrays/declarations.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <iterator>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

namespace NCPA {
    namespace arrays {
        /**
         * @brief Type trait variable evaluating to `true` when `T` is a pointer type.
         * @tparam T Element type to inspect.
         */
        template<typename T>
        inline constexpr bool is_pointer_element_v = std::is_pointer_v<T>;

        /**
         * @brief Returns a pointer to the underlying data of a std::vector.
         * @tparam T Element type.
         * @param in The input vector.
         * @return Pointer to the first element.
         */
        template<typename T>
        T *as_array( std::vector<T>& in ) {
            return in.data();
        }

        /**
         * @brief Returns a const pointer to the underlying data of a
         * std::vector.
         * @tparam T Element type.
         * @param in The input vector.
         * @return Const pointer to the first element.
         */
        template<typename T>
        const T *as_array( const std::vector<T>& in ) {
            return in.data();
        }

        /**
         * @brief Wraps a single value in a one-element `std::vector<T>`.
         * @tparam T Element type.
         * @param val Scalar value to wrap.
         * @return A `std::vector<T>` containing a single copy of `val`.
         */
        template<typename T>
        std::vector<T> vectorify( const T& val ) {
            return std::vector<T>( 1, val );
        }

        /**
         * @brief Dynamically allocates and returns a zero-initialized 1-D array.
         * @tparam T Element type.
         * @param n The size of the array.
         * @return A pointer to the newly-allocated array.
         */
        template<typename T>
        T *zeros( size_t n ) {
            return new T[ n ]();
        }

        /**
         * @brief Dynamically allocates and returns a zero-initialized
         * two-dimensional array.
         * @tparam T Element type.
         * @param nr The first dimension of the array.
         * @param nc The second dimension of the array.
         * @return A pointer to the newly-allocated array.
         */
        template<typename T>
        T **zeros( size_t nr, size_t nc ) {
            T **v = new T *[ nr ];
            for (size_t i = 0; i < nr; ++i) {
                v[ i ] = new T[ nc ]();
            }
            return v;
        }

        /**
         * @brief Dynamically allocates and returns a zero-initialized
         * three-dimensional array.
         * @tparam T Element type.
         * @param nr The first dimension of the array.
         * @param nc The second dimension of the array.
         * @param nd The third dimension of the array.
         * @return A pointer to the newly-allocated array.
         */
        template<typename T>
        T ***zeros( size_t nr, size_t nc, size_t nd ) {
            T ***v = new T **[ nr ];
            for (size_t i = 0; i < nr; ++i) {
                v[ i ] = new T *[ nc ];
                for (size_t j = 0; j < nc; ++j) {
                    v[ i ][ j ] = new T[ nd ]();
                }
            }
            return v;
        }

        /**
         * @brief Frees a dynamically allocated 1-D array and sets its pointer to `nullptr`.
         *
         * If `T` is a pointer type, each element pointer is also deleted before
         * deleting the array buffer.
         *
         * @tparam T Element type.
         * @param v Reference to the array pointer to free.
         * @param nr The dimension of the array.
         */
        template<typename T>
        void free_array( T *& v, size_t nr ) {
            if (v == nullptr) {
                return;
            }
            if constexpr (std::is_pointer_v<T>) {
                for (size_t i = 0; i < nr; ++i) {
                    delete v[ i ];
                }
            } else {
                (void)nr;
            }

            delete[] v;
            v = nullptr;
        }

        /**
         * @brief Frees a dynamically allocated 2-D array and sets its pointer to `nullptr`.
         *
         * If `T` is a pointer type, each leaf pointer is deleted before
         * freeing the rows and outer pointer array.
         *
         * @tparam T Element type.
         * @param v Reference to the 2-D array pointer to free.
         * @param nr The first dimension of the array.
         * @param nc The second dimension of the array.
         */
        template<typename T>
        void free_array( T **& v, size_t nr, size_t nc ) {
            if (v == nullptr) {
                return;
            }
            for (size_t i = 0; i < nr; ++i) {
                if (v[ i ] == nullptr) {
                    continue;
                }
                if constexpr (std::is_pointer_v<T>) {
                    for (size_t j = 0; j < nc; ++j) {
                        delete v[ i ][ j ];
                    }
                } else {
                    (void)nc;
                }

                delete[] v[ i ];
            }

            delete[] v;
            v = nullptr;
        }

        /**
         * @brief Frees a dynamically-allocated three-dimensional array and its contents.
         *
         * Sets `data` to `nullptr` upon completion. If `T` is a pointer type,
         * each leaf pointer is deleted as well.
         *
         * @tparam T Element type.
         * @param data Reference to the 3-D array pointer to free.
         * @param nd1 The first dimension of the array.
         * @param nd2 The second dimension of the array.
         * @param nd3 The third dimension of the array.
         */
        template<typename T>
        void free_array( T ***& data, size_t nd1, size_t nd2, size_t nd3 ) {
            if (data == nullptr) {
                return;
            }
            for (size_t i = 0; i < nd1; ++i) {
                if (data[ i ] == nullptr) {
                    continue;
                }

                for (size_t j = 0; j < nd2; ++j) {
                    if (data[ i ][ j ] == nullptr) {
                        continue;
                    }
                    if constexpr (std::is_pointer_v<T>) {
                        for (size_t k = 0; k < nd3; ++k) {
                            delete data[ i ][ j ][ k ];
                        }
                    } else {
                        (void)nd3;
                    }

                    delete[] data[ i ][ j ];
                }

                delete[] data[ i ];
            }

            delete[] data;
            data = nullptr;
        }

        /**
         * @brief Circularly shifts array elements by `K` positions.
         *
         * If `K` is positive, values of `X` are shifted cyclically from the
         * beginning toward the end (left rotation). If `K` is negative, they
         * are shifted from the end toward the beginning (right rotation). If
         * `out` is `nullptr`, a new array of length `N` is allocated.
         *
         * @tparam T Element type.
         * @param X The array whose elements are to be shifted.
         * @param N The size of the array.
         * @param K The number of positions to shift.
         * @param out The shifted array output; may alias `X` for in-place shifting.
         */
        template<typename T>
        void circshift( T *X, size_t N, int K, T *& out ) {
            if (N == 0) {
                return;
            }
            if (out == nullptr) {
                out = zeros<T>( N );
            }
            const std::ptrdiff_t n = static_cast<std::ptrdiff_t>( N );
            std::ptrdiff_t shift   = static_cast<std::ptrdiff_t>( K ) % n;
            if (shift < 0) {
                shift += n;
            }
            if (out == X) {
                std::rotate( X, X + shift, X + N );
            } else {
                std::rotate_copy( X, X + shift, X + N, out );
            }
        }

        /**
         * @brief Sets each element of a 1-D array to a constant value.
         * @tparam T Element type.
         * @param v The array to fill.
         * @param nr The dimension of the array.
         * @param val The value to set each element to.
         */
        template<typename T>
        void fill( T *v, size_t nr, const T& val ) {
            std::fill( v, v + nr, val );
        }

        /**
         * @brief Sets each element of a 2-D array to a constant value.
         * @tparam T Element type.
         * @param v The array to fill.
         * @param nr The first dimension of the array.
         * @param nc The second dimension of the array.
         * @param val The value to set each element to.
         */
        template<typename T>
        void fill( T **v, size_t nr, size_t nc, const T& val ) {
            for (size_t i = 0; i < nr; ++i) {
                fill( v[ i ], nc, val );
            }
        }

        /**
         * @brief Sets each element of a three-dimensional array to a constant
         * value.
         * @tparam T Element type.
         * @param v The array to fill.
         * @param nr The first dimension of the array.
         * @param nc The second dimension of the array.
         * @param nz The third dimension of the array.
         * @param val The value to set each element to.
         */
        template<typename T>
        void fill( T ***v, size_t nr, size_t nc, size_t nz, const T& val ) {
            for (size_t i = 0; i < nr; ++i) {
                fill( v[ i ], nc, nz, val );
            }
        }

        /**
         * @brief Copies one 1-D array to another, or frees `to` if `from` is `nullptr`.
         * @tparam T Element type.
         * @param from The array to copy.
         * @param n The number of values to copy.
         * @param to The array to copy into.
         */
        template<typename T>
        void copy( const T *from, size_t n, T *& to ) {
            if (from != nullptr) {
                std::copy( from, from + n, to );
            } else if (to != nullptr) {
                free_array( to, n );
            }
        }

        /**
         * @brief Copies one 2-D array to another, or frees `to` if `from` is `nullptr`.
         * @tparam T Element type.
         * @param from The source array.
         * @param n1 The first dimension.
         * @param n2 The second dimension.
         * @param to The destination array.
         */
        template<typename T>
        void copy( const T **from, size_t n1, size_t n2, T **& to ) {
            if (from != nullptr) {
                for (size_t i = 0; i < n1; ++i) {
                    copy( from[ i ], n2, to[ i ] );
                }
            } else if (to != nullptr) {
                free_array( to, n1, n2 );
            }
        }

        /**
         * @brief Copies one 3-D array to another, or frees `to` if `from` is `nullptr`.
         * @tparam T Element type.
         * @param from The source array.
         * @param n1 The first dimension.
         * @param n2 The second dimension.
         * @param n3 The third dimension.
         * @param to The destination array.
         */
        template<typename T>
        void copy( const T ***from, size_t n1, size_t n2, size_t n3,
                   T ***& to ) {
            if (from != nullptr) {
                for (size_t i = 0; i < n1; ++i) {
                    copy( from[ i ], n2, n3, to[ i ] );
                }
            } else if (to != nullptr) {
                free_array( to, n1, n2, n3 );
            }
        }

        /**
         * Dynamically allocates a new array and sets the elements to
         * (a, a+1, a+2, ..., a+n-1).
         * @brief Returns a new array of index values.
         * @param n The size of the array.
         * @param a The offset from zero to use for each value. Defaults to 0.
         * @return A vector containing the index values.
         */
        template<typename T>
        [[deprecated( "Use std::iota" )]]
        std::vector<T> index_vector( size_t n, T a = 0 ) {
            std::vector<T> inds( n );
            std::iota( inds.begin(), inds.end(), a );
            return inds;
        }

        /**
         * @brief Reverses the order of the first `N` elements of an array.
         *
         * Allocates a new array if `out` is `nullptr`.
         *
         * @tparam T Element type.
         * @param in The input array.
         * @param N The number of elements of the array to reverse.
         * @param out Holds the output array; may alias `in` for in-place reversal.
         */
        template<typename T>
        void reverse( T *in, size_t N, T *& out ) {
            if (N == 0) {
                return;
            }
            if (out == nullptr) {
                out = zeros<T>( N );
            }
            if (out == in) {
                std::reverse( in, in + N );
            } else {
                std::reverse_copy( in, in + N, out );
            }
        }

        /**
         * @brief Generates a sort permutation for a vector.
         * @tparam T Element type.
         * @tparam Compare Comparison functor type.
         * @param vec The vector to analyze.
         * @param compare Strict weak ordering comparator.
         * @return Vector of indices representing the sorted order.
         */
        template<typename T, typename Compare>
        std::vector<std::size_t> sort_permutation( const std::vector<T>& vec,
                                                   Compare compare ) {
            std::vector<std::size_t> p( vec.size() );
            std::iota( p.begin(), p.end(), 0 );
            std::sort( p.begin(), p.end(),
                       [ & ]( std::size_t i, std::size_t j ) {
                           return compare( vec[ i ], vec[ j ] );
                       } );
            return p;
        }

        /**
         * @brief Generates a sort permutation based on two vectors (primary
         * and secondary keys).
         * @tparam T Element type.
         * @tparam Compare Comparison functor type.
         * @param vec1 Primary key vector.
         * @param vec2 Secondary key vector.
         * @param compare Strict weak ordering comparator.
         * @return Vector of indices representing the sorted order.
         * @throws std::invalid_argument If `vec1.size() != vec2.size()`.
         */
        template<typename T, typename Compare>
        std::vector<std::size_t> sort_permutation( const std::vector<T>& vec1,
                                                   const std::vector<T>& vec2,
                                                   Compare compare ) {
            if (vec1.size() != vec2.size()) {
                throw std::invalid_argument(
                    "Vectors must be the same size!" );
            }
            std::vector<std::size_t> p( vec1.size() );
            std::iota( p.begin(), p.end(), 0 );
            std::sort( p.begin(), p.end(),
                       [ & ]( std::size_t i, std::size_t j ) {
                           return compare( vec1[ i ], vec1[ j ] )
                               || ( vec1[ i ] == vec1[ j ]
                                    && compare( vec2[ i ], vec2[ j ] ) );
                       } );
            return p;
        }

        /**
         * @brief Returns permutation indices for ascending (increasing) sort.
         * @tparam T Element type supporting `operator<`.
         * @param vec Input vector.
         * @return Permutation index vector.
         */
        template<typename T>
        std::vector<std::size_t> sort_permutation_increasing(
            const std::vector<T>& vec ) {
            return sort_permutation<T>(
                vec, []( T const& a, T const& b ) { return a < b; } );
        }

        /**
         * @brief Returns permutation indices for ascending sort on primary and secondary key vectors.
         * @tparam T Element type supporting `operator<` and `operator==`.
         * @param vec1 Primary key vector.
         * @param vec2 Secondary key vector.
         * @return Permutation index vector.
         * @throws std::invalid_argument If `vec1.size() != vec2.size()`.
         */
        template<typename T>
        std::vector<std::size_t> sort_permutation_increasing(
            const std::vector<T>& vec1, const std::vector<T>& vec2 ) {
            return sort_permutation<T>(
                vec1, vec2, []( T const& a, T const& b ) { return a < b; } );
        }

        /**
         * @brief Returns permutation indices for descending (decreasing) sort.
         * @tparam T Element type supporting `operator>`.
         * @param vec Input vector.
         * @return Permutation index vector.
         */
        template<typename T>
        std::vector<std::size_t> sort_permutation_decreasing(
            const std::vector<T>& vec ) {
            return sort_permutation<T>(
                vec, []( T const& a, T const& b ) { return a > b; } );
        }

        /**
         * @brief Returns permutation indices for descending sort on primary and secondary key vectors.
         * @tparam T Element type supporting `operator>` and `operator==`.
         * @param vec1 Primary key vector.
         * @param vec2 Secondary key vector.
         * @return Permutation index vector.
         * @throws std::invalid_argument If `vec1.size() != vec2.size()`.
         */
        template<typename T>
        std::vector<std::size_t> sort_permutation_decreasing(
            const std::vector<T>& vec1, const std::vector<T>& vec2 ) {
            return sort_permutation<T>(
                vec1, vec2, []( T const& a, T const& b ) { return a > b; } );
        }

        /**
         * @brief Applies a permutation to a vector, returning a newly ordered vector.
         * @tparam T Element type.
         * @param vec Source vector.
         * @param p Permutation index vector.
         * @return The permuted vector where element `k` equals `vec[p[k]]`.
         * @throws std::invalid_argument If `p.size() != vec.size()`.
         * @throws std::out_of_range If any index in `p` is out of bounds for `vec`.
         */
        template<typename T>
        std::vector<T> apply_permutation( const std::vector<T>& vec,
                                          const std::vector<std::size_t>& p ) {
            if (p.size() != vec.size()) {
                throw std::invalid_argument(
                    "Permutation size must match vector size!" );
            }
            std::vector<T> sorted_vec( vec.size() );
            std::transform( p.begin(), p.end(), sorted_vec.begin(),
                            [ & ]( std::size_t i ) { return vec.at( i ); } );
            return sorted_vec;
        }

        /**
         * @brief Applies a permutation to a vector in-place.
         * @tparam T Element type.
         * @param vec Vector to permute in-place.
         * @param p Permutation index vector.
         * @throws std::invalid_argument If `p.size() != vec.size()`.
         */
        template<typename T>
        void apply_permutation_in_place( std::vector<T>& vec,
                                         const std::vector<std::size_t>& p ) {
            if (p.size() != vec.size()) {
                throw std::invalid_argument(
                    "Permutation size must match vector size!" );
            }
            std::vector<bool> done( vec.size(), false );
            for (std::size_t i = 0; i < vec.size(); ++i) {
                if (done[ i ]) {
                    continue;
                }
                done[ i ]          = true;
                std::size_t prev_j = i;
                std::size_t j      = p[ i ];
                while (i != j) {
                    std::swap( vec[ prev_j ], vec[ j ] );
                    done[ j ] = true;
                    prev_j    = j;
                    j         = p[ j ];
                }
            }
        }

        /**
         * @brief Writes vector elements to an output stream separated by `separator`.
         * @tparam T Element type supporting stream insertion.
         * @param os The output stream.
         * @param basevec The vector to write.
         * @param separator String placed between consecutive elements.
         */
        template<typename T>
        void write( std::ostream& os, const std::vector<T>& basevec,
                    std::string_view separator = ", " ) {
            for (size_t i = 0; i < basevec.size(); ++i) {
                if (i > 0) {
                    os << separator;
                }
                os << basevec[ i ];
            }
        }

        /**
         * @brief Writes a base vector and associated dependent vectors as delimited columns, one row per line.
         * @tparam T Element type of `basevec`.
         * @tparam U Element type of each vector in `items`.
         * @param os Output stream.
         * @param basevec Primary (first column) vector.
         * @param items Collection of dependent column vectors (each at least `basevec.size()` elements).
         * @param separator Column delimiter string.
         */
        template<typename T, typename U>
        void write( std::ostream& os, const std::vector<T>& basevec,
                    const std::vector<std::vector<U>>& items,
                    std::string_view separator = " " ) {
            for (size_t i = 0; i < basevec.size(); ++i) {
                os << basevec[ i ];
                for (size_t j = 0; j < items.size(); ++j) {
                    os << separator << items[ j ][ i ];
                }
                os << '\n';
            }
        }

        /**
         * @brief Writes two vectors as coordinate rows (splitting real and imaginary parts for complex `U`).
         * @tparam T Element type of `basevec`.
         * @tparam U Arithmetic or complex element type of `depvec`.
         * @param os Output stream.
         * @param basevec Independent (X-axis) vector.
         * @param depvec Dependent (Y-axis) vector.
         * @param separator Column delimiter string.
         */
        template<typename T, typename U,
                 typename = std::enable_if_t<std::is_arithmetic_v<U>
                                             || NCPA::types::is_complex_v<U>>>
        void write( std::ostream& os, const std::vector<T>& basevec,
                    const std::vector<U>& depvec,
                    std::string_view separator = " " ) {
            if constexpr (NCPA::types::is_complex_v<U>) {
                for (size_t i = 0; i < basevec.size(); ++i) {
                    os << basevec[ i ] << separator << depvec[ i ].real()
                       << separator << depvec[ i ].imag() << '\n';
                }
            } else {
                for (size_t i = 0; i < basevec.size(); ++i) {
                    os << basevec[ i ] << separator << depvec[ i ] << '\n';
                }
            }
        }

        /**
         * @brief Performs element-wise addition of two iterable containers.
         *
         * If the containers have different lengths, trailing elements from the
         * longer container are preserved unchanged.
         *
         * @tparam T Iterable container type.
         * @param v1 The first container to add.
         * @param v2 The second container to add.
         * @return Container holding the element-wise sum.
         */
        template<typename T,
                 typename = std::enable_if_t<NCPA::types::is_iterable_v<T>>>
        T add_vectors( const T& v1, const T& v2 ) {
            size_t N = std::min<size_t>( v1.size(), v2.size() );
            T v3     = v1.size() >= v2.size() ? v1 : v2;
            std::transform( v1.cbegin(), std::next( v1.cbegin(), N ),
                            v2.cbegin(), v3.begin(),
                            std::plus<typename T::value_type> {} );
            return v3;
        }

        /**
         * @brief Performs element-wise raw array addition.
         *
         * Allocates `v12` if it is `nullptr`.
         *
         * @tparam T Element type.
         * @param N The number of points in the array.
         * @param v1 The first array to add.
         * @param v2 The second array to add.
         * @param v12 Output array holding the sum; may alias either input.
         */
        template<typename T>
        void add_arrays( size_t N, const T *v1, const T *v2, T *& v12 ) {
            if (v12 == nullptr) {
                v12 = zeros<T>( N );
            }
            for (size_t i = 0; i < N; ++i) {
                v12[ i ] = v1[ i ] + v2[ i ];
            }
        }

        /**
         * @brief Performs element-wise division of two iterable containers.
         *
         * If the containers differ in length, elements beyond the length of
         * the shorter container are default-initialized to zero.
         *
         * @tparam T Iterable container type.
         * @param v1 Dividend container.
         * @param v2 Divisor container.
         * @return Container holding the element-wise quotient.
         */
        template<typename T,
                 typename = std::enable_if_t<NCPA::types::is_iterable_v<T>>>
        T divide_vectors( const T& v1, const T& v2 ) {
            using val_t = typename T::value_type;
            size_t N    = std::min<size_t>( v1.size(), v2.size() );
            T v3( std::max<size_t>( v1.size(), v2.size() ), val_t {} );
            std::transform( v1.cbegin(), std::next( v1.cbegin(), N ),
                            v2.cbegin(), v3.begin(), std::divides<val_t> {} );
            return v3;
        }

        /**
         * @brief Performs element-wise raw array division.
         *
         * Allocates `v12` if it is `nullptr`.
         *
         * @tparam T Element type.
         * @param N The number of points in the array.
         * @param v1 The dividend array.
         * @param v2 The divisor array.
         * @param v12 Output array holding the quotient; may alias an input.
         */
        template<typename T>
        void divide_arrays( size_t N, const T *v1, const T *v2, T *& v12 ) {
            if (v12 == nullptr) {
                v12 = zeros<T>( N );
            }
            for (size_t i = 0; i < N; ++i) {
                v12[ i ] = v1[ i ] / v2[ i ];
            }
        }

        /**
         * @brief Performs element-wise multiplication of two iterable containers.
         *
         * If the containers differ in length, elements beyond the shorter
         * length are default-initialized to zero.
         *
         * @tparam T Iterable container type.
         * @param v1 First factor container.
         * @param v2 Second factor container.
         * @return Container holding the element-wise product.
         */
        template<typename T,
                 typename = std::enable_if_t<NCPA::types::is_iterable_v<T>>>
        T multiply_vectors( const T& v1, const T& v2 ) {
            using val_t = typename T::value_type;
            size_t N    = std::min<size_t>( v1.size(), v2.size() );
            T v3( std::max<size_t>( v1.size(), v2.size() ), val_t {} );
            std::transform( v1.cbegin(), std::next( v1.cbegin(), N ),
                            v2.cbegin(), v3.begin(),
                            std::multiplies<val_t> {} );
            return v3;
        }

        /**
         * @brief Performs element-wise raw array multiplication.
         *
         * Allocates `v12` if it is `nullptr`.
         *
         * @tparam T Element type.
         * @param N The number of points in the array.
         * @param v1 The first array to multiply.
         * @param v2 The second array to multiply.
         * @param v12 Output array holding the product.
         */
        template<typename T>
        void multiply_arrays( size_t N, const T *v1, const T *v2, T *& v12 ) {
            if (v12 == nullptr) {
                v12 = zeros<T>( N );
            }
            for (size_t i = 0; i < N; ++i) {
                v12[ i ] = v1[ i ] * v2[ i ];
            }
        }

        /**
         * @brief Scales a raw array by a constant factor into an output array.
         *
         * Allocates `out` if it is `nullptr`.
         *
         * @tparam T Scalar factor type (convertible to `U`).
         * @tparam U Array element type.
         * @param N The number of points in the array.
         * @param in The array to scale.
         * @param factor The factor to scale by.
         * @param out The output scaled array.
         */
        template<typename T, typename U>
        void scale_array( size_t N, const U *in, T factor, U *& out ) {
            if (out == nullptr) {
                out = zeros<U>( N );
            }
            const U cast_factor = static_cast<U>( factor );
            for (size_t i = 0; i < N; ++i) {
                out[ i ] = in[ i ] * cast_factor;
            }
        }

        /**
         * @brief Returns a copy of an iterable container scaled by a constant factor.
         * @tparam T Iterable container type.
         * @tparam U Scalar multiplier type convertible to `T::value_type`.
         * @param v1 The container to scale.
         * @param scalar The scalar multiplier.
         * @return The scaled container.
         */
        template<typename T, typename U,
                 typename = std::enable_if_t<
                     NCPA::types::is_iterable_v<T>
                     && ( NCPA::types::is_iterable_of_v<T, U>
                          || std::is_convertible_v<U,
                                                   typename T::value_type> )>>
        T scale_vector( const T& v1, U scalar ) {
            if (scalar == NCPA::constants::one<U>()) {
                return v1;
            }
            using val_t        = typename T::value_type;
            const val_t factor = static_cast<val_t>( scalar );
            T v3               = v1;
            std::transform( v3.begin(), v3.end(), v3.begin(),
                            [ factor ]( const val_t& num ) {
                                return num * factor;
                            } );
            return v3;
        }

        /**
         * @brief Scales a raw array of values in-place by a constant value.
         * @tparam T Scalar factor type (convertible to `U`).
         * @tparam U Array element type.
         * @param N The number of points in the array.
         * @param in The array to scale in-place.
         * @param factor The factor to scale by.
         */
        template<typename T, typename U>
        void scale_array( size_t N, U *in, T factor ) {
            if (factor != NCPA::constants::one<T>()) {
                const U cast_factor = static_cast<U>( factor );
                for (size_t i = 0; i < N; ++i) {
                    in[ i ] *= cast_factor;
                }
            }
        }

        /**
         * @brief Returns a copy of an iterable container with a constant scalar added to each element.
         * @tparam T Iterable container type.
         * @tparam U Scalar offset type convertible to `T::value_type`.
         * @param v1 The input container.
         * @param scalar The scalar value to add.
         * @return The offset container.
         */
        template<typename T, typename U,
                 typename = std::enable_if_t<
                     NCPA::types::is_iterable_v<T>
                     && ( NCPA::types::is_iterable_of_v<T, U>
                          || std::is_convertible_v<U,
                                                   typename T::value_type> )>>
        T offset_vector( const T& v1, U scalar ) {
            if (NCPA::constants::is_zero<U>( scalar )) {
                return v1;
            }
            using val_t        = typename T::value_type;
            const val_t offset = static_cast<val_t>( scalar );
            T v3               = v1;
            for (auto& elem : v3) {
                elem += offset;
            }
            return v3;
        }

        /**
         * @brief Offsets a raw array of values in-place by adding a constant value.
         * @tparam T Scalar offset type (convertible to `U`).
         * @tparam U Array element type.
         * @param N The number of points in the array.
         * @param in The array to offset in-place.
         * @param factor The amount to add to each element.
         */
        template<typename T, typename U>
        void offset_array( size_t N, U *in, T factor ) {
            if (!NCPA::constants::is_zero<T>( factor )) {
                const U cast_factor = static_cast<U>( factor );
                for (size_t i = 0; i < N; ++i) {
                    in[ i ] += cast_factor;
                }
            }
        }

        /**
         * @brief Performs element-wise subtraction (`v1 - v2`) of two iterable containers.
         *
         * Trailing elements beyond the shorter length are copied from `v1`
         * (if `v1` is longer) or negated from `v2` (if `v2` is longer).
         *
         * @tparam T Iterable container type.
         * @param v1 Minuend container.
         * @param v2 Subtrahend container.
         * @return Resulting difference container.
         */
        template<typename T,
                 typename = std::enable_if_t<NCPA::types::is_iterable_v<T>>>
        T subtract_vectors( const T& v1, const T& v2 ) {
            using val_t    = typename T::value_type;
            const size_t n = std::min<size_t>( v1.size(), v2.size() );
            T v3( std::max<size_t>( v1.size(), v2.size() ) );
            std::transform( v1.cbegin(), std::next( v1.cbegin(), n ),
                            v2.cbegin(), v3.begin(), std::minus<val_t> {} );
            if (v1.size() > n) {
                std::copy( std::next( v1.cbegin(), n ), v1.cend(),
                           std::next( v3.begin(), n ) );
            } else if (v2.size() > n) {
                std::transform( std::next( v2.cbegin(), n ), v2.cend(),
                                std::next( v3.begin(), n ),
                                std::negate<val_t> {} );
            }
            return v3;
        }

        /**
         * @brief Subtracts one raw array from another element-wise (`v1 - v2`).
         *
         * Allocates `v12` if it is `nullptr`.
         *
         * @tparam T Element type.
         * @param N The number of points in the array.
         * @param v1 The array to subtract from.
         * @param v2 The array to subtract.
         * @param v12 Output array holding the difference.
         */
        template<typename T>
        void subtract_arrays( size_t N, const T *v1, const T *v2, T *& v12 ) {
            if (v12 == nullptr) {
                v12 = zeros<T>( N );
            }
            for (size_t i = 0; i < N; ++i) {
                v12[ i ] = v1[ i ] - v2[ i ];
            }
        }

        /**
         * @brief Casts elements of a vector from one type to another using `static_cast`.
         * @tparam TOTYPE Target element type.
         * @tparam FROMTYPE Source element type.
         * @param vec Input vector.
         * @return New vector with cast elements.
         */
        template<typename TOTYPE, typename FROMTYPE>
        std::vector<TOTYPE> cast_vector( const std::vector<FROMTYPE>& vec ) {
            std::vector<TOTYPE> newvec( vec.size() );
            for (size_t i = 0; i < vec.size(); ++i) {
                newvec[ i ] = static_cast<TOTYPE>( vec.at( i ) );
            }
            return newvec;
        }

        /**
         * @brief Extracts elements from `source` at the positions listed in `indices`.
         * @tparam ELEMENTTYPE Element type of `source`.
         * @tparam INDEXTYPE Index type in `indices` (defaults to `size_t`).
         * @param source Source vector to index into.
         * @param indices Vector of element positions to extract.
         * @return New vector containing `source[indices[i]]` for each `i`.
         * @throws std::out_of_range If any index in `indices` is out of bounds for `source`.
         */
        template<typename ELEMENTTYPE, typename INDEXTYPE = size_t>
        std::vector<ELEMENTTYPE> extract_indices(
            const std::vector<ELEMENTTYPE>& source,
            const std::vector<INDEXTYPE>& indices ) {
            std::vector<ELEMENTTYPE> result( indices.size() );
            for (size_t i = 0; i < indices.size(); ++i) {
                result[ i ] = source.at( indices.at( i ) );
            }
            return result;
        }

        /**
         * @brief Creates a `std::vector` of length `n` filled with copies of `val`.
         * @tparam ELEMENTTYPE Element value type.
         * @param val Value to repeat.
         * @param n Number of elements in the returned vector (defaults to `1`).
         * @return `std::vector<ELEMENTTYPE>` containing `n` copies of `val`.
         */
        template<typename ELEMENTTYPE>
        std::vector<ELEMENTTYPE> vectorize( const ELEMENTTYPE& val,
                                            size_t n = 1 ) {
            return std::vector<ELEMENTTYPE>( n, val );
        }
    }  // namespace arrays
}  // namespace NCPA

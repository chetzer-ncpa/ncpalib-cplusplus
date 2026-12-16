/**
 * @file NCPA/arrays/SmartArray.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Compile-time-rank multidimensional array container (`SmartArray`) and slice view (`SmartArrayView`).
 *
 * Defines `NCPA::arrays::SmartArray<N, T>` for owning contiguous row-major
 * `N`-dimensional storage with shared reference-counted memory, and
 * `NCPA::arrays::SmartArrayView<N, T>` for zero-copy strided slices that remain
 * valid even if the originating `SmartArray` is resized or destroyed.
 *
 * @code{.cpp}
 * #include "NCPA/arrays/SmartArray.hpp"
 *
 * NCPA::arrays::SmartArray<3, double> cube( 2, 3, 4 );
 * cube.fill( 0.0 );
 * cube( 1, 2, 3 ) = 42.0;
 * auto plane = cube.slice( 0, 1 ); // SmartArrayView<2, double> of shape {3, 4}
 * double val = plane( 2, 3 );      // 42.0
 * @endcode
 */
#pragma once

#include "NCPA/arrays/declarations.hpp"
#include "NCPA/arrays/details.hpp"
#include "NCPA/arrays/exceptions.hpp"
#include "NCPA/arrays/SmartViewIterator.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <initializer_list>
#include <iterator>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace arrays {
        /**
         * @brief Fixed-rank `N`-dimensional owning array container with contiguous row-major storage.
         *
         * Backed by a shared storage buffer so that `SmartArrayView` slices stay
         * safely alive even if the parent `SmartArray` is resized or destroyed.
         *
         * @tparam N Compile-time rank (number of dimensions).
         * @tparam T Element value type.
         */
        template<size_t N, typename T>
        class SmartArray {
            public:
                /** @brief Unsigned integer type used for sizes and indices. */
                using size_type        = std::size_t;
                /** @brief Signed integer type used for iterator differences. */
                using difference_type  = std::ptrdiff_t;
                /** @brief Mutable element reference type. */
                using reference        = T&;
                /** @brief Const element reference type. */
                using const_reference  = const T&;
                /** @brief Mutable element pointer type. */
                using pointer          = T *;
                /** @brief Const element pointer type. */
                using const_pointer    = const T *;
                /** @brief Fixed-size array type representing the `N`-dimensional shape. */
                using shape_type       = std::array<size_t, N>;
                /** @brief Mutable random-access iterator over flattened row-major elements. */
                using iterator         = typename std::vector<T>::iterator;
                /** @brief Const random-access iterator over flattened row-major elements. */
                using const_iterator   = typename std::vector<T>::const_iterator;
                /** @brief Mutable reverse iterator over flattened row-major elements. */
                using reverse_iterator = typename std::vector<T>::reverse_iterator;
                /** @brief Const reverse iterator over flattened row-major elements. */
                using const_reverse_iterator
                    = typename std::vector<T>::const_reverse_iterator;
                /** @brief Element value type. */
                using value_type = T;

                /**
                 * @brief Default-constructs an empty `SmartArray` with zero extents along all `N` dimensions.
                 */
                SmartArray() :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {}

                /**
                 * @brief Constructs a `SmartArray` with the specified `N` integral dimension extents.
                 * @tparam Dims Integral dimension parameter pack (must have length `N`).
                 * @param dims Extent along each dimension.
                 */
                template<typename... Dims,
                         typename = std::enable_if_t<
                             ( sizeof...( Dims ) > 0 )
                             && ( std::is_integral_v<Dims> && ... )>>
                explicit SmartArray( Dims... dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims... );
                }

                /**
                 * @brief Constructs a `SmartArray` with dimensions given by a `std::vector<size_t>`.
                 * @param dims Vector of `N` dimension extents (or empty for a zero-sized array).
                 * @throws InvalidRank If `dims.size()` is neither `0` nor `N`.
                 */
                explicit SmartArray( const std::vector<size_t>& dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims );
                }

                /**
                 * @brief Constructs a `SmartArray` with dimensions given by a `std::array<size_t, N>`.
                 * @param dims Fixed-size array of dimension extents.
                 */
                explicit SmartArray( const std::array<size_t, N>& dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims );
                }

                /**
                 * @brief Constructs a `SmartArray` with dimensions given by a braced initializer list.
                 * @param dims Initializer list of `N` dimension extents (or empty).
                 * @throws InvalidRank If `dims.size()` is neither `0` nor `N`.
                 */
                SmartArray( std::initializer_list<size_t> dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims );
                }

                /**
                 * @brief Deep-copy constructor from another `SmartArray<N, T>`.
                 * @param other Source array to copy.
                 */
                SmartArray( const SmartArray<N, T>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                /**
                 * @brief Deep-copy constructor from a `SmartArrayView<N, U>` (mutable or const).
                 * @tparam U View element type (`T` or `const T`).
                 * @param other Source view to materialize into an owning array.
                 */
                template<typename U,
                         typename = std::enable_if_t<
                             std::is_same_v<std::remove_const_t<U>, T>>>
                SmartArray( const SmartArrayView<N, U>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                /**
                 * @brief Deep-copy constructor from a rank-`N` `SmartVector<T>`.
                 * @param other Source dynamic-rank vector.
                 * @throws InvalidRank If `other.rank() != N`.
                 */
                SmartArray( const SmartVector<T>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                /**
                 * @brief Deep-copy constructor from a rank-`N` `SmartVectorView<U>` (mutable or const).
                 * @tparam U View element type (`T` or `const T`).
                 * @param other Source dynamic-rank view.
                 * @throws InvalidRank If `other.rank() != N`.
                 */
                template<typename U,
                         typename = std::enable_if_t<
                             std::is_same_v<std::remove_const_t<U>, T>>>
                SmartArray( const SmartVectorView<U>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                /**
                 * @brief Default move constructor.
                 * @param other Source array to move from.
                 */
                SmartArray( SmartArray<N, T>&& other ) noexcept = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Source array passed by value.
                 * @return Reference to `*this`.
                 */
                SmartArray<N, T>& operator=( SmartArray<N, T> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Assigns elements from a flat `std::vector<T>` in row-major order.
                 *
                 * If `*this` is empty and has rank `1`, it is resized to match
                 * `other.size()`. Otherwise `other.size()` must equal `this->size()`.
                 *
                 * @param other Source flat vector of elements.
                 * @return Reference to `*this`.
                 * @throws ShapesDoNotMatch If `other.size()` is incompatible with this array's shape.
                 */
                SmartArray<N, T>& operator=( const std::vector<T>& other ) {
                    if (other.size() == this->size()) {
                        details::iterate_into( other.begin(), other.end(),
                                               this->begin() );
                    } else if (this->empty() && this->rank() == 1) {
                        this->resize( other.size() );
                        details::iterate_into( other.begin(), other.end(),
                                               this->begin() );
                    } else {
                        throw ShapesDoNotMatch(
                            "Dimensions of input vector not compatible with "
                            "SmartArray" );
                    }
                    return *this;
                }

                /**
                 * @brief Copies elements from the iterator range `[it1, it2)` into the start of this array in row-major order.
                 *
                 * If fewer than `size()` elements are provided, trailing elements in this array remain unchanged.
                 * As with `std::copy`, `begin()` must not lie within `[it1, it2)`.
                 *
                 * @tparam Iterator Input or forward iterator type whose value type is assignable to `T`.
                 * @param it1 Start of the source range.
                 * @param it2 Past-the-end iterator of the source range.
                 * @return Reference to `*this`.
                 * @throws ContainerTooSmall If the source range contains more than `size()` elements.
                 * @throws std::invalid_argument If `[it1, it2)` is a reversed random-access range.
                 */
                template<typename Iterator>
                SmartArray<N, T>& absorb( Iterator it1, Iterator it2 ) {
                    details::absorb_into( it1, it2, *this );
                    return *this;
                }

                /**
                 * @brief Bounds-checked mutable element access using `N` variadic integral indices.
                 * @tparam Indices Integral index types (count must equal `N`).
                 * @param indices Zero-based index along each dimension.
                 * @return Mutable reference to the element.
                 * @throws IndexOutOfRange If any index exceeds its dimension extent.
                 */
                template<typename... Indices,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Indices> && ... )>>
                T& at( Indices... indices ) {
                    static_assert( sizeof...( Indices ) == N,
                                   "Wrong number of indices" );

                    std::array<size_t, N> idx {
                        static_cast<size_t>( indices )...
                    };

                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked const element access using `N` variadic integral indices.
                 * @tparam Indices Integral index types (count must equal `N`).
                 * @param indices Zero-based index along each dimension.
                 * @return Const reference to the element.
                 * @throws IndexOutOfRange If any index exceeds its dimension extent.
                 */
                template<typename... Indices,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Indices> && ... )>>
                const T& at( Indices... indices ) const {
                    static_assert( sizeof...( Indices ) == N,
                                   "Wrong number of indices" );

                    std::array<size_t, N> idx {
                        static_cast<size_t>( indices )...
                    };

                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked mutable element access using a vector of indices.
                 * @tparam IntType Integral index element type.
                 * @param idx Vector of `N` zero-based indices.
                 * @return Mutable reference to the element.
                 * @throws InvalidRank If `idx.size() != N`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                template<typename IntType>
                T& at( const std::vector<IntType>& idx ) {
                    if (idx.size() != rank()) {
                        throw InvalidRank(
                            "Array rank does not match number of indices" );
                    }
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked const element access using a vector of indices.
                 * @tparam IntType Integral index element type.
                 * @param idx Vector of `N` zero-based indices.
                 * @return Const reference to the element.
                 * @throws InvalidRank If `idx.size() != N`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                template<typename IntType>
                const T& at( const std::vector<IntType>& idx ) const {
                    if (idx.size() != rank()) {
                        throw InvalidRank(
                            "Array rank does not match number of indices" );
                    }
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked mutable element access using a fixed-size `std::array` of indices.
                 * @tparam IntType Integral index element type.
                 * @param idx Array of `N` zero-based indices.
                 * @return Mutable reference to the element.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                template<typename IntType>
                T& at( const std::array<IntType, N>& idx ) {
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked const element access using a fixed-size `std::array` of indices.
                 * @tparam IntType Integral index element type.
                 * @param idx Array of `N` zero-based indices.
                 * @return Const reference to the element.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                template<typename IntType>
                const T& at( const std::array<IntType, N>& idx ) const {
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Resets the array to empty storage with all shape extents set to zero.
                 * @return Reference to `*this`.
                 */
                SmartArray<N, T>& clear() {
                    _storage = std::make_shared<details::_ndstorage<T>>();
                    _shape.fill( 0 );
                    _strides.fill( 0 );
                    return *this;
                }

                /**
                 * @brief Deep-copies shape and element values from another array or view container.
                 * @tparam FromType Source array or view type with compatible rank `N`.
                 * @param other Source container to copy from.
                 * @throws InvalidRank If the source container's rank does not equal `N`.
                 */
                template<typename FromType>
                void copy( const FromType& other ) {
                    details::copy_to( other, *this );
                }

                /**
                 * @brief Returns the extent along dimension `n`.
                 * @param n Zero-based dimension index (`n < N`).
                 * @return Size of dimension `n`.
                 */
                size_t dim( size_t n ) const {
                    assert( n < rank() );
                    return _shape[ n ];
                }

                /**
                 * @brief Checks whether the array contains zero elements.
                 * @return `true` if `size() == 0`.
                 */
                bool empty() const { return ( this->size() == 0 ); }

                /**
                 * @brief Fills every element in the array with `val` (alias for `set(val)`).
                 * @param val Value to assign to every element.
                 * @return Reference to `*this`.
                 */
                SmartArray<N, T>& fill( const T& val ) {
                    return this->set( val );
                }

                /**
                 * @brief Returns a flat `std::vector<T>` copy of all elements in row-major order.
                 * @return Flattened vector of elements.
                 */
                std::vector<T> flatten() const {
                    return _storage ? _storage->data : std::vector<T> {};
                }

                /**
                 * @brief Returns a copy of the element at the specified indices.
                 * @tparam Indices Index argument types accepted by `at()`.
                 * @param indices Element indices.
                 * @return Copy of the requested element.
                 */
                template<typename... Indices>
                T get( Indices... indices ) const {
                    return this->at( indices... );
                }

                /**
                 * @brief Returns all valid `N`-dimensional index tuples in row-major order.
                 * @return Vector of `shape_type` index tuples covering every element.
                 */
                std::vector<shape_type> indices() const {
                    return details::indices( *this );
                }

                /**
                 * @brief Slices dimension `0` at index `ind` for rank `N > 1`, returning an `(N-1)`-dimensional view.
                 * @tparam M Rank parameter (defaults to `N`).
                 * @param ind Fixed index along dimension `0`.
                 * @return `SmartArrayView<N - 1, T>` referencing the requested hyperplane.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                template<size_t M = N>
                std::enable_if_t<( M > 1 ), SmartArrayView<N - 1, T>>
                    operator[]( size_t ind ) {
                    return this->slice( 0, ind );
                }

                /**
                 * @brief Slices dimension `0` at index `ind` for rank `N > 1`, returning a read-only `(N-1)`-dimensional view.
                 * @tparam M Rank parameter (defaults to `N`).
                 * @param ind Fixed index along dimension `0`.
                 * @return `SmartArrayView<N - 1, const T>` referencing the requested hyperplane.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                template<size_t M = N>
                std::enable_if_t<( M > 1 ), SmartArrayView<N - 1, const T>>
                    operator[]( size_t ind ) const {
                    return this->slice( 0, ind );
                }

                /**
                 * @brief Mutable element access for 1-D (`N == 1`) arrays.
                 * @tparam M Rank parameter (defaults to `N`).
                 * @param ind Zero-based element index.
                 * @return Mutable reference to the element at `ind`.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                template<size_t M = N>
                std::enable_if_t<M == 1, T&> operator[]( size_t ind ) {
                    return this->at( ind );
                }

                /**
                 * @brief Const element access for 1-D (`N == 1`) arrays.
                 * @tparam M Rank parameter (defaults to `N`).
                 * @param ind Zero-based element index.
                 * @return Const reference to the element at `ind`.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                template<size_t M = N>
                std::enable_if_t<M == 1, const T&> operator[](
                    size_t ind ) const {
                    return this->at( ind );
                }

                /**
                 * @brief Mutable multidimensional element access (delegates to `at()`).
                 * @tparam Indices Index argument types accepted by `at()`.
                 * @param indices Element indices.
                 * @return Mutable reference to the element.
                 */
                template<typename... Indices>
                T& operator()( Indices... indices ) {
                    return this->at( indices... );
                }

                /**
                 * @brief Const multidimensional element access (delegates to `at()`).
                 * @tparam Indices Index argument types accepted by `at()`.
                 * @param indices Element indices.
                 * @return Const reference to the element.
                 */
                template<typename... Indices>
                const T& operator()( Indices... indices ) const {
                    return this->at( indices... );
                }

                /**
                 * @brief Returns the compile-time rank `N` of this array.
                 * @return Number of dimensions (`N`).
                 */
                size_t rank() const { return N; }

                /**
                 * @brief Indicates whether the rank of this container can change at runtime.
                 * @return Always `false` for `SmartArray`.
                 */
                bool rank_mutable() const { return false; }

                /**
                 * @brief Reshapes/resizes the array to the given dimensions (alias for `resize()`).
                 * @tparam Dims Dimension argument types accepted by `resize()`.
                 * @param dims New dimension extents.
                 * @return Reference to `*this`.
                 */
                template<typename... Dims>
                SmartArray<N, T>& reshape( Dims... dims ) {
                    return this->resize( dims... );
                }

                /**
                 * @brief Resizes the array to the specified `N` integral extents (or zero-size if empty).
                 * @tparam Dims Integral dimension parameter pack (length `0` or `N`).
                 * @param dims New extent along each dimension.
                 * @return Reference to `*this`.
                 */
                template<typename... Dims,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Dims> && ... )>>
                SmartArray<N, T>& resize( Dims... dims ) {
                    static_assert( sizeof...( Dims ) == N
                                       || sizeof...( Dims ) == 0,
                                   "Wrong number of dimensions" );
                    if constexpr (sizeof...( Dims ) == 0) {
                        return this->resize( shape_type {} );
                    } else {
                        return this->resize(
                            shape_type { static_cast<size_t>( dims )... } );
                    }
                }

                /**
                 * @brief Resizes the array to the extents given in an initializer list.
                 * @param dims Initializer list of `N` extents (or empty to reset to zero extents).
                 * @return Reference to `*this`.
                 * @throws InvalidRank If `dims.size()` is neither `0` nor `N`.
                 */
                SmartArray<N, T>& resize(
                    std::initializer_list<size_t> dims ) {
                    if (dims.size() == 0) {
                        return this->resize( shape_type {} );
                    }
                    if (dims.size() != N) {
                        throw InvalidRank(
                            "SmartArray cannot be redimensioned" );
                    }
                    shape_type arr {};
                    std::copy( dims.begin(), dims.end(), arr.begin() );
                    return this->resize( arr );
                }

                /**
                 * @brief Resizes the array to the extents given in `dims`.
                 *
                 * If the total element count is unchanged, existing storage and
                 * element values are preserved (reshaping in place); otherwise a
                 * fresh value-initialized storage buffer is allocated so existing
                 * views are not invalidated.
                 *
                 * @param dims Fixed-size array of `N` dimension extents.
                 * @return Reference to `*this`.
                 */
                SmartArray<N, T>& resize( const std::array<size_t, N>& dims ) {
                    size_t oldsize = this->size();
                    _shape         = dims;
                    size_t total   = details::total_size( _shape );
                    details::compute_strides( _shape, _strides );
                    if (!_storage || total != oldsize) {
                        _storage = std::make_shared<details::_ndstorage<T>>();
                        _storage->data.resize( total );
                    }
                    return *this;
                }

                /**
                 * @brief Resizes the array to the extents given in a `std::vector<size_t>`.
                 * @param dims Vector of `N` extents (or empty to reset to zero extents).
                 * @return Reference to `*this`.
                 * @throws InvalidRank If `dims.size()` is neither `0` nor `N`.
                 */
                SmartArray<N, T>& resize( const std::vector<size_t>& dims ) {
                    if (dims.empty()) {
                        return this->resize( shape_type {} );
                    }
                    if (dims.size() != N) {
                        throw InvalidRank(
                            "SmartArray cannot be redimensioned" );
                    }
                    shape_type arr {};
                    std::copy( dims.begin(), dims.end(), arr.begin() );
                    return this->resize( arr );
                }

                /**
                 * @brief Checks whether this array has the same rank and extents as another container or view.
                 * @tparam ContainerB Other multidimensional array or view type.
                 * @param b Container to compare shapes with.
                 * @return `true` if both containers have identical rank and extents.
                 */
                template<typename ContainerB>
                bool same_shape_as( const ContainerB& b ) const {
                    return details::same_shape( *this, b );
                }

                /**
                 * @brief Sets all elements of the array to `val`.
                 * @param val Scalar value to assign to every element.
                 * @return Reference to `*this`.
                 */
                SmartArray<N, T>& set( const T& val ) {
                    if (this->size() > 0) {
                        std::fill( begin(), end(), val );
                    }
                    return *this;
                }

                /**
                 * @brief Populates the array from a flat vector of values in row-major order.
                 * @param vals Flat vector of values (must match `size()`).
                 * @return Reference to `*this`.
                 * @throws ShapesDoNotMatch If `vals.size() != size()`.
                 */
                SmartArray<N, T>& set( const std::vector<T>& vals ) {
                    details::deal_into( vals, *this );
                    return *this;
                }

                /**
                 * @brief Sets every element in the array to its default-constructed zero value (`T{}`).
                 * @return Reference to `*this`.
                 */
                SmartArray<N, T>& zero() { return this->set( T {} ); }

                /**
                 * @brief Returns the fixed-size array of dimension extents.
                 * @return Const reference to the `shape_type` array.
                 */
                const std::array<size_t, N>& shape() const { return _shape; }

                /**
                 * @brief Returns the total number of elements stored in the array.
                 * @return Product of all dimension extents.
                 */
                size_t size() const {
                    return ( _storage ? _storage->data.size() : 0 );
                }

                /**
                 * @brief Creates a zero-copy `(N-1)`-dimensional view by fixing dimension `dim` to `fixed_index`.
                 * @tparam M Rank parameter (defaults to `N`, enabled when `N > 1`).
                 * @param dim Zero-based dimension to slice along.
                 * @param fixed_index Fixed coordinate along `dim`.
                 * @return `SmartArrayView<N - 1, T>` sharing the underlying storage buffer.
                 * @throws DimensionOutOfRange If `dim >= N`.
                 * @throws IndexOutOfRange If `fixed_index >= shape()[dim]`.
                 */
                template<size_t M = N>
                std::enable_if_t<( M > 1 ), SmartArrayView<N - 1, T>> slice(
                    size_t dim, size_t fixed_index ) {
                    if (dim >= N)
                        throw DimensionOutOfRange(
                            "Dimension too high to slice" );

                    if (fixed_index >= _shape[ dim ]) throw IndexOutOfRange();

                    std::array<size_t, N - 1> shape;
                    std::array<size_t, N - 1> strides;

                    details::remove_dimension( _shape, _strides, dim, shape,
                                               strides );

                    size_t offset = fixed_index * _strides[ dim ];

                    return SmartArrayView<N - 1, T>( _storage, offset, shape,
                                                     strides );
                }

                /**
                 * @brief Creates a zero-copy read-only `(N-1)`-dimensional view by fixing dimension `dim` to `fixed_index`.
                 * @tparam M Rank parameter (defaults to `N`, enabled when `N > 1`).
                 * @param dim Zero-based dimension to slice along.
                 * @param fixed_index Fixed coordinate along `dim`.
                 * @return `SmartArrayView<N - 1, const T>` sharing the underlying storage buffer.
                 * @throws DimensionOutOfRange If `dim >= N`.
                 * @throws IndexOutOfRange If `fixed_index >= shape()[dim]`.
                 */
                template<size_t M = N>
                std::enable_if_t<( M > 1 ), SmartArrayView<N - 1, const T>>
                    slice( size_t dim, size_t fixed_index ) const {
                    if (dim >= N)
                        throw DimensionOutOfRange(
                            "Dimension too high to slice" );

                    if (fixed_index >= _shape[ dim ]) throw IndexOutOfRange();

                    std::array<size_t, N - 1> shape;
                    std::array<size_t, N - 1> strides;

                    details::remove_dimension( _shape, _strides, dim, shape,
                                               strides );

                    size_t offset = fixed_index * _strides[ dim ];

                    return SmartArrayView<N - 1, const T>( _storage, offset,
                                                           shape, strides );
                }

                /**
                 * @brief Exchanges the storage, shape, and strides of two `SmartArray` instances.
                 * @param a First array.
                 * @param b Second array.
                 */
                friend void swap( SmartArray<N, T>& a,
                                  SmartArray<N, T>& b ) noexcept {
                    using std::swap;
                    swap( a._storage, b._storage );
                    swap( a._shape, b._shape );
                    swap( a._strides, b._strides );
                }

                // iterators here
                /** @brief Returns a mutable iterator to the first element in row-major order. @return Beginning iterator. */
                iterator begin() { return _storage->data.begin(); }

                /** @brief Returns a const iterator to the first element in row-major order. @return Beginning const iterator. */
                const_iterator begin() const { return _storage->data.begin(); }

                /** @brief Returns a const iterator to the first element in row-major order. @return Beginning const iterator. */
                const_iterator cbegin() const {
                    return _storage->data.cbegin();
                }

                /** @brief Returns a mutable past-the-end iterator. @return End iterator. */
                iterator end() { return _storage->data.end(); }

                /** @brief Returns a const past-the-end iterator. @return End const iterator. */
                const_iterator end() const { return _storage->data.end(); }

                /** @brief Returns a const past-the-end iterator. @return End const iterator. */
                const_iterator cend() const { return _storage->data.cend(); }

                /** @brief Returns a mutable reverse iterator to the last element. @return Beginning reverse iterator. */
                reverse_iterator rbegin() { return _storage->data.rbegin(); }

                /** @brief Returns a const reverse iterator to the last element. @return Beginning const reverse iterator. */
                const_reverse_iterator rbegin() const {
                    return _storage->data.rbegin();
                }

                /** @brief Returns a const reverse iterator to the last element. @return Beginning const reverse iterator. */
                const_reverse_iterator crbegin() const {
                    return _storage->data.crbegin();
                }

                /** @brief Returns a mutable reverse past-the-end iterator. @return End reverse iterator. */
                reverse_iterator rend() { return _storage->data.rend(); }

                /** @brief Returns a const reverse past-the-end iterator. @return End const reverse iterator. */
                const_reverse_iterator rend() const {
                    return _storage->data.rend();
                }

                /** @brief Returns a const reverse past-the-end iterator. @return End const reverse iterator. */
                const_reverse_iterator crend() const {
                    return _storage->data.crend();
                }


            private:
                template<size_t, typename>
                friend class SmartArrayView;

                std::shared_ptr<details::_ndstorage<T>> _storage;

                shape_type _shape {};
                shape_type _strides {};
        };

        /**
         * @brief Fixed-rank `N`-dimensional strided view over shared array storage.
         *
         * Created by slicing a `SmartArray` or another `SmartArrayView`. Holds
         * a shared reference to the backing storage buffer so modifications
         * write directly through to the underlying elements while remaining
         * memory-safe independently of the parent container's lifetime.
         *
         * @tparam N Compile-time rank (number of dimensions) of the view.
         * @tparam T Element value type.
         */
        template<size_t N, typename T>
        class SmartArrayView {
            public:
                /** @brief Unqualified element value type. */
                using value_type       = std::remove_const_t<T>;
                /** @brief Unsigned integer type used for sizes and indices. */
                using size_type        = std::size_t;
                /** @brief Signed integer type used for iterator differences. */
                using difference_type  = std::ptrdiff_t;
                /** @brief Element reference type (const when `T` is const-qualified). */
                using reference        = T&;
                /** @brief Const element reference type. */
                using const_reference  = const value_type&;
                /** @brief Element pointer type (const when `T` is const-qualified). */
                using pointer          = T *;
                /** @brief Const element pointer type. */
                using const_pointer    = const value_type *;
                /** @brief Fixed-size array type representing the view's shape. */
                using shape_type       = std::array<size_t, N>;
                /** @brief Random-access strided iterator (const when `T` is const-qualified). */
                using iterator         = SmartViewIterator<T, shape_type>;
                /** @brief Const random-access strided iterator. */
                using const_iterator
                    = SmartViewIterator<const value_type, shape_type>;
                /** @brief Reverse iterator over the view. */
                using reverse_iterator = std::reverse_iterator<iterator>;
                /** @brief Const reverse iterator over the view. */
                using const_reverse_iterator
                    = std::reverse_iterator<const_iterator>;

                template<size_t, typename>
                friend class SmartArrayView;

                /**
                 * @brief Constructs a strided view into shared array storage.
                 * @param storage Shared pointer to the backing storage buffer.
                 * @param offset Starting element offset within the backing buffer.
                 * @param shape Logical extents along each of the `N` dimensions.
                 * @param strides Element strides along each of the `N` dimensions.
                 */
                SmartArrayView(
                    std::shared_ptr<details::_ndstorage<value_type>> storage,
                    size_t offset, const std::array<size_t, N>& shape,
                    const std::array<size_t, N>& strides ) :
                    _storage( std::move( storage ) ),
                    _offset( offset ),
                    _shape( shape ),
                    _strides( strides ) {}

                /**
                 * @brief Converting constructor from a mutable `SmartArrayView<N, U>` to `SmartArrayView<N, const U>`.
                 * @tparam U Non-const element type matching `value_type`.
                 * @param other Source mutable view to alias as read-only.
                 */
                template<typename U,
                         typename = std::enable_if_t<
                             std::is_const_v<T>
                             && std::is_same_v<value_type, U>>>
                SmartArrayView( const SmartArrayView<N, U>& other ) :
                    _storage( other._storage ),
                    _offset( other._offset ),
                    _shape( other._shape ),
                    _strides( other._strides ) {}

                /**
                 * @brief Default shallow copy constructor (shares the same underlying storage).
                 * @param other Source view to copy.
                 */
                SmartArrayView( const SmartArrayView<N, T>& other ) = default;
                /**
                 * @brief Default move constructor.
                 * @param other Source view to move from.
                 */
                SmartArrayView( SmartArrayView<N, T>&& other ) noexcept
                    = default;

                /**
                 * @brief Copy-and-swap assignment operator (rebinds this view to `other`'s slice).
                 * @param other Source view passed by value.
                 * @return Reference to `*this`.
                 */
                SmartArrayView<N, T>& operator=( SmartArrayView<N, T> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Writes elements from a flat `std::vector<value_type>` into the viewed storage in row-major order.
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @param other Flat vector of values whose size must equal `this->size()`.
                 * @return Reference to `*this`.
                 * @throws ShapesDoNotMatch If `other.size() != this->size()`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartArrayView<N, T>& operator=(
                    const std::vector<value_type>& other ) {
                    if (other.size() == this->size()) {
                        details::iterate_into( other.begin(), other.end(),
                                               this->begin() );
                    } else {
                        throw ShapesDoNotMatch(
                            "Dimensions of input vector not compatible with "
                            "SmartArrayView" );
                    }
                    return *this;
                }

                /**
                 * @brief Copies elements from the iterator range `[it1, it2)` into the start of this view in row-major order.
                 *
                 * If fewer than `size()` elements are provided, trailing viewed elements remain unchanged.
                 * As with `std::copy`, `begin()` must not lie within `[it1, it2)`.
                 *
                 * @tparam Iterator Input or forward iterator type whose value type is assignable to `value_type`.
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @param it1 Start of the source range.
                 * @param it2 Past-the-end iterator of the source range.
                 * @return Reference to `*this`.
                 * @throws ContainerTooSmall If the source range contains more than `size()` elements.
                 * @throws std::invalid_argument If `[it1, it2)` is a reversed random-access range.
                 */
                template<typename Iterator, typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartArrayView<N, T>& absorb( Iterator it1, Iterator it2 ) {
                    details::absorb_into( it1, it2, *this );
                    return *this;
                }

                /**
                 * @brief Bounds-checked mutable element access using `N` variadic integral indices.
                 * @tparam Indices Integral index types (count must equal `N`).
                 * @param indices Zero-based index along each dimension.
                 * @return Mutable reference to the element in backing storage.
                 * @throws IndexOutOfRange If any index exceeds its dimension extent.
                 */
                template<typename... Indices,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Indices> && ... )>>
                T& at( Indices... indices ) {
                    static_assert( sizeof...( Indices ) == N,
                                   "Wrong number of indices" );

                    std::array<size_t, N> idx {
                        static_cast<size_t>( indices )...
                    };

                    return _storage->data.at( details::linear_index(
                        idx, _shape, _strides, _offset ) );
                }

                /**
                 * @brief Bounds-checked const element access using `N` variadic integral indices.
                 * @tparam Indices Integral index types (count must equal `N`).
                 * @param indices Zero-based index along each dimension.
                 * @return Const reference to the element in backing storage.
                 * @throws IndexOutOfRange If any index exceeds its dimension extent.
                 */
                template<typename... Indices,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Indices> && ... )>>
                const T& at( Indices... indices ) const {
                    static_assert( sizeof...( Indices ) == N,
                                   "Wrong number of indices" );

                    std::array<size_t, N> idx {
                        static_cast<size_t>( indices )...
                    };

                    return _storage->data.at( details::linear_index(
                        idx, _shape, _strides, _offset ) );
                }

                /**
                 * @brief Zeroes all viewed elements if storage is attached.
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @return Reference to `*this`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartArrayView<N, T>& clear() {
                    return _storage ? this->zero() : *this;
                }

                /**
                 * @brief Returns the extent along dimension `n`.
                 * @param n Zero-based dimension index (`n < N`).
                 * @return Size of dimension `n`.
                 */
                size_t dim( size_t n ) const {
                    assert( n < rank() );
                    return _shape[ n ];
                }

                /**
                 * @brief Checks whether the view covers zero elements.
                 * @return `true` if `size() == 0`.
                 */
                bool empty() const { return ( this->size() == 0 ); }

                /**
                 * @brief Fills all viewed elements with `val` (alias for `set(val)`).
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @param val Scalar value to assign to every viewed element.
                 * @return Reference to `*this`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartArrayView<N, T>& fill( const value_type& val ) {
                    return this->set( val );
                }

                /**
                 * @brief Copies all viewed elements into a flat `std::vector<value_type>` in row-major order.
                 * @return Newly allocated flat vector of elements.
                 */
                std::vector<value_type> flatten() const {
                    std::vector<value_type> target;
                    target.reserve( this->size() );
                    std::copy( this->begin(), this->end(),
                               std::back_inserter( target ) );
                    return target;
                }

                /**
                 * @brief Returns a copy of the element at the specified indices.
                 * @tparam Indices Index argument types accepted by `at()`.
                 * @param indices Element indices.
                 * @return Copy of the requested element.
                 */
                template<typename... Indices>
                value_type get( Indices... indices ) const {
                    return this->at( indices... );
                }

                /**
                 * @brief Returns all valid `N`-dimensional index tuples within this view in row-major order.
                 * @return Vector of `shape_type` index tuples.
                 */
                std::vector<shape_type> indices() const {
                    return details::indices( *this );
                }

                /**
                 * @brief Slices dimension `0` at `ind` for rank `N > 1`, returning a lower-rank view.
                 * @tparam M Rank parameter (defaults to `N`).
                 * @param ind Fixed index along dimension `0`.
                 * @return `SmartArrayView<N - 1, T>` referencing the requested sub-slice.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                template<size_t M = N>
                std::enable_if_t<( M > 1 ), SmartArrayView<N - 1, T>>
                    operator[]( size_t ind ) {
                    return this->slice( 0, ind );
                }

                /**
                 * @brief Slices dimension `0` at `ind` for rank `N > 1`, returning a read-only lower-rank view.
                 * @tparam M Rank parameter (defaults to `N`).
                 * @param ind Fixed index along dimension `0`.
                 * @return `SmartArrayView<N - 1, const value_type>` referencing the requested sub-slice.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                template<size_t M = N>
                std::enable_if_t<( M > 1 ),
                                 SmartArrayView<N - 1, const value_type>>
                    operator[]( size_t ind ) const {
                    return this->slice( 0, ind );
                }

                /**
                 * @brief Mutable element access for 1-D (`N == 1`) views.
                 * @tparam M Rank parameter (defaults to `N`).
                 * @param i Zero-based element index.
                 * @return Mutable reference to the element at `i`.
                 * @throws IndexOutOfRange If `i >= dim(0)`.
                 */
                template<size_t M = N>
                std::enable_if_t<M == 1, T&> operator[]( size_t i ) {
                    return this->at( i );
                }

                /**
                 * @brief Const element access for 1-D (`N == 1`) views.
                 * @tparam M Rank parameter (defaults to `N`).
                 * @param i Zero-based element index.
                 * @return Const reference to the element at `i`.
                 * @throws IndexOutOfRange If `i >= dim(0)`.
                 */
                template<size_t M = N>
                std::enable_if_t<M == 1, const T&> operator[](
                    size_t i ) const {
                    return this->at( i );
                }

                /**
                 * @brief Mutable multidimensional element access (delegates to `at()`).
                 * @tparam Indices Index argument types accepted by `at()`.
                 * @param indices Element indices.
                 * @return Mutable reference to the element.
                 */
                template<typename... Indices>
                T& operator()( Indices... indices ) {
                    return this->at( indices... );
                }

                /**
                 * @brief Const multidimensional element access (delegates to `at()`).
                 * @tparam Indices Index argument types accepted by `at()`.
                 * @param indices Element indices.
                 * @return Const reference to the element.
                 */
                template<typename... Indices>
                const T& operator()( Indices... indices ) const {
                    return this->at( indices... );
                }

                /**
                 * @brief Returns the compile-time rank `N` of this view.
                 * @return Number of dimensions (`N`).
                 */
                size_t rank() const { return N; }

                /**
                 * @brief Indicates whether the rank of this view can change at runtime.
                 * @return Always `false` for `SmartArrayView`.
                 */
                bool rank_mutable() const { return false; }

                /**
                 * @brief Checks whether this view has the same rank and extents as another container or view.
                 * @tparam ContainerB Other multidimensional array or view type.
                 * @param b Container to compare shapes with.
                 * @return `true` if both have identical rank and extents.
                 */
                template<typename ContainerB>
                bool same_shape_as( const ContainerB& b ) const {
                    return details::same_shape( *this, b );
                }

                /**
                 * @brief Sets all viewed elements to `val`.
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @param val Scalar value to assign.
                 * @return Reference to `*this`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartArrayView<N, T>& set( const value_type& val ) {
                    std::fill( begin(), end(), val );
                    return *this;
                }

                /**
                 * @brief Writes values from a flat vector into the viewed elements in row-major order.
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @param vals Flat vector whose size must equal `size()`.
                 * @return Reference to `*this`.
                 * @throws ShapesDoNotMatch If `vals.size() != size()`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartArrayView<N, T>& set(
                    const std::vector<value_type>& vals ) {
                    details::deal_into( vals, *this );
                    return *this;
                }

                /**
                 * @brief Sets all viewed elements to their default-constructed zero value (`value_type{}`).
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @return Reference to `*this`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartArrayView<N, T>& zero() {
                    return this->set( value_type {} );
                }

                /**
                 * @brief Returns the fixed-size array of dimension extents of this view.
                 * @return Const reference to the `shape_type` array.
                 */
                const std::array<size_t, N>& shape() const { return _shape; }

                /**
                 * @brief Returns the total number of elements accessible through this view.
                 * @return Product of the view's dimension extents.
                 */
                size_t size() const { return details::total_size( _shape ); }

                /**
                 * @brief Creates a lower-rank sub-view by fixing dimension `dim` to `fixed_index`.
                 * @tparam M Rank parameter (defaults to `N`, enabled when `N > 1`).
                 * @param dim Zero-based dimension to slice along.
                 * @param fixed_index Fixed coordinate along `dim`.
                 * @return `SmartArrayView<N - 1, T>` sharing the underlying storage.
                 * @throws DimensionOutOfRange If `dim >= N`.
                 * @throws IndexOutOfRange If `fixed_index >= shape()[dim]`.
                 */
                template<size_t M = N>
                std::enable_if_t<( M > 1 ), SmartArrayView<N - 1, T>> slice(
                    size_t dim, size_t fixed_index ) {
                    if (dim >= N) {
                        throw DimensionOutOfRange(
                            "Dimension too high to slice" );
                    }

                    if (fixed_index >= _shape[ dim ]) {
                        throw IndexOutOfRange();
                    }

                    std::array<size_t, N - 1> shape;
                    std::array<size_t, N - 1> strides;
                    details::remove_dimension( _shape, _strides, dim, shape,
                                               strides );

                    return SmartArrayView<N - 1, T>(
                        _storage, _offset + fixed_index * _strides[ dim ],
                        shape, strides );
                }

                /**
                 * @brief Creates a read-only lower-rank sub-view by fixing dimension `dim` to `fixed_index`.
                 * @tparam M Rank parameter (defaults to `N`, enabled when `N > 1`).
                 * @param dim Zero-based dimension to slice along.
                 * @param fixed_index Fixed coordinate along `dim`.
                 * @return `SmartArrayView<N - 1, const value_type>` sharing the underlying storage.
                 * @throws DimensionOutOfRange If `dim >= N`.
                 * @throws IndexOutOfRange If `fixed_index >= shape()[dim]`.
                 */
                template<size_t M = N>
                std::enable_if_t<( M > 1 ),
                                 SmartArrayView<N - 1, const value_type>>
                    slice( size_t dim, size_t fixed_index ) const {
                    if (dim >= N) {
                        throw DimensionOutOfRange(
                            "Dimension too high to slice" );
                    }

                    if (fixed_index >= _shape[ dim ]) {
                        throw IndexOutOfRange();
                    }

                    std::array<size_t, N - 1> shape;
                    std::array<size_t, N - 1> strides;
                    details::remove_dimension( _shape, _strides, dim, shape,
                                               strides );

                    return SmartArrayView<N - 1, const value_type>(
                        _storage, _offset + fixed_index * _strides[ dim ],
                        shape, strides );
                }

                /**
                 * @brief Exchanges the storage handle, offset, shape, and strides of two views.
                 * @param a First view.
                 * @param b Second view.
                 */
                friend void swap( SmartArrayView<N, T>& a,
                                  SmartArrayView<N, T>& b ) noexcept {
                    using std::swap;
                    swap( a._storage, b._storage );
                    swap( a._shape, b._shape );
                    swap( a._strides, b._strides );
                    swap( a._offset, b._offset );
                }

                /** @brief Returns a mutable iterator to the first element in the view. @return Beginning iterator. */
                iterator begin() {
                    return iterator( _storage, _offset, _shape, _strides, 0 );
                }

                /** @brief Returns a mutable past-the-end iterator for the view. @return End iterator. */
                iterator end() {
                    return iterator( _storage, _offset, _shape, _strides,
                                     size() );
                }

                /** @brief Returns a const iterator to the first element in the view. @return Beginning const iterator. */
                const_iterator begin() const {
                    return const_iterator( _storage, _offset, _shape, _strides,
                                           0 );
                }

                /** @brief Returns a const past-the-end iterator for the view. @return End const iterator. */
                const_iterator end() const {
                    return const_iterator( _storage, _offset, _shape, _strides,
                                           size() );
                }

                /** @brief Returns a const iterator to the first element in the view. @return Beginning const iterator. */
                const_iterator cbegin() const { return begin(); }

                /** @brief Returns a const past-the-end iterator for the view. @return End const iterator. */
                const_iterator cend() const { return end(); }

                /** @brief Returns a mutable reverse iterator to the last element in the view. @return Beginning reverse iterator. */
                reverse_iterator rbegin() { return reverse_iterator( end() ); }

                /** @brief Returns a mutable reverse past-the-end iterator for the view. @return End reverse iterator. */
                reverse_iterator rend() { return reverse_iterator( begin() ); }

                /** @brief Returns a const reverse iterator to the last element in the view. @return Beginning const reverse iterator. */
                const_reverse_iterator rbegin() const {
                    return const_reverse_iterator( end() );
                }

                /** @brief Returns a const reverse past-the-end iterator for the view. @return End const reverse iterator. */
                const_reverse_iterator rend() const {
                    return const_reverse_iterator( begin() );
                }

                /** @brief Returns a const reverse iterator to the last element in the view. @return Beginning const reverse iterator. */
                const_reverse_iterator crbegin() const {
                    return const_reverse_iterator( end() );
                }

                /** @brief Returns a const reverse past-the-end iterator for the view. @return End const reverse iterator. */
                const_reverse_iterator crend() const {
                    return const_reverse_iterator( begin() );
                }


            private:
                std::shared_ptr<details::_ndstorage<value_type>> _storage;

                size_t _offset;

                std::array<size_t, N> _shape;
                std::array<size_t, N> _strides;
        };
    }  // namespace arrays
}  // namespace NCPA

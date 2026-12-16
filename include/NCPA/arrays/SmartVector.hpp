/**
 * @file NCPA/arrays/SmartVector.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Runtime-rank multidimensional array container (`SmartVector`) and slice view (`SmartVectorView`).
 *
 * Defines `NCPA::arrays::SmartVector<T>` for owning contiguous row-major
 * multidimensional storage whose rank and shape can change at runtime, and
 * `NCPA::arrays::SmartVectorView<T>` for zero-copy strided slices sharing the
 * same reference-counted storage buffer.
 *
 * @code{.cpp}
 * #include "NCPA/arrays/SmartVector.hpp"
 *
 * NCPA::arrays::SmartVector<double> v( 2, 3, 4 );
 * v.fill( 1.0 );
 * v( 1, 2, 3 ) = 9.0;
 * auto slice = v.slice( 0, 1 ); // shape {3, 4}
 * auto squeezed = v.squeeze();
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
         * @brief Runtime-rank multidimensional strided view over shared array storage.
         *
         * Created by slicing a `SmartVector` or another `SmartVectorView`. Holds
         * a shared pointer to the underlying flat storage so modifications write
         * through to the original data and remain valid even if the parent
         * container is resized or destroyed.
         *
         * @tparam T Element value type.
         */
        template<typename T>
        class SmartVectorView {
            public:
                /** @brief Unqualified element value type. */
                using value_type      = std::remove_const_t<T>;
                /** @brief Unsigned integer type used for sizes and indices. */
                using size_type       = std::size_t;
                /** @brief Signed integer type used for iterator differences. */
                using difference_type = std::ptrdiff_t;
                /** @brief Element reference type (const when `T` is const-qualified). */
                using reference       = T&;
                /** @brief Const element reference type. */
                using const_reference = const value_type&;
                /** @brief Element pointer type (const when `T` is const-qualified). */
                using pointer         = T *;
                /** @brief Const element pointer type. */
                using const_pointer   = const value_type *;
                /** @brief Dynamic vector type representing the view's shape. */
                using shape_type      = std::vector<size_t>;
                /** @brief Random-access strided iterator (const when `T` is const-qualified). */
                using iterator = SmartViewIterator<T, shape_type>;
                /** @brief Const random-access strided iterator. */
                using const_iterator
                    = SmartViewIterator<const value_type, shape_type>;
                /** @brief Reverse iterator over the view. */
                using reverse_iterator = std::reverse_iterator<iterator>;
                /** @brief Const reverse iterator over the view. */
                using const_reverse_iterator
                    = std::reverse_iterator<const_iterator>;

                template<typename>
                friend class SmartVectorView;

                /**
                 * @brief Constructs a strided view into shared array storage.
                 * @param storage Shared pointer to the backing storage buffer.
                 * @param offset Starting element offset within the backing buffer.
                 * @param shape Logical extents along each dimension.
                 * @param strides Element strides along each dimension.
                 */
                SmartVectorView(
                    std::shared_ptr<details::_ndstorage<value_type>> storage,
                    size_t offset, std::vector<size_t> shape,
                    std::vector<size_t> strides ) :
                    _storage( std::move( storage ) ),
                    _offset( offset ),
                    _shape( std::move( shape ) ),
                    _strides( std::move( strides ) ) {}

                /**
                 * @brief Converting constructor from a mutable `SmartVectorView<U>` to `SmartVectorView<const U>`.
                 * @tparam U Non-const element type matching `value_type`.
                 * @param other Source mutable view to alias as read-only.
                 */
                template<typename U,
                         typename = std::enable_if_t<
                             std::is_const_v<T>
                             && std::is_same_v<value_type, U>>>
                SmartVectorView( const SmartVectorView<U>& other ) :
                    _storage( other._storage ),
                    _offset( other._offset ),
                    _shape( other._shape ),
                    _strides( other._strides ) {}

                /**
                 * @brief Default shallow copy constructor (shares the same underlying storage).
                 * @param other Source view to copy.
                 */
                SmartVectorView( const SmartVectorView<T>& other ) = default;
                /**
                 * @brief Default move constructor.
                 * @param other Source view to move from.
                 */
                SmartVectorView( SmartVectorView<T>&& other ) noexcept = default;

                /**
                 * @brief Copy-and-swap assignment operator (rebinds this view to `other`'s slice).
                 * @param other Source view passed by value.
                 * @return Reference to `*this`.
                 */
                SmartVectorView<T>& operator=( SmartVectorView<T> other ) {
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
                SmartVectorView<T>& operator=(
                    const std::vector<value_type>& other ) {
                    if (other.size() == this->size()) {
                        details::iterate_into( other.begin(), other.end(),
                                                this->begin() );
                    } else {
                        throw ShapesDoNotMatch(
                            "Dimensions of input vector not compatible with "
                            "SmartVectorView" );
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
                SmartVectorView<T>& absorb( Iterator it1, Iterator it2 ) {
                    details::absorb_into( it1, it2, *this );
                    return *this;
                }

                /**
                 * @brief Bounds-checked mutable element access using an initializer list of indices.
                 * @param idx Zero-based indices along each dimension.
                 * @return Mutable reference to the element.
                 * @throws InvalidRank If `idx.size() != rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                T& at( std::initializer_list<size_t> idx ) {
                    return this->at( std::vector<size_t>( idx ) );
                }

                /**
                 * @brief Bounds-checked const element access using an initializer list of indices.
                 * @param idx Zero-based indices along each dimension.
                 * @return Const reference to the element.
                 * @throws InvalidRank If `idx.size() != rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                const T& at( std::initializer_list<size_t> idx ) const {
                    return this->at( std::vector<size_t>( idx ) );
                }

                /**
                 * @brief Bounds-checked mutable element access using a vector of indices.
                 * @param idx Vector of zero-based indices matching `rank()`.
                 * @return Mutable reference to the element.
                 * @throws InvalidRank If `idx.size() != rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                T& at( const std::vector<size_t>& idx ) {
                    return _storage->data.at( details::linear_index(
                        idx, _shape, _strides, _offset ) );
                }

                /**
                 * @brief Bounds-checked const element access using a vector of indices.
                 * @param idx Vector of zero-based indices matching `rank()`.
                 * @return Const reference to the element.
                 * @throws InvalidRank If `idx.size() != rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                const T& at( const std::vector<size_t>& idx ) const {
                    return _storage->data.at( details::linear_index(
                        idx, _shape, _strides, _offset ) );
                }

                /**
                 * @brief Bounds-checked mutable element access using variadic integral indices.
                 * @tparam Indices Integral index types.
                 * @param indices Zero-based index along each dimension.
                 * @return Mutable reference to the element.
                 * @throws InvalidRank If the number of indices does not match `rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                template<typename... Indices,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Indices> && ... )>>
                T& at( Indices... indices ) {
                    std::array<size_t, sizeof...( Indices )> idx {
                        static_cast<size_t>( indices )...
                    };
                    return _storage->data.at( details::linear_index(
                        idx, _shape, _strides, _offset ) );
                }

                /**
                 * @brief Bounds-checked const element access using variadic integral indices.
                 * @tparam Indices Integral index types.
                 * @param indices Zero-based index along each dimension.
                 * @return Const reference to the element.
                 * @throws InvalidRank If the number of indices does not match `rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                template<typename... Indices,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Indices> && ... )>>
                const T& at( Indices... indices ) const {
                    std::array<size_t, sizeof...( Indices )> idx {
                        static_cast<size_t>( indices )...
                    };
                    return _storage->data.at( details::linear_index(
                        idx, _shape, _strides, _offset ) );
                }

                /**
                 * @brief Returns a mutable reference to the last element in row-major order.
                 * @return Mutable reference to the last element.
                 */
                T& back() { return *( this->rbegin() ); }

                /**
                 * @brief Returns a const reference to the last element in row-major order.
                 * @return Const reference to the last element.
                 */
                const T& back() const { return *( this->rbegin() ); }

                /**
                 * @brief Zeroes all viewed elements if storage is attached.
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @return Reference to `*this`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartVectorView<T>& clear() {
                    return _storage ? this->zero() : *this;
                }

                /**
                 * @brief Returns the extent along dimension `n`.
                 * @param n Zero-based dimension index (`n < rank()`).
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
                 * @param val Scalar value to assign.
                 * @return Reference to `*this`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartVectorView<T>& fill( const value_type& val ) {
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
                 * @brief Returns a mutable reference to the first element in row-major order.
                 * @return Mutable reference to the first element.
                 */
                T& front() { return *( this->begin() ); }

                /**
                 * @brief Returns a const reference to the first element in row-major order.
                 * @return Const reference to the first element.
                 */
                const T& front() const { return *( this->begin() ); }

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
                 * @brief Returns all valid multi-dimensional index tuples within this view in row-major order.
                 * @return Vector of `shape_type` index tuples.
                 */
                std::vector<shape_type> indices() const {
                    return details::indices( *this );
                }

                /**
                 * @brief Slices dimension `0` at index `ind`, returning a sub-view with rank reduced by 1.
                 * @param ind Fixed coordinate along dimension `0`.
                 * @return `SmartVectorView<T>` for the selected hyperplane.
                 * @throws DimensionOutOfRange If `rank() == 0`.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                SmartVectorView<T> operator[]( size_t ind ) {
                    return this->slice( 0, ind );
                }

                /**
                 * @brief Slices dimension `0` at index `ind`, returning a read-only sub-view with rank reduced by 1.
                 * @param ind Fixed coordinate along dimension `0`.
                 * @return `SmartVectorView<const value_type>` for the selected hyperplane.
                 * @throws DimensionOutOfRange If `rank() == 0`.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                SmartVectorView<const value_type> operator[](
                    size_t ind ) const {
                    return this->slice( 0, ind );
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
                 * @brief Returns the number of dimensions of this view.
                 * @return Rank of the view.
                 */
                size_t rank() const { return _shape.size(); }

                /**
                 * @brief Indicates whether the rank of this view can be changed in-place.
                 * @return Always `false` for `SmartVectorView`.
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
                SmartVectorView<T>& set( const value_type& val ) {
                    std::fill( begin(), end(), val );
                    return *this;
                }

                /**
                 * @brief Writes values from a flat vector into the viewed elements in row-major order.
                 * @tparam U Element type parameter (enabled only when `T` is non-const).
                 * @param vals Flat vector of values matching `size()`.
                 * @return Reference to `*this`.
                 * @throws ShapesDoNotMatch If `vals.size() != size()`.
                 */
                template<typename U = T,
                         typename = std::enable_if_t<!std::is_const_v<U>>>
                SmartVectorView<T>& set( const std::vector<value_type>& vals ) {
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
                SmartVectorView<T>& zero() {
                    return this->set( value_type {} );
                }

                /**
                 * @brief Returns the vector of dimension extents of this view.
                 * @return Const reference to the shape vector.
                 */
                const std::vector<size_t>& shape() const { return _shape; }

                /**
                 * @brief Returns the total number of elements accessible through this view.
                 * @return Product of all dimension extents.
                 */
                size_t size() const { return details::total_size( _shape ); }

                /**
                 * @brief Creates a sub-view by fixing dimension `dim` to `fixed_index`.
                 * @param dim Zero-based dimension to slice along.
                 * @param fixed_index Fixed coordinate along `dim`.
                 * @return `SmartVectorView<T>` with `dim` removed, sharing the underlying storage.
                 * @throws DimensionOutOfRange If `dim >= rank()`.
                 * @throws IndexOutOfRange If `fixed_index >= shape()[dim]`.
                 */
                SmartVectorView<T> slice( size_t dim, size_t fixed_index ) {
                    if (dim >= rank()) {
                        throw DimensionOutOfRange(
                            "Dimension too high to slice" );
                    }

                    if (fixed_index >= _shape[ dim ]) {
                        throw IndexOutOfRange();
                    }

                    std::vector<size_t> new_shape;
                    std::vector<size_t> new_strides;

                    new_shape.reserve( rank() - 1 );
                    new_strides.reserve( rank() - 1 );

                    for (size_t i = 0; i < rank(); ++i) {
                        if (i != dim) {
                            new_shape.push_back( _shape[ i ] );
                            new_strides.push_back( _strides[ i ] );
                        }
                    }

                    return SmartVectorView<T>(
                        _storage, _offset + fixed_index * _strides[ dim ],
                        std::move( new_shape ), std::move( new_strides ) );
                }

                /**
                 * @brief Creates a read-only sub-view by fixing dimension `dim` to `fixed_index`.
                 * @param dim Zero-based dimension to slice along.
                 * @param fixed_index Fixed coordinate along `dim`.
                 * @return `SmartVectorView<const value_type>` with `dim` removed, sharing the underlying storage.
                 * @throws DimensionOutOfRange If `dim >= rank()`.
                 * @throws IndexOutOfRange If `fixed_index >= shape()[dim]`.
                 */
                SmartVectorView<const value_type> slice(
                    size_t dim, size_t fixed_index ) const {
                    if (dim >= rank()) {
                        throw DimensionOutOfRange(
                            "Dimension too high to slice" );
                    }

                    if (fixed_index >= _shape[ dim ]) {
                        throw IndexOutOfRange();
                    }

                    std::vector<size_t> new_shape;
                    std::vector<size_t> new_strides;

                    new_shape.reserve( rank() - 1 );
                    new_strides.reserve( rank() - 1 );

                    for (size_t i = 0; i < rank(); ++i) {
                        if (i != dim) {
                            new_shape.push_back( _shape[ i ] );
                            new_strides.push_back( _strides[ i ] );
                        }
                    }

                    return SmartVectorView<const value_type>(
                        _storage, _offset + fixed_index * _strides[ dim ],
                        std::move( new_shape ), std::move( new_strides ) );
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

                /**
                 * @brief Exchanges the storage handle, offset, shape, and strides of two views.
                 * @param a First view.
                 * @param b Second view.
                 */
                friend void swap( SmartVectorView<T> &a, SmartVectorView<T> &b ) noexcept {
                    using std::swap;
                    swap( a._storage, b._storage );
                    swap( a._offset, b._offset );
                    swap( a._shape, b._shape );
                    swap( a._strides, b._strides );
                }

            private:
                std::shared_ptr<details::_ndstorage<value_type>> _storage;

                size_t _offset;

                std::vector<size_t> _shape;
                std::vector<size_t> _strides;
        };

        /**
         * @brief Runtime-rank multidimensional owning array container with contiguous row-major storage.
         *
         * Supports dynamic rank and shape changes via `resize()`, zero-copy
         * slicing via `slice()` and `operator[]`, and safe shared storage so
         * existing `SmartVectorView` instances remain valid across resizes or
         * destruction of the parent `SmartVector`.
         *
         * @tparam T Element value type.
         */
        template<typename T>
        class SmartVector {
            public:
                /** @brief Unsigned integer type used for sizes and indices. */
                using size_type       = std::size_t;
                /** @brief Signed integer type used for iterator differences. */
                using difference_type = std::ptrdiff_t;
                /** @brief Mutable element reference type. */
                using reference       = T&;
                /** @brief Const element reference type. */
                using const_reference = const T&;
                /** @brief Mutable element pointer type. */
                using pointer         = T *;
                /** @brief Const element pointer type. */
                using const_pointer   = const T *;
                /** @brief Dynamic vector type representing the container's shape. */
                using shape_type      = std::vector<size_t>;
                /** @brief Mutable random-access iterator over flattened row-major elements. */
                using iterator = typename std::vector<T>::iterator;
                /** @brief Const random-access iterator over flattened row-major elements. */
                using const_iterator
                    = typename std::vector<T>::const_iterator;
                /** @brief Mutable reverse iterator over flattened row-major elements. */
                using reverse_iterator = typename std::vector<T>::reverse_iterator;
                /** @brief Const reverse iterator over flattened row-major elements. */
                using const_reverse_iterator
                    = typename std::vector<T>::const_reverse_iterator;
                /** @brief Element value type. */
                using value_type = T;

                /**
                 * @brief Default-constructs an empty, rank-0 `SmartVector`.
                 */
                SmartVector() :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {}

                /**
                 * @brief Constructs a `SmartVector` with the specified variadic integral dimension extents.
                 * @tparam Dims Non-empty parameter pack of integral dimension types.
                 * @param dims Extent along each dimension.
                 */
                template<typename... Dims,
                         typename = std::enable_if_t<
                             ( sizeof...( Dims ) > 0 )
                             && ( std::is_integral_v<Dims> && ... )>>
                explicit SmartVector( Dims... dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims... );
                }

                /**
                 * @brief Constructs a `SmartVector` with the specified shape vector.
                 * @param shape Vector of dimension extents.
                 */
                explicit SmartVector( std::vector<size_t> shape ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( std::move( shape ) );
                }

                /**
                 * @brief Constructs a `SmartVector` with dimensions given by a braced initializer list.
                 * @param shape Initializer list of dimension extents.
                 */
                SmartVector( std::initializer_list<size_t> shape ) :
                    SmartVector<T>( std::vector<size_t>( shape ) ) {}

                /**
                 * @brief Deep-copy constructor from another `SmartVector<T>`.
                 * @param other Source vector to copy.
                 */
                SmartVector( const SmartVector<T>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                /**
                 * @brief Deep-copy constructor from a fixed-rank `SmartArray<N, T>`.
                 * @tparam N Compile-time rank of the source `SmartArray`.
                 * @param other Source array to copy.
                 */
                template<size_t N>
                SmartVector( const SmartArray<N, T>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                /**
                 * @brief Deep-copy constructor from a fixed-rank `SmartArrayView<N, U>` (mutable or const).
                 * @tparam N Compile-time rank of the source `SmartArrayView`.
                 * @tparam U View element type (`T` or `const T`).
                 * @param other Source view to materialize.
                 */
                template<size_t N, typename U,
                         typename = std::enable_if_t<
                             std::is_same_v<std::remove_const_t<U>, T>>>
                SmartVector( const SmartArrayView<N, U>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                /**
                 * @brief Deep-copy constructor from a `SmartVectorView<U>` (mutable or const).
                 * @tparam U View element type (`T` or `const T`).
                 * @param other Source view to materialize into an owning `SmartVector`.
                 */
                template<typename U,
                         typename = std::enable_if_t<
                             std::is_same_v<std::remove_const_t<U>, T>>>
                SmartVector( const SmartVectorView<U>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                /**
                 * @brief Default move constructor.
                 * @param other Source vector to move from.
                 */
                SmartVector( SmartVector<T>&& other ) noexcept = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Source vector passed by value.
                 * @return Reference to `*this`.
                 */
                SmartVector<T>& operator=( SmartVector<T> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Assigns elements from a flat `std::vector<T>`.
                 *
                 * If `this->size() != other.size()`, resizes `*this` to a 1-D
                 * shape `{other.size()}`; otherwise preserves the current shape
                 * and copies elements in row-major order.
                 *
                 * @param other Source flat vector.
                 * @return Reference to `*this`.
                 */
                SmartVector<T>& operator=( const std::vector<T>& other ) {
                    if (this->size() != other.size()) {
                        this->resize( other.size() );
                    }
                    details::iterate_into( other.begin(), other.end(),
                                            this->begin() );
                    return *this;
                }

                /**
                 * @brief Copies elements from the iterator range `[it1, it2)` into the start of this container in row-major order.
                 *
                 * If fewer than `size()` elements are provided, trailing elements in this container remain unchanged.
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
                SmartVector<T>& absorb( Iterator it1, Iterator it2 ) {
                    details::absorb_into( it1, it2, *this );
                    return *this;
                }

                /**
                 * @brief Bounds-checked mutable element access using a vector of indices.
                 * @param idx Zero-based indices matching `rank()`.
                 * @return Mutable reference to the element.
                 * @throws InvalidRank If `idx.size() != rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                T& at( const std::vector<size_t>& idx ) {
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked const element access using a vector of indices.
                 * @param idx Zero-based indices matching `rank()`.
                 * @return Const reference to the element.
                 * @throws InvalidRank If `idx.size() != rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                const T& at( const std::vector<size_t>& idx ) const {
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked mutable element access using an initializer list of indices.
                 * @param idx Zero-based indices matching `rank()`.
                 * @return Mutable reference to the element.
                 * @throws InvalidRank If `idx.size() != rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                T& at( std::initializer_list<size_t> idx ) {
                    return this->at( std::vector<size_t> { idx } );
                    // return _storage->data.at(
                    //     details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked const element access using an initializer list of indices.
                 * @param idx Zero-based indices matching `rank()`.
                 * @return Const reference to the element.
                 * @throws InvalidRank If `idx.size() != rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                const T& at( std::initializer_list<size_t> idx ) const {
                    return this->at( std::vector<size_t> { idx } );
                    // return _storage->data.at(
                    //     details::linear_index( idx, _shape, _strides ) );
                }

                // T& at( size_t idx ) { return this->at( vectorize( idx ) ); }

                // const T& at( size_t idx ) const {
                //     return this->at( vectorize( idx ) );
                // }

                /**
                 * @brief Bounds-checked mutable element access using variadic integral indices.
                 * @tparam Indices Integral index types.
                 * @param indices Zero-based index along each dimension.
                 * @return Mutable reference to the element.
                 * @throws InvalidRank If the number of indices does not match `rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                template<typename... Indices,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Indices> && ... )>>
                T& at( Indices... indices ) {
                    std::array<size_t, sizeof...( Indices )> idx {
                        static_cast<size_t>( indices )...
                    };
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Bounds-checked const element access using variadic integral indices.
                 * @tparam Indices Integral index types.
                 * @param indices Zero-based index along each dimension.
                 * @return Const reference to the element.
                 * @throws InvalidRank If the number of indices does not match `rank()`.
                 * @throws IndexOutOfRange If any index is out of bounds.
                 */
                template<typename... Indices,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Indices> && ... )>>
                const T& at( Indices... indices ) const {
                    std::array<size_t, sizeof...( Indices )> idx {
                        static_cast<size_t>( indices )...
                    };
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                /**
                 * @brief Returns a mutable reference to the last element in row-major order.
                 * @return Mutable reference to the last element.
                 */
                T& back() { return *( this->rbegin() ); }

                /**
                 * @brief Returns a const reference to the last element in row-major order.
                 * @return Const reference to the last element.
                 */
                const T& back() const { return *( this->rbegin() ); }

                /**
                 * @brief Resets the container to an empty, rank-0 state with fresh storage.
                 * @return Reference to `*this`.
                 */
                SmartVector<T>& clear() {
                    _storage = std::make_shared<details::_ndstorage<T>>();
                    _shape.clear();
                    _strides.clear();
                    return *this;
                }

                /**
                 * @brief Deep-copies shape and element values from another array or view container.
                 * @tparam FromType Source array or view type.
                 * @param other Source container to copy from.
                 */
                template<typename FromType>
                void copy( const FromType& other ) {
                    details::copy_to( other, *this );
                }

                /**
                 * @brief Returns a mutable pointer to the contiguous flat backing buffer.
                 * @return Pointer to the first element in row-major storage.
                 */
                T *data() { return _storage->data.data(); }

                /**
                 * @brief Returns a const pointer to the contiguous flat backing buffer.
                 * @return Const pointer to the first element in row-major storage.
                 */
                const T *data() const { return _storage->data.data(); }

                /**
                 * @brief Returns the extent along dimension `n`.
                 * @param n Zero-based dimension index (`n < rank()`).
                 * @return Size of dimension `n`.
                 */
                size_t dim( size_t n ) const {
                    assert( n < rank() );
                    return _shape[ n ];
                }

                /**
                 * @brief Checks whether the container holds zero elements.
                 * @return `true` if `size() == 0`.
                 */
                bool empty() const { return ( this->size() == 0 ); }

                /**
                 * @brief Fills every element with `val` (alias for `set(val)`).
                 * @param val Scalar value to assign.
                 * @return Reference to `*this`.
                 */
                SmartVector<T>& fill( const T& val ) {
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
                 * @brief Returns a mutable reference to the first element in row-major order.
                 * @return Mutable reference to the first element.
                 */
                T& front() { return *( this->begin() ); }

                /**
                 * @brief Returns a const reference to the first element in row-major order.
                 * @return Const reference to the first element.
                 */
                const T& front() const { return *( this->begin() ); }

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
                 * @brief Returns all valid multi-dimensional index tuples in row-major order.
                 * @return Vector of `shape_type` index tuples covering every element.
                 */
                std::vector<shape_type> indices() const {
                    return details::indices( *this );
                }

                /**
                 * @brief Slices dimension `0` at index `ind`, returning a view with rank reduced by 1.
                 * @param ind Fixed coordinate along dimension `0`.
                 * @return `SmartVectorView<T>` referencing the selected hyperplane.
                 * @throws DimensionOutOfRange If `rank() == 0`.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                SmartVectorView<T> operator[]( size_t ind ) {
                    return this->slice( 0, ind );
                }

                /**
                 * @brief Slices dimension `0` at index `ind`, returning a read-only view with rank reduced by 1.
                 * @param ind Fixed coordinate along dimension `0`.
                 * @return `SmartVectorView<const T>` referencing the selected hyperplane.
                 * @throws DimensionOutOfRange If `rank() == 0`.
                 * @throws IndexOutOfRange If `ind >= dim(0)`.
                 */
                SmartVectorView<const T> operator[]( size_t ind ) const {
                    return this->slice( 0, ind );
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
                 * @brief Returns the current runtime rank (number of dimensions).
                 * @return Number of dimensions.
                 */
                size_t rank() const { return _shape.size(); }

                /**
                 * @brief Indicates whether the rank of this container can change at runtime.
                 * @return Always `true` for `SmartVector`.
                 */
                bool rank_mutable() const { return true; }

                /**
                 * @brief Resizes/reshapes the container to the specified variadic integral dimensions.
                 * @tparam Dims Integral dimension types.
                 * @param dims New extents along each dimension.
                 * @return Reference to `*this`.
                 */
                template<typename... Dims,
                         typename = std::enable_if_t<
                             ( std::is_integral_v<Dims> && ... )>>
                SmartVector<T>& resize( Dims... dims ) {
                    return this->resize( std::vector<size_t> {
                        static_cast<size_t>( dims )... } );
                }

                /**
                 * @brief Resizes or reshapes the container to the given `shape`.
                 *
                 * If the total element count is unchanged, existing storage and
                 * element values are preserved; otherwise a new value-initialized
                 * storage buffer is allocated so existing views remain valid.
                 * Passing an empty shape clears the container to rank 0.
                 *
                 * @param shape Vector of new dimension extents.
                 * @return Reference to `*this`.
                 */
                SmartVector<T>& resize( std::vector<size_t> shape ) {
                    if (shape.empty()) {
                        _shape.clear();
                        _strides.clear();
                        _storage = std::make_shared<details::_ndstorage<T>>();
                    } else if (_shape != shape || !_storage) {
                        size_t oldsize = this->size();
                        _shape         = std::move( shape );
                        details::compute_strides( _shape, _strides );
                        size_t total = details::total_size( _shape );
                        if (!_storage || total != oldsize) {
                            _storage
                                = std::make_shared<details::_ndstorage<T>>();
                            _storage->data.resize( total );
                        }
                    }

                    return *this;
                }

                /**
                 * @brief Resizes or reshapes the container to the extents in `shape`.
                 * @param shape Initializer list of new dimension extents.
                 * @return Reference to `*this`.
                 */
                SmartVector<T>& resize( std::initializer_list<size_t> shape ) {
                    return this->resize( std::vector<size_t>( shape ) );
                }

                /**
                 * @brief Resizes or reshapes the container to the extents in a fixed-size `std::array`.
                 * @tparam N Number of dimensions in `shape`.
                 * @param shape Fixed-size array of new dimension extents.
                 * @return Reference to `*this`.
                 */
                template<size_t N>
                SmartVector<T>& resize( const std::array<size_t, N>& shape ) {
                    return this->resize(
                        std::vector<size_t>( shape.begin(), shape.end() ) );
                }

                /**
                 * @brief Checks whether this container has the same rank and extents as another container or view.
                 * @tparam ContainerB Other multidimensional array or view type.
                 * @param b Container to compare shapes with.
                 * @return `true` if both have identical rank and extents.
                 */
                template<typename ContainerB>
                bool same_shape_as( const ContainerB& b ) const {
                    return details::same_shape( *this, b );
                }

                /**
                 * @brief Sets all elements of the container to `val`.
                 * @param val Scalar value to assign.
                 * @return Reference to `*this`.
                 */
                SmartVector<T>& set( const T& val ) {
                    std::fill( begin(), end(), val );
                    return *this;
                }

                /**
                 * @brief Populates the container from a flat vector of values in row-major order.
                 * @param vals Flat vector of values matching `size()`.
                 * @return Reference to `*this`.
                 * @throws ShapesDoNotMatch If `vals.size() != size()`.
                 */
                SmartVector<T>& set( const std::vector<T>& vals ) {
                    details::deal_into( vals, *this );
                    return *this;
                }

                /**
                 * @brief Sets every element to its default-constructed zero value (`T{}`).
                 * @return Reference to `*this`.
                 */
                SmartVector<T>& zero() { return this->set( T {} ); }

                /**
                 * @brief Returns the vector of dimension extents.
                 * @return Const reference to the shape vector.
                 */
                const std::vector<size_t>& shape() const { return _shape; }

                /**
                 * @brief Returns the total number of elements stored in the container.
                 * @return Total element count.
                 */
                size_t size() const {
                    return _storage ? _storage->data.size() : 0;
                }

                /**
                 * @brief Creates a zero-copy view by fixing dimension `dim` to `fixed_index`.
                 * @param dim Zero-based dimension to slice along.
                 * @param fixed_index Fixed coordinate along `dim`.
                 * @return `SmartVectorView<T>` with `dim` removed, sharing the underlying storage.
                 * @throws DimensionOutOfRange If `dim >= rank()`.
                 * @throws IndexOutOfRange If `fixed_index >= shape()[dim]`.
                 */
                SmartVectorView<T> slice( size_t dim, size_t fixed_index ) {
                    if (dim >= rank()) {
                        throw DimensionOutOfRange(
                            "Dimension too high to slice" );
                    }

                    if (fixed_index >= _shape[ dim ]) {
                        throw IndexOutOfRange();
                    }

                    std::vector<size_t> shape;
                    std::vector<size_t> strides;

                    shape.reserve( rank() - 1 );
                    strides.reserve( rank() - 1 );

                    for (size_t i = 0; i < rank(); ++i) {
                        if (i != dim) {
                            shape.push_back( _shape[ i ] );
                            strides.push_back( _strides[ i ] );
                        }
                    }

                    return SmartVectorView<T>(
                        _storage, fixed_index * _strides[ dim ],
                        std::move( shape ), std::move( strides ) );
                }

                /**
                 * @brief Creates a zero-copy read-only view by fixing dimension `dim` to `fixed_index`.
                 * @param dim Zero-based dimension to slice along.
                 * @param fixed_index Fixed coordinate along `dim`.
                 * @return `SmartVectorView<const T>` with `dim` removed, sharing the underlying storage.
                 * @throws DimensionOutOfRange If `dim >= rank()`.
                 * @throws IndexOutOfRange If `fixed_index >= shape()[dim]`.
                 */
                SmartVectorView<const T> slice( size_t dim,
                                                size_t fixed_index ) const {
                    if (dim >= rank()) {
                        throw DimensionOutOfRange(
                            "Dimension too high to slice" );
                    }

                    if (fixed_index >= _shape[ dim ]) {
                        throw IndexOutOfRange();
                    }

                    std::vector<size_t> shape;
                    std::vector<size_t> strides;

                    shape.reserve( rank() - 1 );
                    strides.reserve( rank() - 1 );

                    for (size_t i = 0; i < rank(); ++i) {
                        if (i != dim) {
                            shape.push_back( _shape[ i ] );
                            strides.push_back( _strides[ i ] );
                        }
                    }

                    return SmartVectorView<const T>(
                        _storage, fixed_index * _strides[ dim ],
                        std::move( shape ), std::move( strides ) );
                }

                /**
                 * @brief Returns a copy with all singleton (size-1) dimensions removed.
                 *
                 * If all dimensions have extent `1` and the container is
                 * non-empty, the returned `SmartVector` retains a single
                 * dimension of extent `1`.
                 *
                 * @return New `SmartVector<T>` containing the same elements with singleton dimensions removed.
                 */
                SmartVector<T> squeeze() const {
                    shape_type new_shape;
                    for (auto d : this->shape()) {
                        if (d != 1) {
                            new_shape.push_back( d );
                        }
                    }
                    if (new_shape.empty() && !this->empty()) {
                        new_shape.push_back( 1 );
                    }
                    SmartVector<T> squeezed;
                    squeezed.resize( std::move( new_shape ) );
                    details::iterate_into( this->begin(), this->end(),
                                           squeezed.begin() );
                    return squeezed;
                }

                /**
                 * @brief Exchanges the storage, shape, and strides of two `SmartVector` instances.
                 * @param a First vector.
                 * @param b Second vector.
                 */
                friend void swap( SmartVector<T>& a,
                                  SmartVector<T>& b ) noexcept {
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

                /** @brief Returns a const reverse past-the-end iterator. @return End reverse iterator. */
                const_reverse_iterator rend() const {
                    return _storage->data.rend();
                }

                /** @brief Returns a const reverse past-the-end iterator. @return End const reverse iterator. */
                const_reverse_iterator crend() const {
                    return _storage->data.crend();
                }

            private:
                std::shared_ptr<details::_ndstorage<T>> _storage;

                std::vector<size_t> _shape;
                std::vector<size_t> _strides;
        };
    }  // namespace arrays
}  // namespace NCPA

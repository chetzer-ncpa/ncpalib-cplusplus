/**
 * @file NCPA/arrays/SmartViewIterator.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Random-access iterator for strided multidimensional array views.
 *
 * Defines `NCPA::arrays::SmartViewIterator`, a random-access iterator that
 * traverses strided slices of shared multidimensional array storage in
 * logical row-major order.
 *
 * @code{.cpp}
 * #include "NCPA/arrays.hpp"
 * #include <numeric>
 *
 * NCPA::arrays::SmartArray<2, double> mat( 3, 4 );
 * mat.fill( 2.0 );
 * auto col = mat.slice( 1, 2 );
 * double sum = std::accumulate( col.begin(), col.end(), 0.0 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays/declarations.hpp"
#include "NCPA/arrays/details.hpp"

#include <cassert>
#include <cstddef>
#include <iterator>
#include <memory>
#include <type_traits>
#include <utility>

namespace NCPA {
    namespace arrays {
        /**
         * @brief Random-access iterator over a strided multidimensional array view.
         *
         * Iterates across elements of a `SmartArrayView` or `SmartVectorView`
         * in logical row-major order, mapping each linear position to its
         * underlying storage index using the view's offset, shape, and strides.
         *
         * @tparam T Element type (`const`-qualified for const iterators).
         * @tparam ShapeContainer Container type storing the view's shape and strides (e.g., `std::array<size_t, N>` or `std::vector<size_t>`).
         */
        template<typename T, typename ShapeContainer>
        class SmartViewIterator {
            public:
                /** @brief Iterator category tag (`std::random_access_iterator_tag`). */
                using iterator_category = std::random_access_iterator_tag;
                /** @brief Unqualified element value type. */
                using value_type        = std::remove_const_t<T>;
                /** @brief Signed distance type between iterators. */
                using difference_type   = std::ptrdiff_t;
                /** @brief Pointer to the referenced element type. */
                using pointer           = T *;
                /** @brief Reference to the referenced element type. */
                using reference         = T&;
                using pointer_t [[deprecated( "Use pointer" )]]     = pointer;
                using reference_t [[deprecated( "Use reference" )]] = reference;

                template<typename, typename>
                friend class SmartViewIterator;

                /**
                 * @brief Default-constructs a singular (unattached) iterator.
                 */
                SmartViewIterator() = default;

                /**
                 * @brief Constructs an iterator bound to shared storage at a given linear position.
                 * @param storage Shared pointer to the backing flat storage buffer.
                 * @param offset Starting element offset within the backing buffer.
                 * @param shape Logical extents of the view along each dimension.
                 * @param strides Element strides of the view along each dimension.
                 * @param linear_pos Initial logical linear position within the view.
                 */
                SmartViewIterator(
                    std::shared_ptr<details::_ndstorage<std::remove_const_t<T>>>
                        storage,
                    size_t offset, ShapeContainer shape,
                    ShapeContainer strides, size_t linear_pos )
                    noexcept(
                        std::is_nothrow_move_constructible_v<ShapeContainer> ) :
                    _storage( std::move( storage ) ),
                    _offset( offset ),
                    _shape( std::move( shape ) ),
                    _strides( std::move( strides ) ),
                    _linear_pos( linear_pos ) {}

                /**
                 * @brief Converting constructor from a mutable iterator to a const iterator.
                 * @tparam U Non-const element type matching `std::remove_const_t<T>`.
                 * @param other Mutable iterator to convert from.
                 */
                template<typename U,
                         typename = std::enable_if_t<
                             std::is_const_v<T>
                             && std::is_same_v<std::remove_const_t<T>, U>>>
                SmartViewIterator(
                    const SmartViewIterator<U, ShapeContainer>& other )
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) :
                    _storage( other._storage ),
                    _offset( other._offset ),
                    _shape( other._shape ),
                    _strides( other._strides ),
                    _linear_pos( other._linear_pos ) {}

                /**
                 * @brief Dereferences the iterator to access the current element.
                 * @return Reference to the element at the current linear position.
                 */
                reference operator*() const {
                    return _storage->data[ storage_index() ];
                }

                /**
                 * @brief Returns a pointer to the current element.
                 * @return Pointer to the element at the current linear position.
                 */
                pointer operator->() const {
                    return &_storage->data[ storage_index() ];
                }

                /**
                 * @brief Pre-increment operator; advances the iterator by one element.
                 * @return Reference to `*this`.
                 */
                SmartViewIterator& operator++() noexcept {
                    ++_linear_pos;
                    return *this;
                }

                /**
                 * @brief Post-increment operator; advances the iterator and returns its previous state.
                 * @return Copy of the iterator prior to incrementing.
                 */
                SmartViewIterator operator++( int )
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    SmartViewIterator tmp( *this );
                    ++( *this );
                    return tmp;
                }

                /**
                 * @brief Pre-decrement operator; moves the iterator back by one element.
                 * @return Reference to `*this`.
                 */
                SmartViewIterator& operator--() noexcept {
                    --_linear_pos;
                    return *this;
                }

                /**
                 * @brief Post-decrement operator; moves the iterator back and returns its previous state.
                 * @return Copy of the iterator prior to decrementing.
                 */
                SmartViewIterator operator--( int )
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    SmartViewIterator tmp( *this );
                    --( *this );
                    return tmp;
                }

                /**
                 * @brief Equality comparison between iterators over the same view.
                 * @tparam U Element type (const or non-const) of the right-hand iterator.
                 * @param rhs Right-hand iterator.
                 * @return `true` if both iterators refer to the same storage, offset, and linear position.
                 */
                template<typename U>
                bool operator==(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    return _storage.get() == rhs._storage.get()
                        && _offset == rhs._offset
                        && _linear_pos == rhs._linear_pos;
                }

                /**
                 * @brief Inequality comparison between iterators over the same view.
                 * @tparam U Element type (const or non-const) of the right-hand iterator.
                 * @param rhs Right-hand iterator.
                 * @return `true` if `!(*this == rhs)`.
                 */
                template<typename U>
                bool operator!=(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    return !( *this == rhs );
                }

                /**
                 * @brief Less-than ordering comparison based on logical linear position.
                 * @tparam U Element type (const or non-const) of the right-hand iterator.
                 * @param rhs Right-hand iterator referring to the same storage.
                 * @return `true` if this iterator precedes `rhs`.
                 */
                template<typename U>
                bool operator<(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    assert( _storage.get() == rhs._storage.get() );
                    return _linear_pos < rhs._linear_pos;
                }

                /**
                 * @brief Greater-than ordering comparison based on logical linear position.
                 * @tparam U Element type (const or non-const) of the right-hand iterator.
                 * @param rhs Right-hand iterator referring to the same storage.
                 * @return `true` if this iterator follows `rhs`.
                 */
                template<typename U>
                bool operator>(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    assert( _storage.get() == rhs._storage.get() );
                    return rhs < *this;
                }

                /**
                 * @brief Less-than-or-equal ordering comparison based on logical linear position.
                 * @tparam U Element type (const or non-const) of the right-hand iterator.
                 * @param rhs Right-hand iterator referring to the same storage.
                 * @return `true` if this iterator precedes or equals `rhs`.
                 */
                template<typename U>
                bool operator<=(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    assert( _storage.get() == rhs._storage.get() );
                    return !( rhs < *this );
                }

                /**
                 * @brief Greater-than-or-equal ordering comparison based on logical linear position.
                 * @tparam U Element type (const or non-const) of the right-hand iterator.
                 * @param rhs Right-hand iterator referring to the same storage.
                 * @return `true` if this iterator follows or equals `rhs`.
                 */
                template<typename U>
                bool operator>=(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    assert( _storage.get() == rhs._storage.get() );
                    return !( *this < rhs );
                }

                /**
                 * @brief Computes the signed distance in elements between two iterators.
                 * @tparam U Element type (const or non-const) of the right-hand iterator.
                 * @param rhs Right-hand iterator.
                 * @return Signed difference in linear positions (`*this - rhs`).
                 */
                template<typename U>
                difference_type operator-(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    return static_cast<difference_type>( _linear_pos )
                         - static_cast<difference_type>( rhs._linear_pos );
                }

                /**
                 * @brief Random-access subscript operator relative to the current position.
                 * @param n Signed offset from the current position.
                 * @return Reference to the element at `*this + n`.
                 */
                reference operator[]( difference_type n ) const {
                    return *( *this + n );
                }

                /**
                 * @brief Advances the iterator in-place by `n` positions.
                 * @param n Signed offset to add.
                 * @return Reference to `*this`.
                 */
                SmartViewIterator& operator+=( difference_type n ) noexcept {
                    _linear_pos = static_cast<size_t>(
                        static_cast<difference_type>( _linear_pos ) + n );
                    return *this;
                }

                /**
                 * @brief Retreats the iterator in-place by `n` positions.
                 * @param n Signed offset to subtract.
                 * @return Reference to `*this`.
                 */
                SmartViewIterator& operator-=( difference_type n ) noexcept {
                    _linear_pos = static_cast<size_t>(
                        static_cast<difference_type>( _linear_pos ) - n );
                    return *this;
                }

                /**
                 * @brief Returns a copy of this iterator advanced by `n` positions.
                 * @param n Signed offset to add.
                 * @return Iterator positioned at `*this + n`.
                 */
                SmartViewIterator operator+( difference_type n ) const
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    SmartViewIterator tmp( *this );
                    tmp += n;
                    return tmp;
                }

                /**
                 * @brief Commutative offset addition (`n + it`).
                 * @param n Signed offset to add.
                 * @param it Base iterator.
                 * @return Iterator positioned at `it + n`.
                 */
                friend SmartViewIterator operator+(
                    difference_type n, const SmartViewIterator& it )
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    return it + n;
                }

                /**
                 * @brief Returns a copy of this iterator retreated by `n` positions.
                 * @param n Signed offset to subtract.
                 * @return Iterator positioned at `*this - n`.
                 */
                SmartViewIterator operator-( difference_type n ) const
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    SmartViewIterator tmp( *this );
                    tmp -= n;
                    return tmp;
                }

            private:
                std::shared_ptr<details::_ndstorage<std::remove_const_t<T>>>
                    _storage;

                size_t _offset = 0;
                ShapeContainer _shape {};
                ShapeContainer _strides {};
                size_t _linear_pos = 0;

                size_t storage_index() const {
                    return details::storage_index( _linear_pos, _offset,
                                                   _shape, _strides );
                }
        };
    }  // namespace arrays
}  // namespace NCPA
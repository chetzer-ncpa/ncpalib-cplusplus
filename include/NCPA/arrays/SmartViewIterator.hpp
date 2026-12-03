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
        template<typename T, typename ShapeContainer>
        class SmartViewIterator {
            public:
                using iterator_category = std::random_access_iterator_tag;
                using value_type        = std::remove_const_t<T>;
                using difference_type   = std::ptrdiff_t;
                using pointer           = T *;
                using reference         = T&;
                using pointer_t [[deprecated( "Use pointer" )]]     = pointer;
                using reference_t [[deprecated( "Use reference" )]] = reference;

                template<typename, typename>
                friend class SmartViewIterator;

                SmartViewIterator() = default;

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

                reference operator*() const {
                    return _storage->data[ storage_index() ];
                }

                pointer operator->() const {
                    return &_storage->data[ storage_index() ];
                }

                SmartViewIterator& operator++() noexcept {
                    ++_linear_pos;
                    return *this;
                }

                SmartViewIterator operator++( int )
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    SmartViewIterator tmp( *this );
                    ++( *this );
                    return tmp;
                }

                SmartViewIterator& operator--() noexcept {
                    --_linear_pos;
                    return *this;
                }

                SmartViewIterator operator--( int )
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    SmartViewIterator tmp( *this );
                    --( *this );
                    return tmp;
                }

                template<typename U>
                bool operator==(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    return _storage.get() == rhs._storage.get()
                        && _offset == rhs._offset
                        && _linear_pos == rhs._linear_pos;
                }

                template<typename U>
                bool operator!=(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    return !( *this == rhs );
                }

                template<typename U>
                bool operator<(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    assert( _storage.get() == rhs._storage.get() );
                    return _linear_pos < rhs._linear_pos;
                }

                template<typename U>
                bool operator>(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    assert( _storage.get() == rhs._storage.get() );
                    return rhs < *this;
                }

                template<typename U>
                bool operator<=(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    assert( _storage.get() == rhs._storage.get() );
                    return !( rhs < *this );
                }

                template<typename U>
                bool operator>=(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    assert( _storage.get() == rhs._storage.get() );
                    return !( *this < rhs );
                }

                template<typename U>
                difference_type operator-(
                    const SmartViewIterator<U, ShapeContainer>& rhs )
                    const noexcept {
                    return static_cast<difference_type>( _linear_pos )
                         - static_cast<difference_type>( rhs._linear_pos );
                }

                reference operator[]( difference_type n ) const {
                    return *( *this + n );
                }

                SmartViewIterator& operator+=( difference_type n ) noexcept {
                    _linear_pos = static_cast<size_t>(
                        static_cast<difference_type>( _linear_pos ) + n );
                    return *this;
                }

                SmartViewIterator& operator-=( difference_type n ) noexcept {
                    _linear_pos = static_cast<size_t>(
                        static_cast<difference_type>( _linear_pos ) - n );
                    return *this;
                }

                SmartViewIterator operator+( difference_type n ) const
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    SmartViewIterator tmp( *this );
                    tmp += n;
                    return tmp;
                }

                friend SmartViewIterator operator+(
                    difference_type n, const SmartViewIterator& it )
                    noexcept(
                        std::is_nothrow_copy_constructible_v<ShapeContainer> ) {
                    return it + n;
                }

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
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
        template<size_t N, typename T>
        class SmartArray {
            public:
                using size_type        = std::size_t;
                using difference_type  = std::ptrdiff_t;
                using reference        = T&;
                using const_reference  = const T&;
                using pointer          = T *;
                using const_pointer    = const T *;
                using shape_type       = std::array<size_t, N>;
                using iterator         = typename std::vector<T>::iterator;
                using const_iterator   = typename std::vector<T>::const_iterator;
                using reverse_iterator = typename std::vector<T>::reverse_iterator;
                using const_reverse_iterator
                    = typename std::vector<T>::const_reverse_iterator;
                using value_type = T;

                SmartArray() :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {}

                template<typename... Dims,
                         typename = std::enable_if_t<
                             ( sizeof...( Dims ) > 0 )
                             && ( std::is_integral_v<Dims> && ... )>>
                explicit SmartArray( Dims... dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims... );
                }

                explicit SmartArray( const std::vector<size_t>& dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims );
                }

                explicit SmartArray( const std::array<size_t, N>& dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims );
                }

                SmartArray( std::initializer_list<size_t> dims ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->resize( dims );
                }

                SmartArray( const SmartArray<N, T>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                SmartArray( const SmartArrayView<N, T>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                SmartArray( const SmartVector<T>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                SmartArray( const SmartVectorView<T>& other ) :
                    _storage( std::make_shared<details::_ndstorage<T>>() ) {
                    this->copy( other );
                }

                SmartArray( SmartArray<N, T>&& other ) noexcept = default;

                SmartArray<N, T>& operator=( SmartArray<N, T> other ) {
                    swap( *this, other );
                    return *this;
                }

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

                template<typename IntType>
                T& at( const std::vector<IntType>& idx ) {
                    if (idx.size() != rank()) {
                        throw InvalidRank(
                            "Array rank does not match number of indices" );
                    }
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                template<typename IntType>
                const T& at( const std::vector<IntType>& idx ) const {
                    if (idx.size() != rank()) {
                        throw InvalidRank(
                            "Array rank does not match number of indices" );
                    }
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                template<typename IntType>
                T& at( const std::array<IntType, N>& idx ) {
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                template<typename IntType>
                const T& at( const std::array<IntType, N>& idx ) const {
                    return _storage->data.at(
                        details::linear_index( idx, _shape, _strides ) );
                }

                SmartArray<N, T>& clear() {
                    _storage = std::make_shared<details::_ndstorage<T>>();
                    _shape.fill( 0 );
                    _strides.fill( 0 );
                    return *this;
                }

                template<typename FromType>
                void copy( const FromType& other ) {
                    details::copy_to( other, *this );
                }

                size_t dim( size_t n ) const {
                    assert( n < rank() );
                    return _shape[ n ];
                }

                bool empty() const { return ( this->size() == 0 ); }

                SmartArray<N, T>& fill( const T& val ) {
                    return this->set( val );
                }

                std::vector<T> flatten() const {
                    return _storage ? _storage->data : std::vector<T> {};
                }

                template<typename... Indices>
                T get( Indices... indices ) const {
                    return this->at( indices... );
                }

                std::vector<shape_type> indices() const {
                    return details::indices( *this );
                }

                template<size_t M = N>
                std::enable_if_t<( M > 1 ), SmartArrayView<N - 1, T>>
                    operator[]( size_t ind ) {
                    return this->slice( 0, ind );
                }

                template<size_t M = N>
                std::enable_if_t<M == 1, T&> operator[]( size_t ind ) {
                    return this->at( ind );
                }

                template<size_t M = N>
                std::enable_if_t<M == 1, const T&> operator[](
                    size_t ind ) const {
                    return this->at( ind );
                }

                template<typename... Indices>
                T& operator()( Indices... indices ) {
                    return this->at( indices... );
                }

                template<typename... Indices>
                const T& operator()( Indices... indices ) const {
                    return this->at( indices... );
                }

                size_t rank() const { return N; }

                bool rank_mutable() const { return false; }

                template<typename... Dims>
                SmartArray<N, T>& reshape( Dims... dims ) {
                    return this->resize( dims... );
                }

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

                template<typename ContainerB>
                bool same_shape_as( const ContainerB& b ) const {
                    return details::same_shape( *this, b );
                }

                SmartArray<N, T>& set( const T& val ) {
                    if (this->size() > 0) {
                        std::fill( begin(), end(), val );
                    }
                    return *this;
                }

                SmartArray<N, T>& set( const std::vector<T>& vals ) {
                    details::deal_into( vals, *this );
                    return *this;
                }

                SmartArray<N, T>& zero() { return this->set( T {} ); }

                const std::array<size_t, N>& shape() const { return _shape; }

                size_t size() const {
                    return ( _storage ? _storage->data.size() : 0 );
                }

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

                friend void swap( SmartArray<N, T>& a,
                                  SmartArray<N, T>& b ) noexcept {
                    using std::swap;
                    swap( a._storage, b._storage );
                    swap( a._shape, b._shape );
                    swap( a._strides, b._strides );
                }

                // iterators here
                iterator begin() { return _storage->data.begin(); }

                const_iterator begin() const { return _storage->data.begin(); }

                const_iterator cbegin() const {
                    return _storage->data.cbegin();
                }

                iterator end() { return _storage->data.end(); }

                const_iterator end() const { return _storage->data.end(); }

                const_iterator cend() const { return _storage->data.cend(); }

                reverse_iterator rbegin() { return _storage->data.rbegin(); }

                const_reverse_iterator rbegin() const {
                    return _storage->data.rbegin();
                }

                const_reverse_iterator crbegin() const {
                    return _storage->data.crbegin();
                }

                reverse_iterator rend() { return _storage->data.rend(); }

                const_reverse_iterator rend() const {
                    return _storage->data.rend();
                }

                const_reverse_iterator crend() const {
                    return _storage->data.crend();
                }


            private:
                friend class SmartArrayView<N, T>;

                std::shared_ptr<details::_ndstorage<T>> _storage;

                shape_type _shape {};
                shape_type _strides {};
        };

        template<size_t N, typename T>
        class SmartArrayView {
            public:
                using size_type       = std::size_t;
                using difference_type = std::ptrdiff_t;
                using reference       = T&;
                using const_reference = const T&;
                using pointer         = T *;
                using const_pointer   = const T *;
                using shape_type      = std::array<size_t, N>;
                using iterator        = SmartViewIterator<T, shape_type>;
                using const_iterator  = SmartViewIterator<const T, shape_type>;
                using reverse_iterator = std::reverse_iterator<iterator>;
                using const_reverse_iterator
                    = std::reverse_iterator<const_iterator>;
                using value_type = T;

                SmartArrayView(
                    std::shared_ptr<details::_ndstorage<T>> storage,
                    size_t offset, const std::array<size_t, N>& shape,
                    const std::array<size_t, N>& strides ) :
                    _storage( std::move( storage ) ),
                    _offset( offset ),
                    _shape( shape ),
                    _strides( strides ) {}

                SmartArrayView( const SmartArrayView<N, T>& other ) = default;
                SmartArrayView( SmartArrayView<N, T>&& other ) noexcept
                    = default;

                SmartArrayView<N, T>& operator=( SmartArrayView<N, T> other ) {
                    swap( *this, other );
                    return *this;
                }

                SmartArrayView<N, T>& operator=(
                    const std::vector<T>& other ) {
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

                SmartArrayView<N, T>& clear() {
                    return _storage ? this->zero() : *this;
                }

                size_t dim( size_t n ) const {
                    assert( n < rank() );
                    return _shape[ n ];
                }

                bool empty() const { return ( this->size() == 0 ); }

                SmartArrayView<N, T>& fill( const T& val ) {
                    return this->set( val );
                }

                template<typename... Indices>
                T get( Indices... indices ) const {
                    return this->at( indices... );
                }

                std::vector<shape_type> indices() const {
                    return details::indices( *this );
                }

                template<size_t M = N>
                std::enable_if_t<( M > 1 ), SmartArrayView<N - 1, T>>
                    operator[]( size_t ind ) {
                    return this->slice( 0, ind );
                }

                template<size_t M = N>
                std::enable_if_t<M == 1, T&> operator[]( size_t i ) {
                    return this->at( i );
                }

                template<size_t M = N>
                std::enable_if_t<M == 1, const T&> operator[](
                    size_t i ) const {
                    return this->at( i );
                }

                template<typename... Indices>
                T& operator()( Indices... indices ) {
                    return this->at( indices... );
                }

                template<typename... Indices>
                const T& operator()( Indices... indices ) const {
                    return this->at( indices... );
                }

                size_t rank() const { return N; }

                bool rank_mutable() const { return false; }

                template<typename ContainerB>
                bool same_shape_as( const ContainerB& b ) const {
                    return details::same_shape( *this, b );
                }

                SmartArrayView<N, T>& set( const T& val ) {
                    std::fill( begin(), end(), val );
                    return *this;
                }

                SmartArrayView<N, T>& set( const std::vector<T>& vals ) {
                    details::deal_into( vals, *this );
                    return *this;
                }

                SmartArrayView<N, T>& zero() { return this->set( T {} ); }

                const std::array<size_t, N>& shape() const { return _shape; }

                size_t size() const { return details::total_size( _shape ); }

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

                friend void swap( SmartArrayView<N, T>& a,
                                  SmartArrayView<N, T>& b ) noexcept {
                    using std::swap;
                    swap( a._storage, b._storage );
                    swap( a._shape, b._shape );
                    swap( a._strides, b._strides );
                    swap( a._offset, b._offset );
                }

                iterator begin() {
                    return iterator( _storage, _offset, _shape, _strides, 0 );
                }

                iterator end() {
                    return iterator( _storage, _offset, _shape, _strides,
                                     size() );
                }

                const_iterator begin() const {
                    return const_iterator( _storage, _offset, _shape, _strides,
                                           0 );
                }

                const_iterator end() const {
                    return const_iterator( _storage, _offset, _shape, _strides,
                                           size() );
                }

                const_iterator cbegin() const { return begin(); }

                const_iterator cend() const { return end(); }

                reverse_iterator rbegin() { return reverse_iterator( end() ); }

                reverse_iterator rend() { return reverse_iterator( begin() ); }

                const_reverse_iterator rbegin() const {
                    return const_reverse_iterator( end() );
                }

                const_reverse_iterator rend() const {
                    return const_reverse_iterator( begin() );
                }

                const_reverse_iterator crbegin() const {
                    return const_reverse_iterator( end() );
                }

                const_reverse_iterator crend() const {
                    return const_reverse_iterator( begin() );
                }


            private:
                std::shared_ptr<details::_ndstorage<T>> _storage;

                size_t _offset;

                std::array<size_t, N> _shape;
                std::array<size_t, N> _strides;
        };
    }  // namespace arrays
}  // namespace NCPA

#pragma once

#include "NCPA/arrays/declarations.hpp"
#include "NCPA/arrays/exceptions.hpp"
#include "NCPA/arrays/Odometer.hpp"

#include <algorithm>
#include <type_traits>
#include <vector>

namespace NCPA {
    namespace arrays {
        namespace details {


            template<typename T>
            struct _ndstorage {
                    std::vector<T> data;

                    void clear() { data.clear(); }

                    bool empty() const { return data.empty(); }
            };

            template<typename Shape>
            size_t total_size( const Shape& shape ) {
                if (shape.empty()) {
                    return 0;
                }
                size_t n = 1;
                for (size_t d : shape) {
                    n *= d;
                }
                return n;
            }

            template<typename Shape>
            void compute_strides( const Shape& shape, Shape& strides ) {
                strides = shape;
                if (shape.empty()) {
                    return;
                }
                strides[ shape.size() - 1 ] = 1;

                for (size_t i = shape.size() - 1; i-- > 0;) {
                    strides[ i ] = strides[ i + 1 ] * shape[ i + 1 ];
                }
            }

            template<typename ShapeA, typename ShapeB>
            size_t linear_index( const ShapeA& indices, const ShapeB& shape,
                                 const ShapeB& strides, size_t offset = 0 ) {
                size_t result = offset;

                if (indices.size() != shape.size()) {
                    throw InvalidRank( "wrong number of indices" );
                }

                for (size_t i = 0; i < shape.size(); ++i) {
                    if (indices[ i ] >= shape[ i ]) {
                        throw IndexOutOfRange();
                    }

                    result += indices[ i ] * strides[ i ];
                }

                return result;
            }

            template<typename Shape>
            size_t storage_index( size_t linear_pos, size_t offset,
                                  const Shape& shape, const Shape& strides ) {
                size_t idx = offset;
                size_t rem = linear_pos;

                for (size_t d = shape.size(); d-- > 0;) {
                    if (shape[ d ] == 0) {
                        throw IndexOutOfRange( "zero-sized dimension" );
                    }
                    size_t coord  = rem % shape[ d ];
                    rem          /= shape[ d ];

                    idx += coord * strides[ d ];
                }

                return idx;
            }

            template<typename Shape>
            [[deprecated( "unravel_index is deprecated and may be removed" )]]
            std::vector<size_t> unravel_index( size_t linear,
                                               const Shape& shape,
                                               const Shape& strides,
                                               size_t offset = 0 ) {
                if (linear < offset) {
                    throw std::out_of_range( "linear index before offset" );
                }

                linear -= offset;

                std::vector<size_t> indices( shape.size() );

                for (size_t i = 0; i < shape.size(); ++i) {
                    if (strides[ i ] == 0) {
                        throw std::out_of_range(
                            "zero stride in unravel_index" );
                    }
                    indices[ i ]  = linear / strides[ i ];
                    linear       %= strides[ i ];

                    if (indices[ i ] >= shape[ i ]) {
                        throw std::out_of_range( "invalid linear index" );
                    }
                }

                return indices;
            }

            template<typename ShapeIn, typename ShapeOut>
            void remove_dimension( const ShapeIn& shape,
                                   const ShapeIn& strides, size_t dim,
                                   ShapeOut& new_shape,
                                   ShapeOut& new_strides ) {
                if (dim >= shape.size()) {
                    throw DimensionOutOfRange( "dimension out of range" );
                }

                size_t out = 0;

                for (size_t i = 0; i < shape.size(); ++i) {
                    if (i == dim) continue;

                    new_shape[ out ]   = shape[ i ];
                    new_strides[ out ] = strides[ i ];
                    ++out;
                }
            }

            template<typename IteratorFrom, typename IteratorTo>
            void iterate_into( IteratorFrom abegin, IteratorFrom aend,
                               IteratorTo bbegin ) {
                std::copy( abegin, aend, bbegin );
            }

            template<typename ContainerA, typename ContainerB>
            void deal_into( const ContainerA& a, ContainerB& b ) {
                if (a.size() == b.size()) {
                    iterate_into( a.begin(), a.end(), b.begin() );
                    // auto ait = a.begin();
                    // auto bit = b.begin();
                    // while (ait != a.end() && bit != b.end()) {
                    //     *bit = *ait;
                    //     ++ait;
                    //     ++bit;
                    // }
                } else {
                    throw ShapesDoNotMatch(
                        "Cannot deal N-D containers of different sizes" );
                }
            }

            template<typename ContainerA, typename ContainerB>
            void copy_to( const ContainerA& a, ContainerB& b ) {
                if (a.rank() == b.rank() || b.rank_mutable()) {
                    b.resize( a.shape() );
                    deal_into( a, b );
                } else {
                    throw InvalidRank(
                        "Cannot copy N-D containers of different ranks" );
                }
            }

            template<typename ContainerA, typename ContainerB>
            bool same_shape( const ContainerA& a, const ContainerB& b ) {
                if (a.rank() != b.rank()) return false;
                for (size_t i = 0; i < a.rank(); ++i) {
                    if (a.dim( i ) != b.dim( i )) return false;
                }
                return true;
            }

            template<typename Container>
            std::vector<typename Container::shape_type> indices(
                const Container& c ) {
                using shape_t = typename Container::shape_type;
                std::vector<shape_t> out;
                const size_t total = c.size();
                if (total == 0) {
                    return out;
                }
                out.reserve( total );

                auto shape = c.shape();
                std::vector<size_t> limits( shape.begin(), shape.end() );
                Odometer odo;
                odo.set_limits( std::move( limits ) );
                while (odo) {
                    auto step = odo.tap();
                    if constexpr (std::is_same_v<shape_t,
                                                 std::vector<size_t>>) {
                        out.push_back( std::move( step ) );
                    } else {
                        shape_t idx {};
                        std::copy( step.begin(), step.end(), idx.begin() );
                        out.push_back( idx );
                    }
                }
                return out;
            }

            
        }  // namespace details
    }  // namespace arrays
}  // namespace NCPA

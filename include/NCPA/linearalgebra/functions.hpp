/**
 * @file functions.hpp
 * @brief Diagonal/coordinate indexing utilities for `NCPA::linear` matrices.
 */
#pragma once

#include "NCPA/linearalgebra/declarations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace NCPA {
    namespace linear {

        inline size_t matrix_diagonal_size( size_t rows, size_t columns,
                                            int diag = 0 ) {
            const std::ptrdiff_t ir      = static_cast<std::ptrdiff_t>( rows );
            const std::ptrdiff_t ic      = static_cast<std::ptrdiff_t>( columns );
            const std::ptrdiff_t d       = static_cast<std::ptrdiff_t>( diag );
            const std::ptrdiff_t diff    = ic - ir;
            const std::ptrdiff_t maxdiag = std::min( ic, ir );
            std::ptrdiff_t dsize         = 0;
            if (diff <= 0) {
                if (d < 0) {
                    dsize = maxdiag - std::max<std::ptrdiff_t>( diff - d, 0 );
                } else {
                    dsize = maxdiag - d;
                }
            } else {
                if (d <= 0) {
                    dsize = maxdiag + d;
                } else {
                    dsize = maxdiag - std::max<std::ptrdiff_t>( d - diff, 0 );
                }
            }
            return ( dsize > 0 ? static_cast<size_t>( dsize ) : 0 );
        }

        inline matrix_coordinate_t matrix_diagonal_start( int offset = 0 ) {
            matrix_coordinate_t coord;
            const std::ptrdiff_t off = static_cast<std::ptrdiff_t>( offset );
            if (off <= 0) {
                coord.row    = static_cast<size_t>( -off );
                coord.column = 0;
            } else {
                coord.row    = 0;
                coord.column = static_cast<size_t>( off );
            }
            return coord;
        }

        inline matrix_coordinate_t diag2rc( int diag, size_t element ) {
            matrix_coordinate_t coord  = matrix_diagonal_start( diag );
            coord.row                 += element;
            coord.column              += element;
            return coord;
        }

        inline void rc2diag( size_t r, size_t c, int& diag, size_t& element ) {
            const std::ptrdiff_t d
                = static_cast<std::ptrdiff_t>( c )
                - static_cast<std::ptrdiff_t>( r );
            diag    = static_cast<int>( d );
            element = ( d <= 0 ? c : r );
        }

        inline size_t rc2index( size_t r, size_t c, size_t /*rows*/,
                                size_t cols ) {
            return r * cols + c;
        }

    }  // namespace linear
}  // namespace NCPA

/**
 * @file NCPA/linearalgebra/functions.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Diagonal and row-column coordinate indexing utilities for `NCPA::linear` matrices.
 *
 * Provides inline helper functions to compute diagonal lengths, convert
 * between `(row, column)` and `(diagonal, element)` representations, and
 * map 2-D matrix indices into row-major linear offsets.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/functions.hpp"
 *
 * size_t len = NCPA::linear::matrix_diagonal_size( 5, 5, -1 ); // 4
 * auto rc    = NCPA::linear::diag2rc( 1, 2 );                  // (2, 3)
 * int diag = 0;
 * size_t idx = 0;
 * NCPA::linear::rc2diag( rc.row, rc.column, diag, idx );       // diag=1, idx=2
 * @endcode
 */
#pragma once

#include "NCPA/linearalgebra/declarations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace NCPA {
    namespace linear {

        /**
         * @brief Computes the number of elements on a given diagonal of a matrix.
         * @param rows Number of rows in the matrix.
         * @param columns Number of columns in the matrix.
         * @param diag Diagonal offset (0 = main diagonal, positive = superdiagonal, negative = subdiagonal).
         * @return Number of valid elements along the requested diagonal, or 0 if out of range.
         */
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

        /**
         * @brief Returns the starting `(row, column)` coordinate of a diagonal.
         * @param offset Diagonal offset (0 = main, positive = superdiagonal, negative = subdiagonal).
         * @return Starting `matrix_coordinate_t` at element 0 of the diagonal.
         */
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

        /**
         * @brief Converts a diagonal coordinate `(diag, element)` to a `(row, column)` coordinate.
         * @param diag Diagonal offset (0 = main, positive = superdiagonal, negative = subdiagonal).
         * @param element Zero-based index along the diagonal.
         * @return Corresponding `matrix_coordinate_t`.
         */
        inline matrix_coordinate_t diag2rc( int diag, size_t element ) {
            matrix_coordinate_t coord  = matrix_diagonal_start( diag );
            coord.row                 += element;
            coord.column              += element;
            return coord;
        }

        /**
         * @brief Converts a `(row, column)` coordinate to diagonal offset and index along that diagonal.
         * @param r Zero-based row index.
         * @param c Zero-based column index.
         * @param diag Output diagonal offset (`c - r`).
         * @param element Output zero-based index along the diagonal.
         */
        inline void rc2diag( size_t r, size_t c, int& diag, size_t& element ) {
            const std::ptrdiff_t d
                = static_cast<std::ptrdiff_t>( c )
                - static_cast<std::ptrdiff_t>( r );
            diag    = static_cast<int>( d );
            element = ( d <= 0 ? c : r );
        }

        /**
         * @brief Maps a `(row, column)` coordinate to a row-major linear index.
         * @param r Zero-based row index.
         * @param c Zero-based column index.
         * @param cols Number of columns in the matrix.
         * @return Linear row-major index `r * cols + c`.
         */
        inline size_t rc2index( size_t r, size_t c, size_t /*rows*/,
                                size_t cols ) {
            return r * cols + c;
        }

    }  // namespace linear
}  // namespace NCPA

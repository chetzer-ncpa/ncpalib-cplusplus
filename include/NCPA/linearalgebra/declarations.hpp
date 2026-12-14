/**
 * @file NCPA/linearalgebra/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @version 1.1.0
 * @brief Forward declarations, enumerations, coordinate structs, and pointer aliases for `NCPA::linear`.
 *
 * Declares the enumerations identifying vector, matrix, solver, and matrix
 * polynomial types, lightweight coordinate and dimension structs for standard
 * and block matrices, smart-pointer type aliases, and forward declarations of
 * all major classes in `NCPA::linear`.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/declarations.hpp"
 *
 * NCPA::linear::matrix_size_t dims( 10, 10 );
 * NCPA::linear::matrix_coordinate_t pos( 2, 3 );
 * NCPA::linear::matrix_diagonal_coordinate_t dpos( -1, 4 );
 * NCPA::linear::matrix_t kind = NCPA::linear::matrix_t::BAND_DIAGONAL;
 * @endcode
 */
#pragma once

#include "NCPA/linearalgebra/defines.hpp"

#include <cstddef>
#include <memory>

namespace NCPA {
    namespace linear {

        /**
         * @brief Enumeration of concrete vector storage backends.
         */
        enum class vector_t {
            INVALID, ///< Uninitialized or invalid vector type.
            DENSE,   ///< Contiguous dense vector storage.
            SPARSE   ///< Associative sparse vector storage.
        };

        /**
         * @brief Enumeration of concrete matrix storage backends.
         */
        enum class matrix_t {
            INVALID,                     ///< Uninitialized or invalid matrix type.
            DENSE,                       ///< Dense row-major matrix storage.
            BAND_DIAGONAL,               ///< Band-diagonal matrix storage.
            BLOCK,                       ///< Block-partitioned matrix storage.
            SYMMETRIC,                   ///< General symmetric matrix storage.
            SYMMETRIC_FINITE_DIFFERENCE  ///< Symmetric finite-difference matrix storage.
        };

        /**
         * @brief Enumeration of concrete linear system solver backends.
         */
        enum class solver_t {
            INVALID,           ///< Uninitialized or invalid solver type.
            BASIC,             ///< General dense LU-based direct solver.
            BAND_DIAGONAL,     ///< Band-diagonal direct solver.
            TRIDIAGONAL,       ///< Tridiagonal Thomas-algorithm direct solver.
            BLOCK_TRIDIAGONAL, ///< Block-tridiagonal direct solver.
            BLOCK_OUTRIGGER    ///< Block-outrigger direct solver.
        };

        /**
         * @brief Enumeration of algorithms for evaluating matrix polynomials.
         */
        enum class matrix_polynomial_algorithm_t {
            INVALID,                    ///< Uninitialized or invalid algorithm.
            MULTIPLY,                   ///< General repeated matrix multiplication.
            SYMMETRIC,                  ///< Symmetric-matrix specialized evaluation.
            SYMMETRIC_REFLECTED,        ///< Reflected symmetric-matrix evaluation.
            FINITE_DIFFERENCE,          ///< Finite-difference specialized evaluation.
            FINITE_DIFFERENCE_REFLECTED ///< Reflected finite-difference evaluation.
        };

        /**
         * @brief Represents the row and column dimensions of a matrix.
         */
        struct matrix_size_t {
                size_t rows    = 0; ///< Number of rows.
                size_t columns = 0; ///< Number of columns.

                /**
                 * @brief Constructs a matrix size with explicit row and column counts.
                 * @param r Number of rows.
                 * @param c Number of columns.
                 */
                matrix_size_t( size_t r, size_t c ) :
                    rows { r }, columns { c } {}

                /**
                 * @brief Default constructor initializing both dimensions to zero.
                 */
                matrix_size_t() = default;
        };

        /**
         * @brief Represents a zero-based `(row, column)` matrix coordinate.
         */
        struct matrix_coordinate_t {
                size_t row    = 0; ///< Zero-based row index.
                size_t column = 0; ///< Zero-based column index.

                /**
                 * @brief Constructs a coordinate at the specified row and column.
                 * @param r Zero-based row index.
                 * @param c Zero-based column index.
                 */
                matrix_coordinate_t( size_t r, size_t c ) :
                    row { r }, column { c } {}

                /**
                 * @brief Default constructor initializing to `(0, 0)`.
                 */
                matrix_coordinate_t() = default;
        };

        /**
         * @brief Represents a rectangular span of matrix coordinates.
         */
        struct matrix_coordinate_span_t {
                matrix_coordinate_t topleft;     ///< Upper-left corner coordinate.
                matrix_coordinate_t bottomright; ///< Lower-right corner coordinate.
        };

        /**
         * @brief Represents an element location using diagonal offset and position along the diagonal.
         */
        struct matrix_diagonal_coordinate_t {
                int diagonal = 0; ///< Diagonal offset (0 = main, positive = superdiagonal, negative = subdiagonal).
                size_t index = 0; ///< Zero-based position along the specified diagonal.

                /**
                 * @brief Constructs a diagonal coordinate.
                 * @param d Diagonal offset (0 = main, >0 = upper, <0 = lower).
                 * @param i Zero-based element index along the diagonal.
                 */
                matrix_diagonal_coordinate_t( int d, size_t i ) :
                    diagonal { d }, index { i } {}

                /**
                 * @brief Default constructor initializing to main diagonal, index 0.
                 */
                matrix_diagonal_coordinate_t() = default;
        };

        /**
         * @brief Represents an element coordinate within a block matrix by block and intra-block row/column.
         */
        struct block_matrix_coordinate_t {
                matrix_coordinate_t block_coordinates;    ///< Row and column indices of the block.
                matrix_coordinate_t coordinates_in_block; ///< Row and column indices within the block.
        };

        /**
         * @brief Represents an element coordinate within a block matrix using a linear block index.
         */
        struct block_matrix_indexed_coordinate_t {
                size_t index = 0;                         ///< Linear index of the block.
                matrix_coordinate_t coordinates_in_block; ///< Row and column indices within the block.

                /**
                 * @brief Constructs an indexed block coordinate with the given block index.
                 * @param i Linear block index.
                 */
                block_matrix_indexed_coordinate_t( size_t i ) : index { i } {}

                /**
                 * @brief Default constructor initializing index and intra-block coordinates to zero.
                 */
                block_matrix_indexed_coordinate_t() = default;
        };

        /**
         * @brief Represents an element coordinate within a block matrix using block position and intra-block diagonal coordinates.
         */
        struct block_matrix_diagonal_coordinate_t {
                matrix_coordinate_t block_coordinates;                      ///< Row and column indices of the block.
                matrix_diagonal_coordinate_t diagonal_coordinates_in_block; ///< Diagonal coordinate within the block.
        };

        // Main public-facing wrapper classes
        template<typename ELEMENTTYPE, typename = void>
        class Vector;

        template<typename ELEMENTTYPE, typename = void>
        class Matrix;

        template<typename ELEMENTTYPE, typename = void>
        class Solver;

        template<typename ELEMENTTYPE, typename = void>
        class BlockMatrix;

        template<typename T>
        class MatrixPolynomial;

        template<typename T>
        class BlockMatrixPolynomial;

        // Factories
        template<typename ELEMENTTYPE>
        class VectorFactory;

        template<typename ELEMENTTYPE>
        class MatrixFactory;

        template<typename ELEMENTTYPE>
        class SolverFactory;

        namespace algorithms {
            template<typename element_t>
            inline Vector<element_t> multiply( const Matrix<element_t>& A,
                                               const Vector<element_t>& b );
        }

        // Abstract & concrete vector classes
        template<typename ELEMENTTYPE>
        class abstract_vector;

        template<typename ELEMENTTYPE, typename = void>
        class dense_vector;

        template<typename ELEMENTTYPE, typename = void>
        class sparse_vector;

        template<typename Container>
        class container_view_vector;

        // Abstract & concrete matrix classes
        template<typename ELEMENTTYPE>
        class abstract_matrix;

        template<typename ELEMENTTYPE, typename = void>
        class dense_matrix;

        template<typename ELEMENTTYPE, typename = void>
        class band_diagonal_matrix;

        template<typename ELEMENTTYPE, typename = void>
        class symmetric_matrix;

        template<typename ELEMENTTYPE, typename = void>
        class block_matrix;

        // Abstract & concrete solver classes
        template<typename ELEMENTTYPE>
        class abstract_linear_system_solver;

        template<typename ELEMENTTYPE, typename = void>
        class basic_linear_system_solver;

        template<typename ELEMENTTYPE, typename = void>
        class basic_band_diagonal_linear_system_solver;

        template<typename ELEMENTTYPE, typename = void>
        class basic_tridiagonal_linear_system_solver;

        template<typename ELEMENTTYPE, typename = void>
        class block_tridiagonal_linear_system_solver;

        template<typename ELEMENTTYPE, typename = void>
        class block_outrigger_linear_system_solver;

        class TridiagonalEigensolver;

        template<typename ELEMENTTYPE>
        class LUDecomposition;

        template<typename ELEMENTTYPE>
        class BandDiagonalLUDecomposition;

        /**
         * @brief Owning smart pointer to a `Matrix<ELEMENTTYPE>`.
         * @tparam ELEMENTTYPE Matrix element type.
         */
        template<typename ELEMENTTYPE>
        using matrix_ptr_t
            = std::unique_ptr<NCPA::linear::Matrix<ELEMENTTYPE>>;

        /**
         * @brief Owning smart pointer to a `Vector<ELEMENTTYPE>`.
         * @tparam ELEMENTTYPE Vector element type.
         */
        template<typename ELEMENTTYPE>
        using vector_ptr_t
            = std::unique_ptr<NCPA::linear::Vector<ELEMENTTYPE>>;

    }  // namespace linear
}  // namespace NCPA

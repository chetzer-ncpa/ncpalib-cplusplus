/**
 * @file declarations.hpp
 * @brief Forward declarations, enums, and coordinate structs for
 *        `NCPA::linear`.
 */
#pragma once

#include "NCPA/linearalgebra/defines.hpp"

#include <cstddef>
#include <memory>

namespace NCPA {
    namespace linear {

        // Main public enums
        enum class vector_t { INVALID, DENSE, SPARSE };
        enum class matrix_t {
            INVALID,
            DENSE,
            BAND_DIAGONAL,
            BLOCK,
            SYMMETRIC,
            SYMMETRIC_FINITE_DIFFERENCE
        };
        enum class solver_t {
            INVALID,
            BASIC,
            BAND_DIAGONAL,
            TRIDIAGONAL,
            BLOCK_TRIDIAGONAL,
            BLOCK_OUTRIGGER
        };
        enum class matrix_polynomial_algorithm_t {
            INVALID,
            MULTIPLY,
            SYMMETRIC,
            SYMMETRIC_REFLECTED,
            FINITE_DIFFERENCE,
            FINITE_DIFFERENCE_REFLECTED
        };

        struct matrix_size_t {
                size_t rows    = 0;
                size_t columns = 0;

                matrix_size_t( size_t r, size_t c ) :
                    rows { r }, columns { c } {}

                matrix_size_t() = default;
        };

        struct matrix_coordinate_t {
                size_t row    = 0;
                size_t column = 0;

                matrix_coordinate_t( size_t r, size_t c ) :
                    row { r }, column { c } {}

                matrix_coordinate_t() = default;
        };

        struct matrix_coordinate_span_t {
                matrix_coordinate_t topleft;
                matrix_coordinate_t bottomright;
        };

        struct matrix_diagonal_coordinate_t {
                int diagonal = 0;
                size_t index = 0;

                matrix_diagonal_coordinate_t( int d, size_t i ) :
                    diagonal { d }, index { i } {}

                matrix_diagonal_coordinate_t() = default;
        };

        struct block_matrix_coordinate_t {
                matrix_coordinate_t block_coordinates;
                matrix_coordinate_t coordinates_in_block;
        };

        struct block_matrix_indexed_coordinate_t {
                size_t index = 0;
                matrix_coordinate_t coordinates_in_block;

                block_matrix_indexed_coordinate_t( size_t i ) : index { i } {}

                block_matrix_indexed_coordinate_t() = default;
        };

        struct block_matrix_diagonal_coordinate_t {
                matrix_coordinate_t block_coordinates;
                matrix_diagonal_coordinate_t diagonal_coordinates_in_block;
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

        template<typename ELEMENTTYPE>
        using matrix_ptr_t
            = std::unique_ptr<NCPA::linear::Matrix<ELEMENTTYPE>>;

        template<typename ELEMENTTYPE>
        using vector_ptr_t
            = std::unique_ptr<NCPA::linear::Vector<ELEMENTTYPE>>;

    }  // namespace linear
}  // namespace NCPA

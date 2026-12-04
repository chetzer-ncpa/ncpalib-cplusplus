#pragma once

/**
 * @file builders.hpp
 * @brief Factory classes (`VectorFactory`, `MatrixFactory`, `SolverFactory`)
 *        for constructing polymorphic `Vector`, `Matrix`, and `Solver`
 *        instances from enum tags.
 */

#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/basic_band_diagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/basic_linear_system_solver.hpp"
#include "NCPA/linearalgebra/basic_tridiagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/block_matrix.hpp"
#include "NCPA/linearalgebra/block_outrigger_linear_system_solver.hpp"
#include "NCPA/linearalgebra/block_tridiagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/BlockMatrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/dense_matrix.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Solver.hpp"
#include "NCPA/linearalgebra/sparse_vector.hpp"
#include "NCPA/linearalgebra/symmetric_matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"

#include <memory>
#include <stdexcept>

namespace NCPA {
    namespace linear {
        template<typename ELEMENTTYPE>
        class VectorFactory {
            public:
                static Vector<ELEMENTTYPE> build( vector_t vectype,
                                                  size_t n = 0 ) {
                    switch (vectype) {
                        case vector_t::DENSE:
                            return Vector<ELEMENTTYPE>(
                                std::make_unique<dense_vector<ELEMENTTYPE>>(
                                    n ) );
                        case vector_t::SPARSE:
                            return Vector<ELEMENTTYPE>(
                                std::make_unique<sparse_vector<ELEMENTTYPE>>(
                                    n ) );
                        default:
                            throw std::logic_error(
                                "Unknown or unsupported vector type "
                                "requested" );
                    }
                }
        };

        template<typename ELEMENTTYPE>
        class MatrixFactory {
            public:
                static Matrix<ELEMENTTYPE> build( matrix_t mattype,
                                                  size_t nrows = 0,
                                                  size_t ncols = 0 ) {
                    switch (mattype) {
                        case matrix_t::DENSE:
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<dense_matrix<ELEMENTTYPE>>(
                                    nrows, ncols ) );
                        case matrix_t::BAND_DIAGONAL:
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<
                                    band_diagonal_matrix<ELEMENTTYPE>>(
                                    nrows, ncols ) );
                        case matrix_t::SYMMETRIC:
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<
                                    symmetric_matrix<ELEMENTTYPE>>( nrows,
                                                                    ncols ) );
                        case matrix_t::SYMMETRIC_FINITE_DIFFERENCE:
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<
                                    symmetric_matrix<ELEMENTTYPE>>(
                                    nrows, ncols, true ) );
                        case matrix_t::BLOCK:
                            if (nrows > 0 && ncols > 0) {
                                return Matrix<ELEMENTTYPE>(
                                    std::make_unique<block_matrix<ELEMENTTYPE>>(
                                        1, 1, nrows, ncols, matrix_t::DENSE ) );
                            }
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<block_matrix<ELEMENTTYPE>>(
                                    matrix_t::DENSE ) );
                        default:
                            throw std::logic_error(
                                "Unknown or unsupported matrix type "
                                "requested" );
                    }
                }
        };

        template<typename ELEMENTTYPE>
        class SolverFactory {
            public:
                static Solver<ELEMENTTYPE> build( solver_t family ) {
                    switch (family) {
                        case solver_t::BASIC:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    basic_linear_system_solver<ELEMENTTYPE>>() );
                        case solver_t::TRIDIAGONAL:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    basic_tridiagonal_linear_system_solver<
                                        ELEMENTTYPE>>() );
                        case solver_t::BAND_DIAGONAL:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    basic_band_diagonal_linear_system_solver<
                                        ELEMENTTYPE>>() );
                        case solver_t::BLOCK_TRIDIAGONAL:
                        case solver_t::BLOCK_OUTRIGGER:
                            throw std::invalid_argument(
                                "Block solver must specify a block type" );
                        default:
                            throw std::logic_error(
                                "Unknown or unsupported solver type "
                                "requested" );
                    }
                }

                static Solver<ELEMENTTYPE> build( solver_t family,
                                                  matrix_t blocktype ) {
                    switch (family) {
                        case solver_t::BLOCK_TRIDIAGONAL:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    block_tridiagonal_linear_system_solver<
                                        ELEMENTTYPE>>( blocktype ) );
                        case solver_t::BLOCK_OUTRIGGER:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    block_outrigger_linear_system_solver<
                                        ELEMENTTYPE>>( blocktype ) );
                        default:
                            return build( family );
                    }
                }
        };
    }  // namespace linear
}  // namespace NCPA

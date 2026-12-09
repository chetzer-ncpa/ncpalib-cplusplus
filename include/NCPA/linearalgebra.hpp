/**
 * @file NCPA/linearalgebra.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 8, 2026
 * @version 1.1.0
 * @brief Umbrella header for the `NCPA::linear` linear algebra library.
 *
 * Includes all public vector, matrix, block matrix, matrix polynomial,
 * LU decomposition, linear system solver, eigensolver, and factory headers
 * in the `NCPA::linear` module.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 *
 * int main() {
 *     auto A = NCPA::linear::MatrixFactory<double>::build(
 *         NCPA::linear::matrix_t::DENSE );
 *     A.resize( 2, 2 );
 *     A.set( 0, 0, 2.0 ).set( 0, 1, 1.0 ).set( 1, 0, 1.0 ).set( 1, 1, 3.0 );
 *
 *     auto b = NCPA::linear::VectorFactory<double>::build(
 *         NCPA::linear::vector_t::DENSE );
 *     b.set( { 1.0, 2.0 } );
 *
 *     auto x = A * b;
 *     return 0;
 * }
 * @endcode
 *
 * @namespace NCPA::linear
 * @brief Linear algebra containers, decompositions, solvers, and utilities.
 *
 * Provides polymorphic and value-semantic vector and matrix types (dense,
 * sparse, band-diagonal, symmetric, and block matrices), matrix polynomials,
 * LU decompositions, direct linear system solvers, tridiagonal eigensolvers,
 * and builder factories for real and complex numeric element types.
 */
#pragma once

// general definitions
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/functions.hpp"
#include "NCPA/linearalgebra/algorithms.hpp"

// vector classes
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
#include "NCPA/linearalgebra/sparse_vector.hpp"
#include "NCPA/linearalgebra/Vector.hpp"

// matrix classes
#include "NCPA/linearalgebra/abstract_matrix.hpp"
#include "NCPA/linearalgebra/dense_matrix.hpp"
#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/symmetric_matrix.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/block_matrix.hpp"
#include "NCPA/linearalgebra/BlockMatrix.hpp"

// matrix-adjacent classes
#include "NCPA/linearalgebra/MatrixPolynomial.hpp"
#include "NCPA/linearalgebra/BlockMatrixPolynomial.hpp"

// LU decomposition
#include "NCPA/linearalgebra/lu.hpp"

// solvers
#include "NCPA/linearalgebra/abstract_linear_system_solver.hpp"
#include "NCPA/linearalgebra/basic_linear_system_solver.hpp"
#include "NCPA/linearalgebra/basic_band_diagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/basic_tridiagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/block_tridiagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/block_outrigger_linear_system_solver.hpp"
#include "NCPA/linearalgebra/Solver.hpp"

// factories
#include "NCPA/linearalgebra/builders.hpp"

// eigensolvers
#include "NCPA/linearalgebra/tridiagonal_eigensolver.hpp"

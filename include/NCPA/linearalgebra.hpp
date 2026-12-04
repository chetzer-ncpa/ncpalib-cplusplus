#pragma once

/**
 * @file linearalgebra.hpp
 * @brief Umbrella header for the `NCPA::linear` linear algebra library.
 */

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

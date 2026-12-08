/**
 * @file NCPA/linearalgebra/basic_linear_system_solver.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief General dense linear system solver using pivoted LU decomposition.
 *
 * Implements `NCPA::linear::basic_linear_system_solver<ELEMENTTYPE>`, which
 * factorizes any nonsingular square matrix via `LUDecomposition<ELEMENTTYPE>`
 * with partial pivoting and reuses the cached factorization for subsequent
 * right-hand-side solves.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * Matrix<double> A = MatrixFactory<double>::build( matrix_t::DENSE, 2, 2 );
 * A.set( 0, 0, 3.0 ).set( 0, 1, 1.0 ).set( 1, 0, 1.0 ).set( 1, 1, 2.0 );
 * Vector<double> b = VectorFactory<double>::build( vector_t::DENSE, 2 );
 * b.set( { 9.0, 8.0 } );
 *
 * basic_linear_system_solver<double> solver;
 * solver.set_system_matrix( A );
 * Vector<double> x = solver.solve( b );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/linearalgebra/abstract_linear_system_solver.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/lu.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief General dense linear system solver backed by pivoted LU
         *        decomposition.
         *
         * Factorizes \f$P A = L U\f$ once inside `set_system_matrix()` and
         * solves \f$L y = P b\f$ followed by \f$U x = y\f$ in each `solve()`
         * call.
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the linear system.
         */
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class basic_linear_system_solver<ELEMENTTYPE,
                                             _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Cloneable<basic_linear_system_solver<ELEMENTTYPE>,
                               abstract_linear_system_solver<ELEMENTTYPE>> {
            public:
                /**
                 * @brief Constructs an uninitialized dense LU solver.
                 */
                basic_linear_system_solver() = default;

                /**
                 * @brief Copy constructor duplicating the stored matrix and
                 *        cached LU factorization.
                 * @param other Solver to copy.
                 */
                basic_linear_system_solver(
                    const basic_linear_system_solver<ELEMENTTYPE>& other ) :
                    Cloneable<basic_linear_system_solver<ELEMENTTYPE>,
                              abstract_linear_system_solver<ELEMENTTYPE>>(
                        other ),
                    _lu { other._lu } {
                    if (other._mat) {
                        _mat = other._mat->clone();
                    }
                }

                /**
                 * @brief Move constructor.
                 * @param source Solver to move from.
                 */
                basic_linear_system_solver(
                    basic_linear_system_solver<ELEMENTTYPE>&&
                        source ) noexcept {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~basic_linear_system_solver() = default;

                /**
                 * @brief Exchanges the state of two dense LU solvers.
                 * @param a First solver.
                 * @param b Second solver.
                 */
                friend void swap(
                    basic_linear_system_solver<ELEMENTTYPE>& a,
                    basic_linear_system_solver<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap(
                        static_cast<Cloneable<
                            basic_linear_system_solver<ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>( a ),
                        static_cast<Cloneable<
                            basic_linear_system_solver<ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>(
                            b ) );
                    swap( a._mat, b._mat );
                    swap( a._lu, b._lu );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Solver to assign from.
                 * @return Reference to `*this`.
                 */
                basic_linear_system_solver<ELEMENTTYPE>& operator=(
                    basic_linear_system_solver<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Reports whether a system matrix has been factorized.
                 * @return `true` if the solver holds a valid LU factorization,
                 *         `false` otherwise.
                 */
                virtual bool ready() const override {
                    return static_cast<bool>( _mat )
                        && static_cast<bool>( _lu );
                }

                /**
                 * @brief Clears the stored matrix and LU factorization.
                 * @return Reference to `*this`.
                 */
                virtual abstract_linear_system_solver<ELEMENTTYPE>& clear()
                    override {
                    _mat.reset();
                    _lu.clear();
                    return *this;
                }

                /**
                 * @brief Stores a copy of `M` and computes its pivoted LU
                 *        decomposition.
                 * @param M     Square nonsingular system matrix.
                 * @param check If `true`, verifies that `M` is square.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `M` is uninitialized or
                 *                               singular.
                 * @throws std::logic_error      If `check` is `true` and `M`
                 *                               is not square.
                 */
                virtual abstract_linear_system_solver<ELEMENTTYPE>&
                    set_system_matrix( const Matrix<ELEMENTTYPE>& M,
                                       bool check = true ) override {
                    if (!M) {
                        throw std::invalid_argument(
                            "basic_linear_system_solver: System matrix is "
                            "uninitialized!" );
                    }
                    if (check && !M.is_square()) {
                        throw std::logic_error(
                            "System matrix must be square!" );
                    }
                    _mat = std::make_unique<Matrix<ELEMENTTYPE>>( M );
                    _lu.decompose( *_mat, true );
                    return *this;
                }

                /**
                 * @brief Performs forward and back substitution using the
                 *        cached pivoted LU factors.
                 * @param b Right-hand-side vector matching the matrix
                 *          dimension.
                 * @return Solution vector \f$x\f$.
                 * @throws std::runtime_error If a zero pivot is encountered
                 *                            during back substitution.
                 */
                virtual NCPA::linear::Vector<ELEMENTTYPE> _solve_using_lu(
                    const NCPA::linear::Vector<ELEMENTTYPE>& b ) {
                    const size_t N = b.size();
                    Vector<ELEMENTTYPE> x = b;
                    x.resize( N ).zero();
                    if (N == 0) {
                        return x;
                    }

                    const auto& perm    = _lu.permutation_indices();
                    const auto& L       = _lu.lower();
                    const auto& U       = _lu.upper();
                    const double tol    = std::abs( _lu.tolerance() );
                    const ELEMENTTYPE z = NCPA::math::zero<ELEMENTTYPE>();

                    std::vector<ELEMENTTYPE> y( N, z );
                    std::vector<ELEMENTTYPE> xv( N, z );

                    // Forward substitution: L * y = P * b (L has unit
                    // diagonal)
                    for (size_t i = 0; i < N; ++i) {
                        ELEMENTTYPE sum = b.get( perm[ i ] );
                        for (size_t j = 0; j < i; ++j) {
                            sum -= L.get( i, j ) * y[ j ];
                        }
                        y[ i ] = sum;
                    }

                    // Back substitution: U * x = y
                    for (size_t ii = N; ii > 0; --ii) {
                        const size_t i = ii - 1;
                        ELEMENTTYPE sum = y[ i ];
                        for (size_t j = i + 1; j < N; ++j) {
                            sum -= U.get( i, j ) * xv[ j ];
                        }
                        const ELEMENTTYPE diag = U.get( i, i );
                        if (std::abs( diag ) <= tol) {
                            throw std::runtime_error(
                                "basic_linear_system_solver: Zero pivot in "
                                "back-substitution" );
                        }
                        xv[ i ] = sum / diag;
                    }

                    x.set( xv );
                    return x;
                }

                /**
                 * @brief Solves \f$A x = b\f$ for a vector right-hand side.
                 * @param b Right-hand-side vector.
                 * @return Solution vector \f$x\f$.
                 * @throws std::logic_error   If the solver is not ready or the
                 *                            vector size does not match.
                 * @throws std::runtime_error If a zero pivot is encountered.
                 */
                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Vector<ELEMENTTYPE>& b ) override {
                    if (!this->ready()) {
                        throw std::logic_error(
                            "basic_linear_system_solver: System matrix has "
                            "not been set!" );
                    }
                    if (b.size() != _mat->rows()) {
                        std::ostringstream oss;
                        oss << "solver: size mismatch between system matrix "
                               "size ["
                            << _mat->rows() << "x" << _mat->columns()
                            << "] and input vector size " << b.size();
                        throw std::logic_error( oss.str() );
                    }
                    return _solve_using_lu( b );
                }

                /**
                 * @brief Solves \f$A x = b\f$ for a single-column or
                 *        single-row matrix right-hand side.
                 * @param b Right-hand side represented as a column or row
                 *          matrix.
                 * @return Solution vector \f$x\f$.
                 * @throws std::logic_error If `b` is neither a column matrix
                 *                          nor a row matrix, or if solving
                 *                          fails validation.
                 */
                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Matrix<ELEMENTTYPE>& b ) override {
                    if (b.is_column_matrix()) {
                        return solve( *b.get_column( 0 ) );
                    } else if (b.is_row_matrix()) {
                        return solve( *b.get_row( 0 ) );
                    }
                    throw std::logic_error(
                        "solve(): input Matrix is neither a column matrix nor "
                        "a row matrix!" );
                }

            private:
                std::unique_ptr<NCPA::linear::Matrix<ELEMENTTYPE>> _mat;
                LUDecomposition<ELEMENTTYPE> _lu;
        };
    }  // namespace linear
}  // namespace NCPA

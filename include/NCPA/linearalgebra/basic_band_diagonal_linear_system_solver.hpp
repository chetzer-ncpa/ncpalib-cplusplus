/**
 * @file NCPA/linearalgebra/basic_band_diagonal_linear_system_solver.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Linear system solver specialized for band-diagonal matrices.
 *
 * Implements `NCPA::linear::basic_band_diagonal_linear_system_solver<ELEMENTTYPE>`,
 * which exploits the banded sparsity pattern of a square band-diagonal matrix
 * using `BandDiagonalLUDecomposition<ELEMENTTYPE>` and banded forward/back
 * substitution.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * Matrix<double> A = MatrixFactory<double>::build( matrix_t::BAND_DIAGONAL, 4, 4 );
 * A.set_diagonal( std::vector<double>{ 4.0, 4.0, 4.0, 4.0 }, 0 )
 *  .set_diagonal( std::vector<double>{ -1.0, -1.0, -1.0 }, 1 )
 *  .set_diagonal( std::vector<double>{ -1.0, -1.0, -1.0 }, -1 );
 * Vector<double> b = VectorFactory<double>::build( vector_t::DENSE, 4 );
 * b.set( { 1.0, 2.0, 3.0, 4.0 } );
 *
 * basic_band_diagonal_linear_system_solver<double> solver;
 * solver.set_system_matrix( A );
 * Vector<double> x = solver.solve( b );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/linearalgebra/abstract_linear_system_solver.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/lu.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief Band-diagonal linear system solver using unpivoted banded LU
         *        factorization.
         *
         * Factorizes \f$A = L U\f$ in `set_system_matrix()` in
         * \f$O(N p q)\f$ time (for lower bandwidth \f$p\f$ and upper bandwidth
         * \f$q\f$) and solves each right-hand side in \f$O(N(p + q))\f$ time.
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the linear system.
         */
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class basic_band_diagonal_linear_system_solver<
                ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Cloneable<
                  basic_band_diagonal_linear_system_solver<ELEMENTTYPE>,
                  abstract_linear_system_solver<ELEMENTTYPE>> {
            public:
                /**
                 * @brief Constructs an uninitialized band-diagonal solver.
                 */
                basic_band_diagonal_linear_system_solver() = default;

                /**
                 * @brief Copy constructor duplicating the cached banded LU
                 *        factorization.
                 * @param other Solver to copy.
                 */
                basic_band_diagonal_linear_system_solver(
                    const basic_band_diagonal_linear_system_solver<
                        ELEMENTTYPE>& other ) :
                    Cloneable<
                        basic_band_diagonal_linear_system_solver<ELEMENTTYPE>,
                        abstract_linear_system_solver<ELEMENTTYPE>>( other ),
                    _lu { other._lu } {}

                /**
                 * @brief Move constructor.
                 * @param source Solver to move from.
                 */
                basic_band_diagonal_linear_system_solver(
                    basic_band_diagonal_linear_system_solver<ELEMENTTYPE>&&
                        source ) noexcept {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~basic_band_diagonal_linear_system_solver() = default;

                /**
                 * @brief Exchanges the state of two band-diagonal solvers.
                 * @param a First solver.
                 * @param b Second solver.
                 */
                friend void swap(
                    basic_band_diagonal_linear_system_solver<ELEMENTTYPE>& a,
                    basic_band_diagonal_linear_system_solver<ELEMENTTYPE>&
                        b ) noexcept {
                    using std::swap;
                    swap(
                        static_cast<Cloneable<
                            basic_band_diagonal_linear_system_solver<
                                ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>( a ),
                        static_cast<Cloneable<
                            basic_band_diagonal_linear_system_solver<
                                ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>(
                            b ) );
                    swap( a._lu, b._lu );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Solver to assign from.
                 * @return Reference to `*this`.
                 */
                basic_band_diagonal_linear_system_solver<ELEMENTTYPE>&
                    operator=(
                        basic_band_diagonal_linear_system_solver<ELEMENTTYPE>
                            other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Reports whether a band-diagonal factorization is
                 *        cached and ready.
                 * @return `true` if `solve()` may be called, `false`
                 *         otherwise.
                 */
                virtual bool ready() const override {
                    return static_cast<bool>( _lu );
                }

                /**
                 * @brief Clears the cached banded LU decomposition.
                 * @return Reference to `*this`.
                 */
                virtual abstract_linear_system_solver<ELEMENTTYPE>& clear()
                    override {
                    _lu.clear();
                    return *this;
                }

                /**
                 * @brief Factorizes the band-diagonal system matrix `M`.
                 * @param M     Square band-diagonal system matrix.
                 * @param check If `true`, verifies that `M` is square and
                 *              band-diagonal.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `M` is uninitialized.
                 * @throws std::logic_error      If `check` is `true` and `M`
                 *                               is not square or not
                 *                               band-diagonal.
                 * @throws std::runtime_error    If a zero pivot is encountered
                 *                               during decomposition.
                 */
                virtual abstract_linear_system_solver<ELEMENTTYPE>&
                    set_system_matrix( const Matrix<ELEMENTTYPE>& M,
                                       bool check = true ) override {
                    if (!M) {
                        throw std::invalid_argument(
                            "basic_band_diagonal_linear_system_solver: System "
                            "matrix is uninitialized!" );
                    }
                    if (check && !M.is_band_diagonal()) {
                        throw std::logic_error(
                            "System matrix must be band-diagonal" );
                    }
                    if (check && !M.is_square()) {
                        throw std::logic_error(
                            "System matrix must be square!" );
                    }
                    this->clear();
                    _lu.decompose( M );
                    return *this;
                }

                /**
                 * @brief Solves \f$A x = \text{rhs}\f$ using banded forward
                 *        and back substitution.
                 * @param rhs Right-hand-side vector.
                 * @return Solution vector \f$x\f$.
                 * @throws std::logic_error   If the solver is not ready or the
                 *                            vector size does not match.
                 * @throws std::runtime_error If a zero pivot is encountered.
                 */
                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Vector<ELEMENTTYPE>& rhs ) override {
                    if (!this->ready()) {
                        throw std::logic_error(
                            "basic_band_diagonal_linear_system_solver: System "
                            "matrix has not been set!" );
                    }
                    const band_diagonal_matrix<ELEMENTTYPE> *A = &( _lu._A );
                    const size_t n = rhs.size();
                    if (n != A->rows()) {
                        std::ostringstream oss;
                        oss << "solver: size mismatch between system matrix "
                               "size ["
                            << A->rows() << "x" << A->columns()
                            << "] and input vector size " << n;
                        throw std::logic_error( oss.str() );
                    }

                    Vector<ELEMENTTYPE> b = rhs;
                    if (n == 0) {
                        return b;
                    }
                    std::vector<ELEMENTTYPE> bv = rhs.as_std();
                    const size_t p   = A->lower_bandwidth();
                    const size_t q   = A->upper_bandwidth();
                    const double tol = std::abs( _lu.tolerance() );

                    // Forward substitution
                    for (size_t j = 0; j < n; ++j) {
                        const size_t imax = std::min( j + p + 1, n );
                        for (size_t i = j + 1; i < imax; ++i) {
                            bv[ i ] -= A->get( i, j ) * bv[ j ];
                        }
                    }

                    // Back substitution
                    for (size_t jj = n; jj > 0; --jj) {
                        const size_t j = jj - 1;
                        const ELEMENTTYPE diag = A->get( j, j );
                        if (std::abs( diag ) <= tol) {
                            throw std::runtime_error(
                                "basic_band_diagonal_linear_system_solver: "
                                "Zero pivot encountered" );
                        }
                        bv[ j ] /= diag;
                        const size_t imin = ( j > q ) ? ( j - q ) : 0;
                        for (size_t i = imin; i < j; ++i) {
                            bv[ i ] -= A->get( i, j ) * bv[ j ];
                        }
                    }

                    b.set( bv );
                    return b;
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
                NCPA::linear::BandDiagonalLUDecomposition<ELEMENTTYPE> _lu;
        };
    }  // namespace linear
}  // namespace NCPA

/**
 * @file NCPA/linearalgebra/block_outrigger_linear_system_solver.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Sherman-Morrison cyclic block-tridiagonal ("outrigger") linear system solver.
 *
 * Implements `NCPA::linear::block_outrigger_linear_system_solver<ELEMENTTYPE>`,
 * which solves block-square systems whose non-zero blocks lie on the block
 * tridiagonal plus the periodic corners \f$(0, m-1)\f$ and \f$(m-1, 0)\f$,
 * with each active block being diagonal.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * BlockMatrix<double> A( 4, 4, 3, 3, matrix_t::BAND_DIAGONAL );
 * A.identity();
 * A.scale( 4.0 );
 * // Add periodic corner diagonal blocks at (0, 3) and (3, 0)
 * A.get_block( 0, 3 ).identity().scale( -1.0 );
 * A.get_block( 3, 0 ).identity().scale( -1.0 );
 *
 * Vector<double> b = VectorFactory<double>::build( vector_t::DENSE, 12 );
 * b.set( 1.0 );
 *
 * block_outrigger_linear_system_solver<double> solver( matrix_t::BAND_DIAGONAL );
 * solver.set_system_matrix( A );
 * Vector<double> x = solver.solve( b );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/linearalgebra/abstract_linear_system_solver.hpp"
#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/BlockMatrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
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
         * @brief Cyclic block-tridiagonal ("outrigger") linear system solver
         *        using the Sherman-Morrison rank-update decomposition.
         *
         * Handles \f$m \times m\f$ block matrices with square \f$n \times n\f$
         * diagonal sub-blocks on the block tridiagonal and periodic corner
         * blocks \f$(0, m-1)\f$ and \f$(m-1, 0)\f$. For \f$m \ge 3\f$, splits
         * \f$A = B + U V^T\f$, caches the block Thomas factorization of
         * \f$B\f$ together with \f$Q = B^{-1} U\f$ and
         * \f$(I + V^T Q)^{-1}\f$, and solves each right-hand side in
         * \f$O(m n)\f$ time.
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the linear system.
         */
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class block_outrigger_linear_system_solver<
                ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Cloneable<
                  block_outrigger_linear_system_solver<ELEMENTTYPE>,
                  abstract_linear_system_solver<ELEMENTTYPE>> {
            public:
                /**
                 * @brief Constructs an uninitialized block-outrigger solver.
                 */
                block_outrigger_linear_system_solver() = default;

                /**
                 * @brief Constructs a block-outrigger solver preconfigured for
                 *        a specific sub-block storage type.
                 * @param blocktype Sub-block matrix storage type.
                 */
                explicit block_outrigger_linear_system_solver(
                    matrix_t blocktype ) :
                    _blocktype { blocktype } {
                    this->init();
                }

                /**
                 * @brief Copy constructor duplicating the stored block matrix
                 *        and cached Sherman-Morrison factors.
                 * @param other Solver to copy.
                 */
                block_outrigger_linear_system_solver(
                    const block_outrigger_linear_system_solver<ELEMENTTYPE>&
                        other ) :
                    Cloneable<
                        block_outrigger_linear_system_solver<ELEMENTTYPE>,
                        abstract_linear_system_solver<ELEMENTTYPE>>( other ),
                    _blocktype { other._blocktype },
                    _B_sub { other._B_sub },
                    _B_inv { other._B_inv },
                    _B_cprime { other._B_cprime },
                    _V_last { other._V_last },
                    _Q { other._Q },
                    _vTq_inv { other._vTq_inv },
                    _use_sherman_morrison { other._use_sherman_morrison } {
                    if (other._mat) {
                        _mat = std::make_unique<BlockMatrix<ELEMENTTYPE>>(
                            *other._mat );
                    }
                }

                /**
                 * @brief Move constructor.
                 * @param source Solver to move from.
                 */
                block_outrigger_linear_system_solver(
                    block_outrigger_linear_system_solver<ELEMENTTYPE>&&
                        source ) noexcept {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~block_outrigger_linear_system_solver() = default;

                /**
                 * @brief Exchanges the state of two block-outrigger solvers.
                 * @param a First solver.
                 * @param b Second solver.
                 */
                friend void swap(
                    block_outrigger_linear_system_solver<ELEMENTTYPE>& a,
                    block_outrigger_linear_system_solver<ELEMENTTYPE>&
                        b ) noexcept {
                    using std::swap;
                    swap(
                        static_cast<Cloneable<
                            block_outrigger_linear_system_solver<ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>( a ),
                        static_cast<Cloneable<
                            block_outrigger_linear_system_solver<ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>(
                            b ) );
                    swap( a._blocktype, b._blocktype );
                    swap( a._mat, b._mat );
                    swap( a._B_sub, b._B_sub );
                    swap( a._B_inv, b._B_inv );
                    swap( a._B_cprime, b._B_cprime );
                    swap( a._V_last, b._V_last );
                    swap( a._Q, b._Q );
                    swap( a._vTq_inv, b._vTq_inv );
                    swap( a._use_sherman_morrison, b._use_sherman_morrison );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Solver to assign from.
                 * @return Reference to `*this`.
                 */
                block_outrigger_linear_system_solver<ELEMENTTYPE>& operator=(
                    block_outrigger_linear_system_solver<ELEMENTTYPE>
                        other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Reports whether a cyclic block-tridiagonal system
                 *        matrix has been factorized and is ready to solve.
                 * @return `true` if cached factors are populated, `false`
                 *         otherwise.
                 */
                virtual bool ready() const override {
                    return static_cast<bool>( _mat ) && !_B_inv.empty();
                }

                /**
                 * @brief Clears the stored matrix and all cached block Thomas
                 *        and Sherman-Morrison factors, then reinitializes the
                 *        internal block matrix handle if a valid block type is
                 *        configured.
                 * @return Reference to `*this`.
                 */
                virtual block_outrigger_linear_system_solver<ELEMENTTYPE>&
                    clear() override {
                    _mat.reset();
                    _B_sub.clear();
                    _B_inv.clear();
                    _B_cprime.clear();
                    _V_last.clear();
                    _Q.clear();
                    _vTq_inv.clear();
                    _use_sherman_morrison = false;
                    this->init();
                    return *this;
                }

                /**
                 * @brief Initializes an empty internal `BlockMatrix` for the
                 *        configured sub-block storage type.
                 * @return Reference to `*this`.
                 */
                virtual block_outrigger_linear_system_solver<ELEMENTTYPE>&
                    init() {
                    if (_blocktype != matrix_t::INVALID) {
                        _mat = std::make_unique<BlockMatrix<ELEMENTTYPE>>(
                            _blocktype );
                    }
                    return *this;
                }

                /**
                 * @brief Configures and factorizes a cyclic block-tridiagonal
                 *        ("outrigger") system matrix `M`.
                 * @param M     Block-square `Matrix` backed by
                 *              `block_matrix<ELEMENTTYPE>` with square
                 *              diagonal blocks on the block tridiagonal and
                 *              corners \f$(0, m-1)\f$ and \f$(m-1, 0)\f$.
                 * @param check If `true`, validates block-square layout,
                 *              diagonal active blocks, and zero off-band
                 *              blocks.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `M` is not a block matrix,
                 *                               is empty, or fails structural
                 *                               checks.
                 * @throws std::runtime_error    If the Sherman-Morrison
                 *                               denominator is singular.
                 */
                virtual block_outrigger_linear_system_solver<ELEMENTTYPE>&
                    set_system_matrix( const Matrix<ELEMENTTYPE>& M,
                                       bool check = true ) override {
                    const auto *bm_ptr
                        = dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                            M.internal() );
                    if (!bm_ptr) {
                        throw std::invalid_argument(
                            "Block outrigger solver only works for block "
                            "matrices" );
                    }
                    if (bm_ptr->is_empty()) {
                        throw std::invalid_argument(
                            "System block matrix is empty!" );
                    }

                    const size_t m = bm_ptr->block_rows();
                    const size_t n = bm_ptr->rows_per_block();

                    if (check) {
                        if (!bm_ptr->is_square()) {
                            throw std::invalid_argument(
                                "System matrix must be square!" );
                        }
                        if (m != bm_ptr->block_columns()) {
                            throw std::invalid_argument(
                                "System matrix must be blockwise square" );
                        }
                        if (n != bm_ptr->columns_per_block()) {
                            throw std::invalid_argument(
                                "System matrix blocks must be square "
                                "matrices" );
                        }
                        for (size_t r = 0; r < m; ++r) {
                            for (size_t c = 0; c < m; ++c) {
                                const bool is_tridiag
                                    = ( r == c ) || ( r + 1 == c )
                                   || ( c + 1 == r );
                                const bool is_corner
                                    = ( r == 0 && c == m - 1 )
                                   || ( r == m - 1 && c == 0 );
                                if (is_tridiag || is_corner) {
                                    _check_block_is_diagonal( *bm_ptr, r, c );
                                } else if (!bm_ptr->get_block( r, c )
                                                .is_zero()) {
                                    std::ostringstream oss;
                                    oss << "Off-band block [" << r << ", " << c
                                        << "] must be zero for block outrigger "
                                           "solver";
                                    throw std::invalid_argument( oss.str() );
                                }
                            }
                        }
                    }

                    auto new_mat
                        = std::make_unique<BlockMatrix<ELEMENTTYPE>>( *bm_ptr );

                    Matrix<ELEMENTTYPE> eye = _make_diag( n );
                    eye.identity();

                    if (m == 1) {
                        std::vector<Matrix<ELEMENTTYPE>> B_inv( 1 );
                        B_inv[ 0 ]            = new_mat->get_block( 0, 0 )
                                                    .inverse();
                        _blocktype            = new_mat->block_type();
                        _mat                  = std::move( new_mat );
                        _B_sub.clear();
                        _B_inv                = std::move( B_inv );
                        _B_cprime.clear();
                        _Q.clear();
                        _use_sherman_morrison = false;
                        return *this;
                    }

                    if (m == 2) {
                        // A 2x2 block matrix is already block-tridiagonal!
                        std::vector<Matrix<ELEMENTTYPE>> B_sub, B_inv, B_cprime;
                        _factor_block_tridiagonal( *new_mat, B_sub, B_inv,
                                                   B_cprime );
                        _blocktype            = new_mat->block_type();
                        _mat                  = std::move( new_mat );
                        _B_sub                = std::move( B_sub );
                        _B_inv                = std::move( B_inv );
                        _B_cprime             = std::move( B_cprime );
                        _Q.clear();
                        _use_sherman_morrison = false;
                        return *this;
                    }

                    // m >= 3: Sherman-Morrison cyclic decomposition A = B + U V^T
                    const ELEMENTTYPE one = NCPA::math::one<ELEMENTTYPE>();
                    Matrix<ELEMENTTYPE> gamma = _make_diag( n );
                    for (size_t k = 0; k < n; ++k) {
                        const ELEMENTTYPE a00
                            = new_mat->get_block( 0, 0 ).get( k, k );
                        gamma.set( k, k,
                                   NCPA::constants::is_zero( a00 ) ? one
                                                                   : -a00 );
                    }
                    Matrix<ELEMENTTYPE> igamma = gamma.inverse();

                    BlockMatrix<ELEMENTTYPE> B = *new_mat;
                    B.get_block( 0, m - 1 ).zero();
                    B.get_block( m - 1, 0 ).zero();
                    B.get_block( 0, 0 ) -= gamma;
                    B.get_block( m - 1, m - 1 )
                        -= new_mat->get_block( 0, m - 1 )
                         * new_mat->get_block( m - 1, 0 ) * igamma;

                    std::vector<Matrix<ELEMENTTYPE>> B_sub, B_inv, B_cprime;
                    _factor_block_tridiagonal( B, B_sub, B_inv, B_cprime );

                    Matrix<ELEMENTTYPE> blankcell = _make_diag( n );
                    std::vector<Matrix<ELEMENTTYPE>> U( m, blankcell );
                    U.front() = gamma;
                    U.back()  = new_mat->get_block( m - 1, 0 );

                    Matrix<ELEMENTTYPE> V_last
                        = new_mat->get_block( 0, m - 1 ) * igamma;

                    // Precompute Q = B^{-1} U and (I + V^T Q)^{-1} once
                    std::vector<Matrix<ELEMENTTYPE>> Q
                        = _solve_factored( B_sub, B_inv, B_cprime, U );

                    // Only V[0] = I and V[m-1] = V_last are nonzero
                    Matrix<ELEMENTTYPE> vTq = eye + Q.front() + V_last * Q.back();
                    for (size_t k = 0; k < n; ++k) {
                        if (NCPA::constants::is_zero( vTq.get( k, k ) )) {
                            throw std::runtime_error(
                                "block_outrigger_linear_system_solver: "
                                "Sherman-Morrison denominator is singular" );
                        }
                    }
                    Matrix<ELEMENTTYPE> vTq_inv = vTq.inverse();

                    _blocktype            = new_mat->block_type();
                    _mat                  = std::move( new_mat );
                    _B_sub                = std::move( B_sub );
                    _B_inv                = std::move( B_inv );
                    _B_cprime             = std::move( B_cprime );
                    _V_last               = std::move( V_last );
                    _Q                    = std::move( Q );
                    _vTq_inv              = std::move( vTq_inv );
                    _use_sherman_morrison = true;
                    return *this;
                }

                /**
                 * @brief Solves \f$A x = b\f$ using the cached block Thomas
                 *        factors and Sherman-Morrison update.
                 * @param b Right-hand-side vector matching the total matrix
                 *          dimension.
                 * @return Solution vector \f$x\f$.
                 * @throws std::logic_error      If the solver is not ready.
                 * @throws std::invalid_argument If `b.size()` does not match
                 *                               the matrix row count.
                 */
                virtual Vector<ELEMENTTYPE> solve(
                    const Vector<ELEMENTTYPE>& b ) override {
                    if (!this->ready()) {
                        throw std::logic_error(
                            "block_outrigger_linear_system_solver: System "
                            "matrix has not been set!" );
                    }
                    if (b.size() != _mat->rows()) {
                        throw std::invalid_argument(
                            "Size mismatch between matrix and vector "
                            "arguments" );
                    }

                    const size_t m = _mat->block_rows();
                    const size_t n = _mat->rows_per_block();

                    if (m == 1) {
                        return _B_inv[ 0 ] * b;
                    }

                    Matrix<ELEMENTTYPE> blankcell = _make_diag( n );
                    std::vector<Matrix<ELEMENTTYPE>> D( m, blankcell );
                    for (size_t i = 0; i < m; ++i) {
                        D[ i ].set_diagonal( b.subvector( n * i, n ) );
                    }

                    // Solve B * Y = D using cached factors
                    std::vector<Matrix<ELEMENTTYPE>> Y
                        = _solve_factored( _B_sub, _B_inv, _B_cprime, D );

                    Vector<ELEMENTTYPE> X = b;
                    X.zero();

                    if (!_use_sherman_morrison) {
                        for (size_t i = 0; i < m; ++i) {
                            for (size_t k = 0; k < n; ++k) {
                                X.set( i * n + k, Y[ i ].get( k, k ) );
                            }
                        }
                        return X;
                    }

                    // Sherman-Morrison update in O(m * n):
                    // vTy = V^T Y = Y[0] + V_last * Y[m-1]
                    // scale = (I + V^T Q)^{-1} (V^T Y)
                    // X[i] = Y[i] - Q[i] * scale
                    Matrix<ELEMENTTYPE> vTy = Y.front() + _V_last * Y.back();
                    Matrix<ELEMENTTYPE> sm_scale = _vTq_inv * vTy;

                    for (size_t i = 0; i < m; ++i) {
                        for (size_t k = 0; k < n; ++k) {
                            X.set( i * n + k,
                                   Y[ i ].get( k, k )
                                       - _Q[ i ].get( k, k )
                                             * sm_scale.get( k, k ) );
                        }
                    }
                    return X;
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
                virtual Vector<ELEMENTTYPE> solve(
                    const Matrix<ELEMENTTYPE>& b ) override {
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
                matrix_t _blocktype = matrix_t::INVALID;
                std::unique_ptr<BlockMatrix<ELEMENTTYPE>> _mat;
                std::vector<Matrix<ELEMENTTYPE>> _B_sub;
                std::vector<Matrix<ELEMENTTYPE>> _B_inv;
                std::vector<Matrix<ELEMENTTYPE>> _B_cprime;
                Matrix<ELEMENTTYPE> _V_last;
                std::vector<Matrix<ELEMENTTYPE>> _Q;
                Matrix<ELEMENTTYPE> _vTq_inv;
                bool _use_sherman_morrison = false;

                static Matrix<ELEMENTTYPE> _make_diag( size_t n ) {
                    Matrix<ELEMENTTYPE> m(
                        std::make_unique<band_diagonal_matrix<ELEMENTTYPE>>(
                            n, n ) );
                    return m;
                }

                static void _check_block_is_diagonal(
                    const block_matrix<ELEMENTTYPE>& mat, size_t r, size_t c ) {
                    if (!mat.get_block( r, c ).is_diagonal()) {
                        std::ostringstream oss;
                        oss << "Block [ " << r << ", " << c
                            << " ] is not diagonal!";
                        throw std::invalid_argument( oss.str() );
                    }
                }

                static void _factor_block_tridiagonal(
                    const BlockMatrix<ELEMENTTYPE>& A,
                    std::vector<Matrix<ELEMENTTYPE>>& B_sub,
                    std::vector<Matrix<ELEMENTTYPE>>& B_inv,
                    std::vector<Matrix<ELEMENTTYPE>>& B_cprime ) {
                    const size_t m = A.block_rows();
                    B_sub.resize( m > 1 ? m - 1 : 0 );
                    B_inv.resize( m );
                    B_cprime.resize( m > 1 ? m - 1 : 0 );

                    B_inv[ 0 ] = A.get_block( 0, 0 ).inverse();
                    if (m > 1) {
                        B_cprime[ 0 ] = B_inv[ 0 ] * A.get_block( 0, 1 );
                        for (size_t i = 1; i < m; ++i) {
                            B_sub[ i - 1 ] = A.get_block( i, i - 1 );
                            B_inv[ i ] = ( A.get_block( i, i )
                                           - B_sub[ i - 1 ] * B_cprime[ i - 1 ] )
                                             .inverse();
                            if (i + 1 < m) {
                                B_cprime[ i ]
                                    = B_inv[ i ] * A.get_block( i, i + 1 );
                            }
                        }
                    }
                }

                static std::vector<Matrix<ELEMENTTYPE>> _solve_factored(
                    const std::vector<Matrix<ELEMENTTYPE>>& B_sub,
                    const std::vector<Matrix<ELEMENTTYPE>>& B_inv,
                    const std::vector<Matrix<ELEMENTTYPE>>& B_cprime,
                    const std::vector<Matrix<ELEMENTTYPE>>& D ) {
                    const size_t m = D.size();
                    std::vector<Matrix<ELEMENTTYPE>> Dprime( m );
                    Dprime[ 0 ] = B_inv[ 0 ] * D[ 0 ];
                    for (size_t i = 1; i < m; ++i) {
                        Dprime[ i ] = B_inv[ i ]
                                    * ( D[ i ]
                                        - B_sub[ i - 1 ] * Dprime[ i - 1 ] );
                    }
                    std::vector<Matrix<ELEMENTTYPE>> X( m );
                    X[ m - 1 ] = Dprime[ m - 1 ];
                    for (size_t ii = m - 1; ii > 0; --ii) {
                        const size_t i = ii - 1;
                        X[ i ] = Dprime[ i ] - B_cprime[ i ] * X[ i + 1 ];
                    }
                    return X;
                }
        };
    }  // namespace linear
}  // namespace NCPA

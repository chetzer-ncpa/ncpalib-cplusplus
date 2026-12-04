#pragma once

/**
 * @file block_tridiagonal_linear_system_solver.hpp
 * @brief Block Thomas algorithm solver for block-tridiagonal linear systems
 *        with cached Schur-complement inverses.
 */

#include "NCPA/arrays.hpp"
#include "NCPA/linearalgebra/abstract_linear_system_solver.hpp"
#include "NCPA/linearalgebra/BlockMatrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class block_tridiagonal_linear_system_solver<
                ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Cloneable<
                  block_tridiagonal_linear_system_solver<ELEMENTTYPE>,
                  abstract_linear_system_solver<ELEMENTTYPE>> {
                friend class block_outrigger_linear_system_solver<ELEMENTTYPE>;

            public:
                block_tridiagonal_linear_system_solver() = default;

                explicit block_tridiagonal_linear_system_solver(
                    matrix_t blocktype ) :
                    _blocktype { blocktype } {
                    this->init();
                }

                block_tridiagonal_linear_system_solver(
                    const block_tridiagonal_linear_system_solver<ELEMENTTYPE>&
                        other ) :
                    Cloneable<
                        block_tridiagonal_linear_system_solver<ELEMENTTYPE>,
                        abstract_linear_system_solver<ELEMENTTYPE>>( other ),
                    _blocktype { other._blocktype },
                    _B_inv { other._B_inv },
                    _C_prime { other._C_prime } {
                    if (other._mat) {
                        _mat = std::make_unique<BlockMatrix<ELEMENTTYPE>>(
                            *other._mat );
                    }
                }

                block_tridiagonal_linear_system_solver(
                    block_tridiagonal_linear_system_solver<ELEMENTTYPE>&&
                        source ) noexcept {
                    swap( *this, source );
                }

                virtual ~block_tridiagonal_linear_system_solver() = default;

                friend void swap(
                    block_tridiagonal_linear_system_solver<ELEMENTTYPE>& a,
                    block_tridiagonal_linear_system_solver<ELEMENTTYPE>&
                        b ) noexcept {
                    using std::swap;
                    swap(
                        static_cast<Cloneable<
                            block_tridiagonal_linear_system_solver<ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>( a ),
                        static_cast<Cloneable<
                            block_tridiagonal_linear_system_solver<ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>(
                            b ) );
                    swap( a._blocktype, b._blocktype );
                    swap( a._mat, b._mat );
                    swap( a._B_inv, b._B_inv );
                    swap( a._C_prime, b._C_prime );
                }

                block_tridiagonal_linear_system_solver<ELEMENTTYPE>& operator=(
                    block_tridiagonal_linear_system_solver<ELEMENTTYPE>
                        other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                virtual bool ready() const override {
                    return static_cast<bool>( _mat ) && !_B_inv.empty();
                }

                virtual block_tridiagonal_linear_system_solver<ELEMENTTYPE>&
                    clear() override {
                    _mat.reset();
                    _B_inv.clear();
                    _C_prime.clear();
                    this->init();
                    return *this;
                }

                virtual block_tridiagonal_linear_system_solver<ELEMENTTYPE>&
                    init() {
                    if (_blocktype != matrix_t::INVALID) {
                        _mat = std::make_unique<BlockMatrix<ELEMENTTYPE>>(
                            _blocktype );
                    }
                    return *this;
                }

                virtual block_tridiagonal_linear_system_solver<ELEMENTTYPE>&
                    set_system_matrix( const Matrix<ELEMENTTYPE>& M,
                                       bool check = true ) override {
                    const auto *bm_ptr
                        = dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                            M.internal() );
                    if (!bm_ptr) {
                        throw std::logic_error(
                            "Block tridiagonal solver only works for block "
                            "matrices" );
                    }
                    if (bm_ptr->is_empty()) {
                        throw std::invalid_argument(
                            "System block matrix is empty!" );
                    }
                    if (check) {
                        if (!bm_ptr->is_square()) {
                            throw std::logic_error(
                                "System matrix must be square!" );
                        }
                        if (bm_ptr->block_rows() != bm_ptr->block_columns()
                            || bm_ptr->rows_per_block()
                                   != bm_ptr->columns_per_block()) {
                            throw std::logic_error(
                                "System matrix must be block-square with "
                                "square blocks!" );
                        }
                        if (!bm_ptr->is_block_tridiagonal()) {
                            throw std::logic_error(
                                "System matrix must be block tridiagonal!" );
                        }
                    }

                    auto new_mat
                        = std::make_unique<BlockMatrix<ELEMENTTYPE>>( *bm_ptr );
                    const size_t nblocks = new_mat->block_rows();

                    // Precompute block Thomas Schur-complement inverses once
                    std::vector<Matrix<ELEMENTTYPE>> B_inv( nblocks );
                    std::vector<Matrix<ELEMENTTYPE>> C_prime(
                        nblocks > 1 ? nblocks - 1 : 0 );

                    B_inv[ 0 ] = new_mat->get_block( 0, 0 ).inverse();
                    if (nblocks > 1) {
                        C_prime[ 0 ] = B_inv[ 0 ] * new_mat->get_block( 0, 1 );
                        for (size_t i = 1; i < nblocks; ++i) {
                            const Matrix<ELEMENTTYPE>& Ai
                                = new_mat->get_block( i, i - 1 );
                            const Matrix<ELEMENTTYPE>& Bi
                                = new_mat->get_block( i, i );
                            B_inv[ i ] = ( Bi - Ai * C_prime[ i - 1 ] )
                                             .inverse();
                            if (i + 1 < nblocks) {
                                C_prime[ i ]
                                    = B_inv[ i ]
                                    * new_mat->get_block( i, i + 1 );
                            }
                        }
                    }

                    _blocktype = new_mat->block_type();
                    _mat       = std::move( new_mat );
                    _B_inv     = std::move( B_inv );
                    _C_prime   = std::move( C_prime );
                    return *this;
                }

                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Vector<ELEMENTTYPE>& b ) override {
                    if (!this->ready()) {
                        throw std::logic_error(
                            "block_tridiagonal_linear_system_solver: System "
                            "matrix has not been set!" );
                    }
                    const size_t N = b.size();
                    if (N != _mat->rows()) {
                        std::ostringstream oss;
                        oss << "solver: size mismatch between system matrix "
                               "size ["
                            << _mat->rows() << "x" << _mat->columns()
                            << "] and input vector size " << b.size();
                        throw std::logic_error( oss.str() );
                    }

                    const size_t blocksize = _mat->rows_per_block();
                    const size_t nblocks   = _mat->block_rows();

                    if (nblocks == 1) {
                        return _B_inv[ 0 ] * b;
                    }

                    // Forward block sweep using cached B_inv
                    std::vector<Vector<ELEMENTTYPE>> Riss( nblocks );
                    Riss[ 0 ] = _B_inv[ 0 ] * b.subvector( 0, blocksize );
                    for (size_t i = 1; i < nblocks; ++i) {
                        const Matrix<ELEMENTTYPE>& Ai
                            = _mat->get_block( i, i - 1 );
                        Vector<ELEMENTTYPE> Ri
                            = b.subvector( i * blocksize, blocksize );
                        Riss[ i ]
                            = _B_inv[ i ] * ( Ri - ( Ai * Riss[ i - 1 ] ) );
                    }

                    // Back substitution using cached C_prime
                    Vector<ELEMENTTYPE> x = b;
                    x.zero();
                    Vector<ELEMENTTYPE> x_next = Riss.back();
                    x.splice( x_next, ( nblocks - 1 ) * blocksize, blocksize );

                    for (size_t ii = nblocks - 1; ii > 0; --ii) {
                        const size_t i = ii - 1;
                        Vector<ELEMENTTYPE> x_cur
                            = Riss[ i ] - ( _C_prime[ i ] * x_next );
                        x.splice( x_cur, i * blocksize, blocksize );
                        x_next = std::move( x_cur );
                    }
                    return x;
                }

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

            protected:
                BlockMatrix<ELEMENTTYPE>& internal() { return *_mat; }

            private:
                matrix_t _blocktype = matrix_t::INVALID;
                std::unique_ptr<BlockMatrix<ELEMENTTYPE>> _mat;
                std::vector<Matrix<ELEMENTTYPE>> _B_inv;
                std::vector<Matrix<ELEMENTTYPE>> _C_prime;
        };
    }  // namespace linear
}  // namespace NCPA

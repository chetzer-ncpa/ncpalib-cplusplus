#pragma once

/**
 * @file basic_band_diagonal_linear_system_solver.hpp
 * @brief Linear system solver specialized for band-diagonal matrices.
 */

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

        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class basic_band_diagonal_linear_system_solver<
                ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Cloneable<
                  basic_band_diagonal_linear_system_solver<ELEMENTTYPE>,
                  abstract_linear_system_solver<ELEMENTTYPE>> {
            public:
                basic_band_diagonal_linear_system_solver() = default;

                basic_band_diagonal_linear_system_solver(
                    const basic_band_diagonal_linear_system_solver<
                        ELEMENTTYPE>& other ) :
                    Cloneable<
                        basic_band_diagonal_linear_system_solver<ELEMENTTYPE>,
                        abstract_linear_system_solver<ELEMENTTYPE>>( other ),
                    _lu { other._lu } {}

                basic_band_diagonal_linear_system_solver(
                    basic_band_diagonal_linear_system_solver<ELEMENTTYPE>&&
                        source ) noexcept {
                    swap( *this, source );
                }

                virtual ~basic_band_diagonal_linear_system_solver() = default;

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

                basic_band_diagonal_linear_system_solver<ELEMENTTYPE>&
                    operator=(
                        basic_band_diagonal_linear_system_solver<ELEMENTTYPE>
                            other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                virtual bool ready() const override {
                    return static_cast<bool>( _lu );
                }

                virtual abstract_linear_system_solver<ELEMENTTYPE>& clear()
                    override {
                    _lu.clear();
                    return *this;
                }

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

#pragma once

/**
 * @file basic_linear_system_solver.hpp
 * @brief General dense linear system solver using pivoted LU decomposition.
 */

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

        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class basic_linear_system_solver<ELEMENTTYPE,
                                             _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Cloneable<basic_linear_system_solver<ELEMENTTYPE>,
                               abstract_linear_system_solver<ELEMENTTYPE>> {
            public:
                basic_linear_system_solver() = default;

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

                basic_linear_system_solver(
                    basic_linear_system_solver<ELEMENTTYPE>&&
                        source ) noexcept {
                    swap( *this, source );
                }

                virtual ~basic_linear_system_solver() = default;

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

                basic_linear_system_solver<ELEMENTTYPE>& operator=(
                    basic_linear_system_solver<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                virtual bool ready() const override {
                    return static_cast<bool>( _mat )
                        && static_cast<bool>( _lu );
                }

                virtual abstract_linear_system_solver<ELEMENTTYPE>& clear()
                    override {
                    _mat.reset();
                    _lu.clear();
                    return *this;
                }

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

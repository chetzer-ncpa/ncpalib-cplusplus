#pragma once

/**
 * @file basic_tridiagonal_linear_system_solver.hpp
 * @brief \f$O(N)\f$ Thomas-algorithm solver for tridiagonal linear systems
 *        with cached factorization across multiple right-hand sides.
 */

#include "NCPA/arrays.hpp"
#include "NCPA/linearalgebra/abstract_linear_system_solver.hpp"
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
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class basic_tridiagonal_linear_system_solver<
                ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Cloneable<
                  basic_tridiagonal_linear_system_solver<ELEMENTTYPE>,
                  abstract_linear_system_solver<ELEMENTTYPE>> {
            public:
                basic_tridiagonal_linear_system_solver() = default;

                basic_tridiagonal_linear_system_solver(
                    const basic_tridiagonal_linear_system_solver<ELEMENTTYPE>&
                        other ) :
                    Cloneable<
                        basic_tridiagonal_linear_system_solver<ELEMENTTYPE>,
                        abstract_linear_system_solver<ELEMENTTYPE>>( other ),
                    _upper { other._upper },
                    _vec { other._vec },
                    _mult { other._mult } {
                    if (other._mat) {
                        _mat = other._mat->clone();
                    }
                }

                basic_tridiagonal_linear_system_solver(
                    basic_tridiagonal_linear_system_solver<ELEMENTTYPE>&&
                        source ) noexcept {
                    swap( *this, source );
                }

                virtual ~basic_tridiagonal_linear_system_solver() = default;

                friend void swap(
                    basic_tridiagonal_linear_system_solver<ELEMENTTYPE>& a,
                    basic_tridiagonal_linear_system_solver<ELEMENTTYPE>&
                        b ) noexcept {
                    using std::swap;
                    swap(
                        static_cast<Cloneable<
                            basic_tridiagonal_linear_system_solver<ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>( a ),
                        static_cast<Cloneable<
                            basic_tridiagonal_linear_system_solver<ELEMENTTYPE>,
                            abstract_linear_system_solver<ELEMENTTYPE>>&>(
                            b ) );
                    swap( a._mat, b._mat );
                    swap( a._upper, b._upper );
                    swap( a._vec, b._vec );
                    swap( a._mult, b._mult );
                }

                basic_tridiagonal_linear_system_solver<ELEMENTTYPE>& operator=(
                    basic_tridiagonal_linear_system_solver<ELEMENTTYPE>
                        other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                virtual bool ready() const override {
                    return static_cast<bool>( _mat ) && !_vec.empty();
                }

                virtual abstract_linear_system_solver<ELEMENTTYPE>& clear()
                    override {
                    _mat.reset();
                    _upper.clear();
                    _vec.clear();
                    _mult.clear();
                    return *this;
                }

                virtual abstract_linear_system_solver<ELEMENTTYPE>&
                    set_system_matrix( const Matrix<ELEMENTTYPE>& M,
                                       bool check = true ) override {
                    if (!M || M.is_empty()) {
                        throw std::invalid_argument(
                            "basic_tridiagonal_linear_system_solver: System "
                            "matrix is empty or uninitialized!" );
                    }
                    if (check) {
                        if (!M.is_square()) {
                            throw std::logic_error(
                                "System matrix must be square!" );
                        }
                        if (!M.is_tridiagonal()) {
                            throw std::logic_error(
                                "System matrix must be tridiagonal!" );
                        }
                    }

                    const size_t L = M.rows();
                    std::vector<ELEMENTTYPE> diag
                        = M.get_diagonal( 0 )->as_std();
                    std::vector<ELEMENTTYPE> vec( L );
                    std::vector<ELEMENTTYPE> mult;
                    std::vector<ELEMENTTYPE> upper;

                    if (NCPA::constants::is_zero( diag[ 0 ] )) {
                        throw std::range_error(
                            "First diagonal element is zero." );
                    }
                    vec[ 0 ] = diag[ 0 ];

                    if (L > 1) {
                        std::vector<ELEMENTTYPE> lower
                            = M.get_diagonal( -1 )->as_std();
                        upper = M.get_diagonal( 1 )->as_std();
                        mult.resize( L - 1 );
                        for (size_t i = 1; i < L; ++i) {
                            mult[ i - 1 ] = lower[ i - 1 ] / vec[ i - 1 ];
                            vec[ i ] = diag[ i ] - upper[ i - 1 ] * mult[ i - 1 ];
                            if (NCPA::constants::is_zero( vec[ i ] )) {
                                throw std::invalid_argument(
                                    "Matrix needs to be pivoted or is "
                                    "singular" );
                            }
                        }
                    }

                    _mat   = M.clone();
                    _upper = std::move( upper );
                    _vec   = std::move( vec );
                    _mult  = std::move( mult );
                    return *this;
                }

                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Vector<ELEMENTTYPE>& b ) override {
                    if (!this->ready()) {
                        throw std::logic_error(
                            "basic_tridiagonal_linear_system_solver: System "
                            "matrix has not been set!" );
                    }
                    const size_t L = _vec.size();
                    if (b.size() != L) {
                        std::ostringstream oss;
                        oss << "solver: size mismatch between system matrix "
                               "size ["
                            << _mat->rows() << "x" << _mat->columns()
                            << "] and input vector size " << b.size();
                        throw std::logic_error( oss.str() );
                    }

                    Vector<ELEMENTTYPE> x = b;
                    x.resize( L ).zero();
                    std::vector<ELEMENTTYPE> xv( L );

                    if (L == 1) {
                        xv[ 0 ] = b.get( 0 ) / _vec[ 0 ];
                        x.set( xv );
                        return x;
                    }

                    // Forward sweep using cached multipliers
                    xv[ 0 ] = b.get( 0 );
                    for (size_t i = 1; i < L; ++i) {
                        xv[ i ] = b.get( i ) - _mult[ i - 1 ] * xv[ i - 1 ];
                    }

                    // Back substitution using cached pivots
                    xv[ L - 1 ] /= _vec[ L - 1 ];
                    for (size_t ii = L - 1; ii > 0; --ii) {
                        const size_t i = ii - 1;
                        xv[ i ]
                            = ( xv[ i ] - _upper[ i ] * xv[ i + 1 ] ) / _vec[ i ];
                    }
                    x.set( xv );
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

            private:
                std::unique_ptr<NCPA::linear::Matrix<ELEMENTTYPE>> _mat;
                std::vector<ELEMENTTYPE> _upper;
                std::vector<ELEMENTTYPE> _vec;
                std::vector<ELEMENTTYPE> _mult;
        };
    }  // namespace linear
}  // namespace NCPA

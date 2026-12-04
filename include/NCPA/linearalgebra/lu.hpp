#pragma once

/**
 * @file lu.hpp
 * @brief Dense pivoted LU decomposition and band-diagonal LU decomposition.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * Matrix<double> A = MatrixFactory<double>::build( matrix_t::DENSE, 3, 3 );
 * // ... populate A ...
 * LUDecomposition<double> lu;
 * lu.decompose( A ); // partial pivoting enabled by default
 * // P * A == L * U
 * @endcode
 */

#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/dense_matrix.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>

#ifndef LU_DECOMPOSITION_TOLERANCE
#  define LU_DECOMPOSITION_TOLERANCE 1.0e-14
#endif

namespace NCPA {
    namespace linear {
        template<typename ELEMENTTYPE>
        class LUDecomposition {
            public:
                LUDecomposition() :
                    _tolerance { NCPA::math::one<ELEMENTTYPE>()
                                 * static_cast<ELEMENTTYPE>(
                                     LU_DECOMPOSITION_TOLERANCE ) } {}

                LUDecomposition( const LUDecomposition<ELEMENTTYPE>& other ) :
                    _tolerance { other._tolerance },
                    _lower { other._lower },
                    _upper { other._upper },
                    _permutation { other._permutation },
                    _perm_indices { other._perm_indices },
                    _pivot_sign { other._pivot_sign } {}

                LUDecomposition(
                    LUDecomposition<ELEMENTTYPE>&& other ) noexcept :
                    LUDecomposition<ELEMENTTYPE>() {
                    swap( *this, other );
                }

                virtual ~LUDecomposition() = default;

                LUDecomposition<ELEMENTTYPE>& operator=(
                    LUDecomposition<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                virtual LUDecomposition<ELEMENTTYPE>& clear() {
                    _lower.clear();
                    _upper.clear();
                    _permutation.clear();
                    _perm_indices.clear();
                    _pivot_sign = 1;
                    return *this;
                }

                friend void swap(
                    LUDecomposition<ELEMENTTYPE>& a,
                    LUDecomposition<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( a._lower, b._lower );
                    swap( a._upper, b._upper );
                    swap( a._permutation, b._permutation );
                    swap( a._tolerance, b._tolerance );
                    swap( a._perm_indices, b._perm_indices );
                    swap( a._pivot_sign, b._pivot_sign );
                }

                virtual explicit operator bool() const {
                    return ( _upper && _lower && _permutation
                             && !_upper.is_empty() && !_lower.is_empty()
                             && !_permutation.is_empty() );
                }

                virtual LUDecomposition<ELEMENTTYPE>& set_tolerance(
                    ELEMENTTYPE tol ) {
                    _tolerance = tol;
                    return *this;
                }

                virtual ELEMENTTYPE tolerance() const { return _tolerance; }

                virtual int pivot_sign() const { return _pivot_sign; }

                virtual const std::vector<size_t>& permutation_indices() const {
                    return _perm_indices;
                }

                virtual LUDecomposition<ELEMENTTYPE>& decompose(
                    const Matrix<ELEMENTTYPE>& base, bool pivot = true ) {
                    if (!base) {
                        throw std::logic_error(
                            "LUDecomposition.decompose(): base matrix has not "
                            "been set up!" );
                    }
                    if (!base.is_square()) {
                        throw std::logic_error(
                            "LUDecomposition.decompose(): Base matrix must be "
                            "square" );
                    }
                    const size_t N = base.rows();
                    this->clear();
                    _lower = Matrix<ELEMENTTYPE>(
                        std::make_unique<dense_matrix<ELEMENTTYPE>>( N, N ) );
                    _upper = Matrix<ELEMENTTYPE>(
                        std::make_unique<dense_matrix<ELEMENTTYPE>>( N, N ) );
                    _permutation = Matrix<ELEMENTTYPE>(
                        std::make_unique<dense_matrix<ELEMENTTYPE>>( N, N ) );
                    _upper.copy( base );
                    _permutation.identity( N, N );
                    _perm_indices.resize( N );
                    std::iota( _perm_indices.begin(), _perm_indices.end(),
                               size_t { 0 } );
                    _pivot_sign = 1;

                    if (N == 0) {
                        return *this;
                    }

                    const double tol      = std::abs( _tolerance );
                    const ELEMENTTYPE z0  = NCPA::math::zero<ELEMENTTYPE>();
                    const ELEMENTTYPE one = NCPA::math::one<ELEMENTTYPE>();

                    for (size_t k = 0; k < N; ++k) {
                        if (pivot) {
                            size_t pivotRow = k;
                            double maxAbs   = std::abs( _upper.get( k, k ) );
                            for (size_t i = k + 1; i < N; ++i) {
                                const double curAbs
                                    = std::abs( _upper.get( i, k ) );
                                if (curAbs > maxAbs) {
                                    maxAbs   = curAbs;
                                    pivotRow = i;
                                }
                            }
                            if (maxAbs <= tol) {
                                clear();
                                throw std::invalid_argument(
                                    "LUDecomposition.decompose(): Matrix is "
                                    "singular or degenerate" );
                            }
                            if (pivotRow != k) {
                                NCPA_DEBUG << "Pivoting rows " << k << " and "
                                           << pivotRow << std::endl;
                                _upper.swap_rows( k, pivotRow );
                                _lower.swap_rows( k, pivotRow );
                                _permutation.swap_rows( k, pivotRow );
                                std::swap( _perm_indices[ k ],
                                           _perm_indices[ pivotRow ] );
                                _pivot_sign = -_pivot_sign;
                            }
                        } else {
                            if (std::abs( _upper.get( k, k ) ) <= tol) {
                                clear();
                                throw std::invalid_argument(
                                    "LUDecomposition.decompose(): Zero pivot "
                                    "encountered; enable pivoting" );
                            }
                        }

                        const ELEMENTTYPE u_kk = _upper.get( k, k );
                        for (size_t i = k + 1; i < N; ++i) {
                            const ELEMENTTYPE ratio = _upper.get( i, k ) / u_kk;
                            _lower.set( i, k, ratio );
                            _upper.set( i, k, z0 );
                            if (!NCPA::constants::is_zero( ratio )) {
                                for (size_t j = k + 1; j < N; ++j) {
                                    const ELEMENTTYPE diff
                                        = _upper.get( i, j )
                                        - ratio * _upper.get( k, j );
                                    _upper.set( i, j, diff );
                                }
                            }
                        }
                    }
                    for (size_t k = 0; k < N; ++k) {
                        _lower.set( k, k, one );
                    }
                    return *this;
                }

                virtual Matrix<ELEMENTTYPE>& lower() { return _lower; }

                virtual Matrix<ELEMENTTYPE>& upper() { return _upper; }

                virtual Matrix<ELEMENTTYPE>& permutation() {
                    return _permutation;
                }

            protected:
                ELEMENTTYPE _tolerance;
                Matrix<ELEMENTTYPE> _lower, _upper, _permutation;
                std::vector<size_t> _perm_indices;
                int _pivot_sign = 1;
        };

        template<typename ELEMENTTYPE>
        class BandDiagonalLUDecomposition
            : public LUDecomposition<ELEMENTTYPE> {
            public:
                friend class basic_band_diagonal_linear_system_solver<
                    ELEMENTTYPE>;

                BandDiagonalLUDecomposition() :
                    LUDecomposition<ELEMENTTYPE>() {}

                BandDiagonalLUDecomposition(
                    const BandDiagonalLUDecomposition<ELEMENTTYPE>& other ) :
                    LUDecomposition<ELEMENTTYPE>( other ),
                    _A { other._A } {}

                BandDiagonalLUDecomposition(
                    BandDiagonalLUDecomposition<ELEMENTTYPE>&&
                        other ) noexcept :
                    BandDiagonalLUDecomposition<ELEMENTTYPE>() {
                    swap( *this, other );
                }

                virtual ~BandDiagonalLUDecomposition() = default;

                BandDiagonalLUDecomposition<ELEMENTTYPE>& operator=(
                    BandDiagonalLUDecomposition<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                friend void swap(
                    BandDiagonalLUDecomposition<ELEMENTTYPE>& a,
                    BandDiagonalLUDecomposition<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<LUDecomposition<ELEMENTTYPE>&>( a ),
                          static_cast<LUDecomposition<ELEMENTTYPE>&>( b ) );
                    swap( a._A, b._A );
                }

                virtual explicit operator bool() const override {
                    return !_A.is_empty();
                }

                virtual BandDiagonalLUDecomposition<ELEMENTTYPE>& clear()
                    override {
                    LUDecomposition<ELEMENTTYPE>::clear();
                    _A.clear();
                    return *this;
                }

                virtual BandDiagonalLUDecomposition<ELEMENTTYPE>& decompose(
                    const Matrix<ELEMENTTYPE>& Mbase,
                    bool /*pivot*/ = false ) override {
                    if (!Mbase) {
                        throw std::logic_error(
                            "BandDiagonalLUDecomposition.decompose(): base "
                            "matrix has not been set up!" );
                    }
                    if (!Mbase.is_band_diagonal()) {
                        throw std::logic_error(
                            "BandDiagonalLUDecomposition.decompose(): Base "
                            "matrix must be band-diagonal" );
                    }
                    if (!Mbase.is_square()) {
                        throw std::logic_error(
                            "BandDiagonalLUDecomposition.decompose(): Base "
                            "matrix must be square" );
                    }

                    this->clear();
                    if (const auto *bdm_ptr = dynamic_cast<
                            const band_diagonal_matrix<ELEMENTTYPE> *>(
                            Mbase.internal() )) {
                        _A.copy( *bdm_ptr );
                    } else {
                        _A.resize( Mbase.rows(), Mbase.columns() );
                        const std::vector<int> diags = Mbase.diagonals();
                        for (int d : diags) {
                            _A.set_diagonal(
                                Mbase.get_diagonal( d )->as_std(), d );
                        }
                    }

                    const size_t nrows = _A.rows();
                    this->_perm_indices.resize( nrows );
                    std::iota( this->_perm_indices.begin(),
                               this->_perm_indices.end(), size_t { 0 } );
                    this->_pivot_sign = 1;

                    if (nrows <= 1) {
                        if (nrows == 1
                            && std::abs( _A.get( 0, 0 ) )
                                   <= std::abs( this->_tolerance )) {
                            this->clear();
                            throw std::runtime_error(
                                "BandDiagonalLUDecomposition.decompose(): "
                                "Zero pivot encountered" );
                        }
                        return *this;
                    }

                    const size_t lbw = _A.lower_bandwidth();
                    const size_t ubw = _A.upper_bandwidth();
                    const double tol = std::abs( this->_tolerance );

                    for (size_t k = 0; k + 1 < nrows; ++k) {
                        const ELEMENTTYPE piv = _A.get( k, k );
                        if (std::abs( piv ) <= tol) {
                            this->clear();
                            throw std::runtime_error(
                                "BandDiagonalLUDecomposition.decompose(): "
                                "Zero pivot encountered" );
                        }
                        const size_t imax = std::min( k + lbw + 1, nrows );
                        const size_t jmax = std::min( k + ubw + 1, nrows );
                        for (size_t i = k + 1; i < imax; ++i) {
                            const ELEMENTTYPE mult = _A.get( i, k ) / piv;
                            _A.set( i, k, mult );
                            if (!NCPA::constants::is_zero( mult )) {
                                for (size_t j = k + 1; j < jmax; ++j) {
                                    _A.set( i, j,
                                            _A.get( i, j )
                                                - mult * _A.get( k, j ) );
                                }
                            }
                        }
                    }
                    if (std::abs( _A.get( nrows - 1, nrows - 1 ) ) <= tol) {
                        this->clear();
                        throw std::runtime_error(
                            "BandDiagonalLUDecomposition.decompose(): Zero "
                            "pivot encountered on final row" );
                    }
                    return *this;
                }

                virtual Matrix<ELEMENTTYPE>& lower() override {
                    if (_A.is_empty()) {
                        throw std::logic_error(
                            "Decomposition has not yet been performed" );
                    }
                    if (this->_lower.is_empty()) {
                        this->_lower = Matrix<ELEMENTTYPE>(
                            std::make_unique<
                                band_diagonal_matrix<ELEMENTTYPE>>() );
                        this->_lower.identity( _A.rows(), _A.columns() );
                        const std::vector<int> diags = _A.diagonals();
                        for (int d : diags) {
                            if (d < 0) {
                                this->_lower.set_diagonal(
                                    *_A.get_diagonal( d ), d );
                            }
                        }
                    }
                    return this->_lower;
                }

                virtual Matrix<ELEMENTTYPE>& upper() override {
                    if (_A.is_empty()) {
                        throw std::logic_error(
                            "Decomposition has not yet been performed" );
                    }
                    if (this->_upper.is_empty()) {
                        this->_upper = Matrix<ELEMENTTYPE>(
                            std::make_unique<
                                band_diagonal_matrix<ELEMENTTYPE>>() );
                        this->_upper.resize( _A.rows(), _A.columns() );
                        const std::vector<int> diags = _A.diagonals();
                        for (int d : diags) {
                            if (d >= 0) {
                                this->_upper.set_diagonal(
                                    *_A.get_diagonal( d ), d );
                            }
                        }
                    }
                    return this->_upper;
                }

                virtual Matrix<ELEMENTTYPE>& permutation() override {
                    if (_A.is_empty()) {
                        throw std::logic_error(
                            "Decomposition has not yet been performed" );
                    }
                    if (this->_permutation.is_empty()) {
                        this->_permutation = Matrix<ELEMENTTYPE>(
                            std::make_unique<
                                band_diagonal_matrix<ELEMENTTYPE>>() );
                        this->_permutation.identity( _A.rows(), _A.columns() );
                    }
                    return this->_permutation;
                }

            protected:
                band_diagonal_matrix<ELEMENTTYPE> _A;
        };

    }  // namespace linear
}  // namespace NCPA

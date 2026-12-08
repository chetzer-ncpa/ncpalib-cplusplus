/**
 * @file NCPA/linearalgebra/lu.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Dense pivoted LU decomposition and band-diagonal LU decomposition.
 *
 * Provides `LUDecomposition<ELEMENTTYPE>` for general square matrices
 * (computing \f$P A = L U\f$ with optional partial pivoting) and
 * `BandDiagonalLUDecomposition<ELEMENTTYPE>` for square band-diagonal matrices
 * stored in compact band form without pivoting.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * Matrix<double> A = MatrixFactory<double>::build( matrix_t::DENSE, 3, 3 );
 * A.set( 0, 0, 2.0 ).set( 0, 1, 1.0 ).set( 0, 2, 1.0 );
 * A.set( 1, 0, 4.0 ).set( 1, 1, 3.0 ).set( 1, 2, 3.0 );
 * A.set( 2, 0, 8.0 ).set( 2, 1, 7.0 ).set( 2, 2, 9.0 );
 *
 * LUDecomposition<double> lu;
 * lu.decompose( A ); // partial pivoting enabled by default
 * // P * A == L * U
 * Matrix<double>& L = lu.lower();
 * Matrix<double>& U = lu.upper();
 * Matrix<double>& P = lu.permutation();
 * @endcode
 */
#pragma once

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
/**
 * @brief Default zero-pivot threshold used by `LUDecomposition`.
 */
#  define LU_DECOMPOSITION_TOLERANCE 1.0e-14
#endif

namespace NCPA {
    namespace linear {
        /**
         * @brief Dense LU factorization \f$P A = L U\f$ with optional partial
         *        pivoting.
         *
         * Computes a unit-lower-triangular matrix \f$L\f$, an
         * upper-triangular matrix \f$U\f$, and a row permutation matrix
         * \f$P\f$ satisfying \f$P A = L U\f$.
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the matrix entries.
         */
        template<typename ELEMENTTYPE>
        class LUDecomposition {
            public:
                /**
                 * @brief Constructs an empty LU decomposition initialized with
                 *        the default pivot tolerance.
                 */
                LUDecomposition() :
                    _tolerance { NCPA::math::one<ELEMENTTYPE>()
                                 * static_cast<ELEMENTTYPE>(
                                     LU_DECOMPOSITION_TOLERANCE ) } {}

                /**
                 * @brief Copy constructor.
                 * @param other Decomposition object to copy.
                 */
                LUDecomposition( const LUDecomposition<ELEMENTTYPE>& other ) :
                    _tolerance { other._tolerance },
                    _lower { other._lower },
                    _upper { other._upper },
                    _permutation { other._permutation },
                    _perm_indices { other._perm_indices },
                    _pivot_sign { other._pivot_sign } {}

                /**
                 * @brief Move constructor.
                 * @param other Decomposition object to move from.
                 */
                LUDecomposition(
                    LUDecomposition<ELEMENTTYPE>&& other ) noexcept :
                    LUDecomposition<ELEMENTTYPE>() {
                    swap( *this, other );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~LUDecomposition() = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Decomposition object to assign from.
                 * @return Reference to `*this`.
                 */
                LUDecomposition<ELEMENTTYPE>& operator=(
                    LUDecomposition<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Clears stored factors, permutation data, and resets
                 *        the pivot sign to `+1`.
                 * @return Reference to `*this`.
                 */
                virtual LUDecomposition<ELEMENTTYPE>& clear() {
                    _lower.clear();
                    _upper.clear();
                    _permutation.clear();
                    _perm_indices.clear();
                    _pivot_sign = 1;
                    return *this;
                }

                /**
                 * @brief Exchanges the contents of two `LUDecomposition`
                 *        instances.
                 * @param a First decomposition.
                 * @param b Second decomposition.
                 */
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

                /**
                 * @brief Checks whether a valid non-empty LU decomposition is
                 *        currently stored.
                 * @return `true` if `L`, `U`, and `P` are populated and
                 *         non-empty, `false` otherwise.
                 */
                virtual explicit operator bool() const {
                    return ( _upper && _lower && _permutation
                             && !_upper.is_empty() && !_lower.is_empty()
                             && !_permutation.is_empty() );
                }

                /**
                 * @brief Sets the pivot magnitude tolerance used to detect
                 *        singular matrices.
                 * @param tol Pivot tolerance value (its absolute value is used
                 *            as the threshold).
                 * @return Reference to `*this`.
                 */
                virtual LUDecomposition<ELEMENTTYPE>& set_tolerance(
                    ELEMENTTYPE tol ) {
                    _tolerance = tol;
                    return *this;
                }

                /**
                 * @brief Returns the configured pivot tolerance.
                 * @return Current pivot tolerance value.
                 */
                virtual ELEMENTTYPE tolerance() const { return _tolerance; }

                /**
                 * @brief Returns the sign of the row permutation
                 *        (\f$\det(P) \in \{+1, -1\}\f$).
                 * @return `+1` for an even number of row swaps, `-1` for odd.
                 */
                virtual int pivot_sign() const { return _pivot_sign; }

                /**
                 * @brief Returns the row permutation index vector such that
                 *        row `i` of \f$P A\f$ is row `permutation_indices()[i]`
                 *        of \f$A\f$.
                 * @return Const reference to the permutation index vector.
                 */
                virtual const std::vector<size_t>& permutation_indices() const {
                    return _perm_indices;
                }

                /**
                 * @brief Computes the LU factorization \f$P A = L U\f$ of a
                 *        square matrix.
                 * @param base  Square matrix to decompose.
                 * @param pivot If `true` (default), perform partial pivoting.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If `base` is uninitialized or
                 *                               not square.
                 * @throws std::invalid_argument If a zero/near-zero pivot is
                 *                               encountered (singular matrix).
                 */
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

                /**
                 * @brief Returns the unit lower-triangular factor \f$L\f$.
                 * @return Reference to \f$L\f$.
                 */
                virtual Matrix<ELEMENTTYPE>& lower() { return _lower; }

                /**
                 * @brief Returns the upper-triangular factor \f$U\f$.
                 * @return Reference to \f$U\f$.
                 */
                virtual Matrix<ELEMENTTYPE>& upper() { return _upper; }

                /**
                 * @brief Returns the row permutation matrix \f$P\f$.
                 * @return Reference to \f$P\f$.
                 */
                virtual Matrix<ELEMENTTYPE>& permutation() {
                    return _permutation;
                }

            protected:
                ELEMENTTYPE _tolerance;
                Matrix<ELEMENTTYPE> _lower, _upper, _permutation;
                std::vector<size_t> _perm_indices;
                int _pivot_sign = 1;
        };

        /**
         * @brief In-place band-diagonal LU factorization without pivoting.
         *
         * Stores both the strictly lower multipliers of \f$L\f$ and the
         * upper-triangular entries of \f$U\f$ compactly in a single
         * `band_diagonal_matrix<ELEMENTTYPE>`, materializing separate `lower()`,
         * `upper()`, and `permutation()` matrices lazily on request.
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the matrix entries.
         */
        template<typename ELEMENTTYPE>
        class BandDiagonalLUDecomposition
            : public LUDecomposition<ELEMENTTYPE> {
            public:
                friend class basic_band_diagonal_linear_system_solver<
                    ELEMENTTYPE>;

                /**
                 * @brief Constructs an empty band-diagonal LU decomposition.
                 */
                BandDiagonalLUDecomposition() :
                    LUDecomposition<ELEMENTTYPE>() {}

                /**
                 * @brief Copy constructor.
                 * @param other Band-diagonal LU decomposition to copy.
                 */
                BandDiagonalLUDecomposition(
                    const BandDiagonalLUDecomposition<ELEMENTTYPE>& other ) :
                    LUDecomposition<ELEMENTTYPE>( other ),
                    _A { other._A } {}

                /**
                 * @brief Move constructor.
                 * @param other Band-diagonal LU decomposition to move from.
                 */
                BandDiagonalLUDecomposition(
                    BandDiagonalLUDecomposition<ELEMENTTYPE>&&
                        other ) noexcept :
                    BandDiagonalLUDecomposition<ELEMENTTYPE>() {
                    swap( *this, other );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~BandDiagonalLUDecomposition() = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Band-diagonal LU decomposition to assign from.
                 * @return Reference to `*this`.
                 */
                BandDiagonalLUDecomposition<ELEMENTTYPE>& operator=(
                    BandDiagonalLUDecomposition<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Exchanges the contents of two
                 *        `BandDiagonalLUDecomposition` instances.
                 * @param a First decomposition.
                 * @param b Second decomposition.
                 */
                friend void swap(
                    BandDiagonalLUDecomposition<ELEMENTTYPE>& a,
                    BandDiagonalLUDecomposition<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<LUDecomposition<ELEMENTTYPE>&>( a ),
                          static_cast<LUDecomposition<ELEMENTTYPE>&>( b ) );
                    swap( a._A, b._A );
                }

                /**
                 * @brief Checks whether a band-diagonal factorization is
                 *        currently stored.
                 * @return `true` if the compact band factor matrix is
                 *         non-empty, `false` otherwise.
                 */
                virtual explicit operator bool() const override {
                    return !_A.is_empty();
                }

                /**
                 * @brief Clears the compact band factor storage and any lazily
                 *        materialized `L`, `U`, and `P` factors.
                 * @return Reference to `*this`.
                 */
                virtual BandDiagonalLUDecomposition<ELEMENTTYPE>& clear()
                    override {
                    LUDecomposition<ELEMENTTYPE>::clear();
                    _A.clear();
                    return *this;
                }

                /**
                 * @brief Computes the unpivoted band-diagonal LU factorization
                 *        \f$A = L U\f$.
                 *
                 * Pivoting is not performed (the boolean pivot parameter is
                 * ignored) so that the original band structure is preserved.
                 *
                 * @param Mbase Square band-diagonal matrix to decompose.
                 * @return Reference to `*this`.
                 * @throws std::logic_error   If `Mbase` is uninitialized, not
                 *                            band-diagonal, or not square.
                 * @throws std::runtime_error If a zero/near-zero pivot is
                 *                            encountered.
                 */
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

                /**
                 * @brief Materializes (if needed) and returns the unit
                 *        lower-triangular band factor \f$L\f$.
                 * @return Reference to \f$L\f$.
                 * @throws std::logic_error If `decompose()` has not been
                 *                          called.
                 */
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

                /**
                 * @brief Materializes (if needed) and returns the
                 *        upper-triangular band factor \f$U\f$.
                 * @return Reference to \f$U\f$.
                 * @throws std::logic_error If `decompose()` has not been
                 *                          called.
                 */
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

                /**
                 * @brief Materializes (if needed) and returns the identity
                 *        permutation matrix \f$P = I\f$.
                 * @return Reference to \f$P\f$.
                 * @throws std::logic_error If `decompose()` has not been
                 *                          called.
                 */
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

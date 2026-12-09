/**
 * @file NCPA/linearalgebra/BlockMatrixPolynomial.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Lazy cache of `BlockMatrix` powers and block-matrix polynomial evaluation.
 *
 * Provides `NCPA::linear::BlockMatrixPolynomial<T>`, a container derived from
 * `std::vector<BlockMatrix<T>>` that caches successive powers
 * \f$Q, Q^2, \dots, Q^k\f$ of a square `BlockMatrix<T>` on demand and
 * evaluates block-matrix polynomials \f$c_0 I + \sum_{i=1}^k c_i Q^i\f$.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * BlockMatrix<double> Q( 2, 2, 2, 2, matrix_t::DENSE );
 * Q.identity();
 * Q.scale( 2.0 );
 *
 * BlockMatrixPolynomial<double> poly( Q, 3 );
 * BlockMatrix<double> Q2  = poly.power( 2 );
 * BlockMatrix<double> res = poly.scale_and_sum( std::vector<double>{ 1.0, 0.5, 0.25 } );
 * @endcode
 */
#pragma once

#include "NCPA/linearalgebra/BlockMatrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief Lazy cache of positive integer powers of a `BlockMatrix<T>`
         *        with polynomial evaluation support.
         *
         * Element `at(k - 1)` stores \f$Q^k\f$ for \f$k \ge 1\f$. Powers are
         * computed iteratively as needed via `compute()`, `power()`, or `get()`.
         *
         * @tparam T Numeric element type stored by the underlying block matrices.
         */
        template<typename T>
        class BlockMatrixPolynomial : public std::vector<BlockMatrix<T>> {
            public:
                /**
                 * @brief Constructs an empty block-matrix polynomial cache
                 *        with no base matrix.
                 */
                BlockMatrixPolynomial() = default;

                /**
                 * @brief Constructs a polynomial cache from a base block
                 *        matrix and precomputes powers up to `order`.
                 * @param base  Base block matrix \f$Q\f$ (stored as power 1).
                 * @param order Highest matrix power to precompute (default 1).
                 */
                BlockMatrixPolynomial( const BlockMatrix<T>& base,
                                       size_t order = 1 ) :
                    BlockMatrixPolynomial<T>() {
                    this->set_base( base );
                    if (order > 1) {
                        this->compute( order );
                    }
                }

                /**
                 * @brief Copy constructor.
                 * @param other Block-matrix polynomial cache to copy.
                 */
                BlockMatrixPolynomial(
                    const BlockMatrixPolynomial<T>& other ) :
                    std::vector<BlockMatrix<T>>( other ) {}

                /**
                 * @brief Move constructor.
                 * @param source Block-matrix polynomial cache to move from.
                 */
                BlockMatrixPolynomial(
                    BlockMatrixPolynomial<T>&& source ) noexcept :
                    std::vector<BlockMatrix<T>>() {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~BlockMatrixPolynomial() = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Block-matrix polynomial cache to assign from.
                 * @return Reference to `*this`.
                 */
                BlockMatrixPolynomial<T>& operator=(
                    BlockMatrixPolynomial<T> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Exchanges the contents of two `BlockMatrixPolynomial`
                 *        objects.
                 * @param a First polynomial cache.
                 * @param b Second polynomial cache.
                 */
                friend void swap( BlockMatrixPolynomial<T>& a,
                                  BlockMatrixPolynomial<T>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<std::vector<BlockMatrix<T>>&>( a ),
                          static_cast<std::vector<BlockMatrix<T>>&>( b ) );
                }

                // Contents: this->at(0) = Q, this->at(1) = Q^2, etc.
                /**
                 * @brief Returns the highest matrix power currently cached.
                 * @return Number of cached powers (0 if no base matrix is set).
                 */
                virtual size_t order() const { return this->size(); }

                /**
                 * @brief Ensures that powers \f$Q, Q^2, \dots, Q^{\text{target\_order}}\f$
                 *        are computed and cached.
                 * @param target_order Desired minimum cached order.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If no base matrix has been set.
                 */
                virtual BlockMatrixPolynomial<T>& compute(
                    size_t target_order ) {
                    if (this->empty()) {
                        throw std::logic_error(
                            "BlockMatrixPolynomial.compute(): No base matrix "
                            "set!" );
                    }
                    while (this->size() < target_order) {
                        this->_compute_next_power();
                    }
                    return *this;
                }

                /**
                 * @brief Sets (or replaces) the base block matrix \f$Q\f$ and
                 *        clears any previously cached higher powers.
                 * @param base Base block matrix \f$Q\f$.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrixPolynomial<T>& set_base(
                    const BlockMatrix<T>& base ) {
                    this->assign( 1, base );
                    return *this;
                }

                /**
                 * @brief Alias for `power(size_t)` returning \f$Q^{\text{pow}}\f$.
                 * @param pow Positive exponent (\f$\ge 1\f$).
                 * @return Reference to the cached power block matrix.
                 * @throws std::out_of_range If `pow == 0`.
                 * @throws std::logic_error  If no base matrix has been set.
                 */
                virtual BlockMatrix<T>& get( size_t pow ) {
                    return this->power( pow );
                }

                /**
                 * @brief Returns a mutable reference to \f$Q^{\text{pow}}\f$,
                 *        computing it lazily if not yet cached.
                 * @param pow Positive exponent (\f$\ge 1\f$).
                 * @return Reference to the cached power block matrix.
                 * @throws std::out_of_range If `pow == 0`.
                 * @throws std::logic_error  If no base matrix has been set.
                 */
                virtual BlockMatrix<T>& power( size_t pow ) {
                    if (pow == 0) {
                        throw std::out_of_range(
                            "BlockMatrixPolynomial.power(): power must be >= "
                            "1" );
                    }
                    this->compute( pow );
                    return this->at( pow - 1 );
                }

                /**
                 * @brief Returns a const reference to an already-computed
                 *        power \f$Q^{\text{pow}}\f$.
                 * @param pow Positive exponent (\f$1 \le \text{pow} \le \text{order}()\f$).
                 * @return Const reference to the cached power block matrix.
                 * @throws std::out_of_range If `pow == 0` or `pow > order()`.
                 */
                virtual const BlockMatrix<T>& power( size_t pow ) const {
                    if (pow == 0 || pow > this->size()) {
                        throw std::out_of_range(
                            "BlockMatrixPolynomial.power(): requested power "
                            "not computed" );
                    }
                    return this->at( pow - 1 );
                }

                /**
                 * @brief Evaluates the block-matrix polynomial
                 *        \f$c_0 I + \sum_{i=1}^{k} c_i Q^i\f$.
                 * @param coeffs Polynomial coefficients ordered from degree 0
                 *               upward (`coeffs[0]` scales the identity matrix).
                 * @return Evaluated polynomial block matrix.
                 * @throws std::logic_error      If no base matrix has been set.
                 * @throws std::invalid_argument If `coeffs` is empty.
                 */
                virtual BlockMatrix<T> scale_and_sum(
                    const std::vector<T>& coeffs ) {
                    if (this->empty()) {
                        throw std::logic_error(
                            "BlockMatrixPolynomial.scale_and_sum(): No base "
                            "matrix set!" );
                    }
                    if (coeffs.empty()) {
                        throw std::invalid_argument(
                            "BlockMatrixPolynomial.scale_and_sum(): "
                            "Coefficient vector is empty!" );
                    }
                    BlockMatrix<T> sum = this->front();
                    sum.identity().scale( coeffs[ 0 ] );
                    for (size_t i = 1; i < coeffs.size(); ++i) {
                        sum += this->power( i ) * coeffs[ i ];
                    }
                    return sum;
                }

                /**
                 * @brief Evaluates the block-matrix polynomial
                 *        \f$c_0 I + \sum_{i=1}^{k} c_i Q^i\f$ using a
                 *        `Vector<T>` of coefficients.
                 * @param coeffs Polynomial coefficients ordered from degree 0
                 *               upward.
                 * @return Evaluated polynomial block matrix.
                 * @throws std::logic_error      If no base matrix has been set.
                 * @throws std::invalid_argument If `coeffs` is empty.
                 */
                virtual BlockMatrix<T> scale_and_sum(
                    const Vector<T>& coeffs ) {
                    return this->scale_and_sum( coeffs.as_std() );
                }

            protected:
                void _compute_next_power() {
                    this->push_back( this->front() * this->back() );
                }
        };
    }  // namespace linear
}  // namespace NCPA

#pragma once

/**
 * @file BlockMatrixPolynomial.hpp
 * @brief Lazy cache of `BlockMatrix` powers \f$Q, Q^2, \dots, Q^k\f$ and
 *        polynomial evaluation.
 */

#include "NCPA/linearalgebra/BlockMatrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {

        template<typename T>
        class BlockMatrixPolynomial : public std::vector<BlockMatrix<T>> {
            public:
                BlockMatrixPolynomial() = default;

                BlockMatrixPolynomial( const BlockMatrix<T>& base,
                                       size_t order = 1 ) :
                    BlockMatrixPolynomial<T>() {
                    this->set_base( base );
                    if (order > 1) {
                        this->compute( order );
                    }
                }

                BlockMatrixPolynomial(
                    const BlockMatrixPolynomial<T>& other ) :
                    std::vector<BlockMatrix<T>>( other ) {}

                BlockMatrixPolynomial(
                    BlockMatrixPolynomial<T>&& source ) noexcept :
                    std::vector<BlockMatrix<T>>() {
                    swap( *this, source );
                }

                virtual ~BlockMatrixPolynomial() = default;

                BlockMatrixPolynomial<T>& operator=(
                    BlockMatrixPolynomial<T> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                friend void swap( BlockMatrixPolynomial<T>& a,
                                  BlockMatrixPolynomial<T>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<std::vector<BlockMatrix<T>>&>( a ),
                          static_cast<std::vector<BlockMatrix<T>>&>( b ) );
                }

                // Contents: this->at(0) = Q, this->at(1) = Q^2, etc.
                virtual size_t order() const { return this->size(); }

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

                virtual BlockMatrixPolynomial<T>& set_base(
                    const BlockMatrix<T>& base ) {
                    this->assign( 1, base );
                    return *this;
                }

                virtual BlockMatrix<T>& get( size_t pow ) {
                    return this->power( pow );
                }

                virtual BlockMatrix<T>& power( size_t pow ) {
                    if (pow == 0) {
                        throw std::out_of_range(
                            "BlockMatrixPolynomial.power(): power must be >= "
                            "1" );
                    }
                    this->compute( pow );
                    return this->at( pow - 1 );
                }

                virtual const BlockMatrix<T>& power( size_t pow ) const {
                    if (pow == 0 || pow > this->size()) {
                        throw std::out_of_range(
                            "BlockMatrixPolynomial.power(): requested power "
                            "not computed" );
                    }
                    return this->at( pow - 1 );
                }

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

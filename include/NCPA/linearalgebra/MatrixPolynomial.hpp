#pragma once

/**
 * @file MatrixPolynomial.hpp
 * @brief Lazy cache of matrix powers \f$Q, Q^2, \dots, Q^k\f$ and polynomial
 *        evaluation \f$c_0 I + \sum_{i=1}^k c_i Q^i\f$.
 */

#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {

        template<typename T>
        class MatrixPolynomial : public std::vector<Matrix<T>> {
            public:
                MatrixPolynomial() = default;

                MatrixPolynomial( const Matrix<T>& base, size_t order = 1 ) :
                    MatrixPolynomial<T>() {
                    this->set_base( base );
                    if (order > 1) {
                        this->compute( order );
                    }
                }

                MatrixPolynomial( const MatrixPolynomial<T>& other ) :
                    std::vector<Matrix<T>>( other ) {}

                MatrixPolynomial( MatrixPolynomial<T>&& source ) noexcept :
                    std::vector<Matrix<T>>() {
                    swap( *this, source );
                }

                virtual ~MatrixPolynomial() = default;

                MatrixPolynomial<T>& operator=(
                    MatrixPolynomial<T> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                friend void swap( MatrixPolynomial<T>& a,
                                  MatrixPolynomial<T>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<std::vector<Matrix<T>>&>( a ),
                          static_cast<std::vector<Matrix<T>>&>( b ) );
                }

                // Contents: this->at(0) = Q, this->at(1) = Q^2, etc.
                virtual size_t order() const { return this->size(); }

                virtual MatrixPolynomial<T>& compute( size_t target_order ) {
                    if (this->empty()) {
                        throw std::logic_error(
                            "MatrixPolynomial.compute(): No base matrix "
                            "set!" );
                    }
                    while (this->size() < target_order) {
                        this->_compute_next_power();
                    }
                    return *this;
                }

                virtual MatrixPolynomial<T>& set_base(
                    const Matrix<T>& base ) {
                    this->assign( 1, base );
                    return *this;
                }

                virtual Matrix<T>& power( size_t pow ) {
                    if (pow == 0) {
                        throw std::out_of_range(
                            "MatrixPolynomial.power(): power must be >= 1" );
                    }
                    this->compute( pow );
                    return this->at( pow - 1 );
                }

                virtual const Matrix<T>& power( size_t pow ) const {
                    if (pow == 0 || pow > this->size()) {
                        throw std::out_of_range(
                            "MatrixPolynomial.power(): requested power not "
                            "computed" );
                    }
                    return this->at( pow - 1 );
                }

                virtual Matrix<T> scale_and_sum(
                    const std::vector<T>& coeffs ) {
                    if (this->empty()) {
                        throw std::logic_error(
                            "MatrixPolynomial.scale_and_sum(): No base matrix "
                            "set!" );
                    }
                    if (coeffs.empty()) {
                        throw std::invalid_argument(
                            "MatrixPolynomial.scale_and_sum(): Coefficient "
                            "vector is empty!" );
                    }
                    Matrix<T> sum = this->front();
                    sum.identity().scale( coeffs[ 0 ] );

                    for (size_t i = 1; i < coeffs.size(); ++i) {
                        sum += this->power( i ) * coeffs[ i ];
                    }
                    return sum;
                }

                virtual Matrix<T> scale_and_sum( const Vector<T>& coeffs ) {
                    return this->scale_and_sum( coeffs.as_std() );
                }

            protected:
                void _compute_next_power() {
                    this->push_back( this->front() * this->back() );
                }
        };
    }  // namespace linear
}  // namespace NCPA

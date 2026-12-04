/**
 * @file algorithms.hpp
 * @brief Generic matrix-vector multiplication algorithms for `NCPA::linear`.
 */
#pragma once

#include "NCPA/constants.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/logging.hpp"

#include <algorithm>
#include <cstddef>
#include <sstream>
#include <stdexcept>

namespace NCPA {
    namespace linear {
        namespace algorithms {

            template<typename element_t>
            inline Vector<element_t> _mult_diagonal_matrix_vector(
                const Matrix<element_t>& A, const Vector<element_t>& b ) {
                Vector<element_t> c( b, true );
                c.resize( A.rows() );
                for (const auto& nzpair : b.nonzero()) {
                    if (nzpair.first < A.rows()) {
                        element_t prod
                            = A.get( nzpair.first, nzpair.first )
                            * nzpair.second;
                        if (!NCPA::constants::is_zero( prod )) {
                            c.set( nzpair.first, prod );
                        }
                    }
                }
                return c;
            }

            template<typename element_t>
            inline Vector<element_t> _mult_band_diagonal_matrix_vector(
                const Matrix<element_t>& A, const Vector<element_t>& b ) {
                Vector<element_t> product( b, true );
                product.resize( A.rows() );
                if (A.rows() == 0 || A.columns() == 0) {
                    return product;
                }
                const std::ptrdiff_t lbw
                    = static_cast<std::ptrdiff_t>( A.lower_bandwidth() );
                const std::ptrdiff_t ubw
                    = static_cast<std::ptrdiff_t>( A.upper_bandwidth() );
                const std::ptrdiff_t max_col
                    = static_cast<std::ptrdiff_t>( A.columns() ) - 1;
                const element_t zero = NCPA::constants::zero<element_t>();

                for (size_t r = 0; r < A.rows(); ++r) {
                    const std::ptrdiff_t sr = static_cast<std::ptrdiff_t>( r );
                    const size_t cmin = static_cast<size_t>(
                        std::max<std::ptrdiff_t>( 0, sr - lbw ) );
                    const size_t cmax = static_cast<size_t>(
                        std::min<std::ptrdiff_t>( max_col, sr + ubw ) );
                    element_t element = zero;
                    for (size_t c = cmin; c <= cmax; ++c) {
                        element += A.get( r, c ) * b.get( c );
                    }
                    if (!NCPA::constants::is_zero( element )) {
                        product.set( r, element );
                    }
                }
                return product;
            }

            template<typename element_t>
            inline Vector<element_t> _mult_matrix_vector(
                const Matrix<element_t>& A, const Vector<element_t>& b ) {
                Vector<element_t> product( b, true );
                product.resize( A.rows() );
                const auto nzpairs   = b.nonzero();
                const element_t zero = NCPA::constants::zero<element_t>();
                for (size_t r = 0; r < A.rows(); ++r) {
                    element_t element = zero;
                    for (const auto& nzpair : nzpairs) {
                        element += A.get( r, nzpair.first ) * nzpair.second;
                    }
                    if (!NCPA::constants::is_zero( element )) {
                        product.set( r, element );
                    }
                }
                return product;
            }

            template<typename element_t>
            inline Vector<element_t> multiply( const Matrix<element_t>& A,
                                               const Vector<element_t>& b ) {
                if (A.columns() != b.size()) {
                    std::ostringstream oss;
                    oss << "algorithms::multiply: dimension mismatch ("
                        << A.rows() << "x" << A.columns() << " matrix * "
                        << b.size() << " vector)";
                    throw std::invalid_argument( oss.str() );
                }
                if (A.is_diagonal()) {
                    NCPA_DEBUG << "Returning diagonal matrix-vector product"
                               << std::endl;
                    return _mult_diagonal_matrix_vector<element_t>( A, b );
                } else if (A.is_tridiagonal() || A.is_band_diagonal()) {
                    NCPA_DEBUG
                        << "Returning band-diagonal matrix-vector product"
                        << std::endl;
                    return _mult_band_diagonal_matrix_vector<element_t>( A,
                                                                         b );
                } else {
                    NCPA_DEBUG << "Returning general matrix-vector product"
                               << std::endl;
                    return _mult_matrix_vector<element_t>( A, b );
                }
            }

        }  // namespace algorithms
    }  // namespace linear
}  // namespace NCPA

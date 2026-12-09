/**
 * @file NCPA/linearalgebra/algorithms.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Generic matrix-vector multiplication algorithms for `NCPA::linear`.
 *
 * Implements structure-aware matrix-vector multiplication routines in
 * `NCPA::linear::algorithms` that dispatch to specialized diagonal,
 * band-diagonal, or general sparse-aware loops depending on matrix structure.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/algorithms.hpp"
 * #include "NCPA/linearalgebra/dense_matrix.hpp"
 * #include "NCPA/linearalgebra/dense_vector.hpp"
 *
 * NCPA::linear::Matrix<double> A( new NCPA::linear::dense_matrix<double>( 2, 2 ) );
 * A.set( 0, 0, 2.0 ).set( 1, 1, 3.0 );
 * NCPA::linear::Vector<double> b( new NCPA::linear::dense_vector<double>( { 4.0, 5.0 } ) );
 * auto c = NCPA::linear::algorithms::multiply( A, b ); // { 8.0, 15.0 }
 * @endcode
 *
 * @namespace NCPA::linear::algorithms
 * @brief Structure-aware linear algebra algorithm implementations.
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

            /**
             * @brief Multiplies a diagonal matrix by a vector.
             * @tparam element_t Numeric element type.
             * @param A Diagonal matrix operand.
             * @param b Vector operand.
             * @return Resulting product vector with the same backend type as `b`.
             */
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

            /**
             * @brief Multiplies a band-diagonal or tridiagonal matrix by a vector.
             * @tparam element_t Numeric element type.
             * @param A Band-diagonal matrix operand.
             * @param b Vector operand.
             * @return Resulting product vector with the same backend type as `b`.
             */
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

            /**
             * @brief Multiplies a general matrix by a vector iterating only over nonzero entries of `b`.
             * @tparam element_t Numeric element type.
             * @param A Matrix operand.
             * @param b Vector operand.
             * @return Resulting product vector with the same backend type as `b`.
             */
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

            /**
             * @brief Computes the matrix-vector product \f$ A \mathbf{b} \f$.
             *
             * Automatically dispatches to diagonal, band-diagonal, or general
             * multiplication based on the structural properties of `A`.
             *
             * @tparam element_t Numeric element type.
             * @param A Matrix operand of dimensions \f$ m \times n \f$.
             * @param b Vector operand of length \f$ n \f$.
             * @return Resulting product vector of length \f$ m \f$.
             * @throws std::invalid_argument If `A.columns() != b.size()`.
             */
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

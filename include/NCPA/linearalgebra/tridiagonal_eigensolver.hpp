/**
 * @file NCPA/linearalgebra/tridiagonal_eigensolver.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Sturm-sequence bisection and inverse-iteration eigensolver for Hermitian tridiagonal matrices.
 *
 * Provides `NCPA::linear::TridiagonalEigensolver`, which computes all real
 * eigenvalues of a real symmetric or complex Hermitian tridiagonal matrix in a
 * specified interval \f$[\lambda_{\min}, \lambda_{\max}]\f$ using an
 * overflow-safe Sturm ratio recurrence, followed optionally by inverse power
 * iteration for the corresponding unit eigenvectors.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * Matrix<std::complex<double>> T
 *     = MatrixFactory<std::complex<double>>::build( matrix_t::BAND_DIAGONAL, 4, 4 );
 * T.set_diagonal( std::vector<std::complex<double>>( 4, { 2.0, 0.0 } ), 0 )
 *  .set_diagonal( std::vector<std::complex<double>>( 3, { -1.0, 0.0 } ), 1 )
 *  .set_diagonal( std::vector<std::complex<double>>( 3, { -1.0, 0.0 } ), -1 );
 *
 * TridiagonalEigensolver solver;
 * solver.set( T ).set_range( 0.0, 5.0 ).solve();
 * const auto& evals = solver.eigenvalues();
 * const auto& evecs = solver.eigenvectors();
 * @endcode
 */
#pragma once

#ifndef NCPA_LINEAR_TRIDIAGONAL_EIGENSOLVER_TOLERANCE
/**
 * @brief Default eigenvalue bisection convergence tolerance for
 *        `TridiagonalEigensolver`.
 */
#  define NCPA_LINEAR_TRIDIAGONAL_EIGENSOLVER_TOLERANCE 1.0e-12
#endif

#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/basic_linear_system_solver.hpp"
#include "NCPA/linearalgebra/basic_tridiagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Solver.hpp"
#include "NCPA/linearalgebra/Vector.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {
        /**
         * @brief Eigensolver for square Hermitian (or real symmetric)
         *        tridiagonal matrices over `std::complex<double>`.
         *
         * Isolates every eigenvalue in \f$[\lambda_{\min}, \lambda_{\max}]\f$
         * via Sturm-sequence count bisection and optionally computes unit
         * eigenvectors via shifted inverse iteration.
         */
        class TridiagonalEigensolver {
            public:
                /**
                 * @brief Constructs an empty `TridiagonalEigensolver` with no
                 *        matrix configured.
                 */
                TridiagonalEigensolver() :
                    _Q( std::make_unique<
                        band_diagonal_matrix<std::complex<double>>>() ) {}

                /**
                 * @brief Constructs a `TridiagonalEigensolver` initialized
                 *        with a Hermitian tridiagonal matrix.
                 * @param m Square, tridiagonal, Hermitian matrix.
                 * @throws std::invalid_argument If `m` is not square,
                 *                               tridiagonal, and Hermitian.
                 */
                explicit TridiagonalEigensolver(
                    const NCPA::linear::Matrix<std::complex<double>>& m ) :
                    TridiagonalEigensolver() {
                    this->set( m );
                }

                /**
                 * @brief Copy constructor.
                 * @param other Eigensolver instance to copy.
                 */
                TridiagonalEigensolver( const TridiagonalEigensolver& other ) :
                    _lmax { other._lmax },
                    _lmin { other._lmin },
                    _eigs { other._eigs },
                    _eigvs { other._eigvs },
                    _Q { other._Q } {}

                /**
                 * @brief Move constructor.
                 * @param source Eigensolver instance to move from.
                 */
                TridiagonalEigensolver(
                    TridiagonalEigensolver&& source ) noexcept :
                    TridiagonalEigensolver() {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~TridiagonalEigensolver() = default;

                /**
                 * @brief Exchanges the state of two `TridiagonalEigensolver`
                 *        instances.
                 * @param a First eigensolver.
                 * @param b Second eigensolver.
                 */
                friend void swap( TridiagonalEigensolver& a,
                                  TridiagonalEigensolver& b ) noexcept {
                    using std::swap;
                    swap( a._lmin, b._lmin );
                    swap( a._lmax, b._lmax );
                    swap( a._eigs, b._eigs );
                    swap( a._eigvs, b._eigvs );
                    swap( a._Q, b._Q );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Eigensolver instance to assign from.
                 * @return Reference to `*this`.
                 */
                TridiagonalEigensolver& operator=(
                    TridiagonalEigensolver other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Counts the number of eigenvalues inside the currently
                 *        configured search range.
                 * @return Number of eigenvalues in the half-open interval
                 *         \f$(\min(\lambda_{\min}, \lambda_{\max}),
                 *         \max(\lambda_{\min}, \lambda_{\max})]\f$.
                 * @throws std::invalid_argument If the stored matrix is not
                 *                               square and tridiagonal.
                 */
                size_t count() const {
                    const double lo = std::min( _lmin, _lmax );
                    const double hi = std::max( _lmin, _lmax );
                    const size_t cmax = _sturm_count( hi );
                    const size_t cmin = _sturm_count( lo );
                    return ( cmax >= cmin ) ? ( cmax - cmin ) : 0;
                }

                /**
                 * @brief Counts the number of eigenvalues strictly less than
                 *        `lambda` using the Sturm sequence.
                 * @param lambda Upper threshold value.
                 * @return Number of eigenvalues less than `lambda`.
                 * @throws std::invalid_argument If the stored matrix is not
                 *                               square and tridiagonal.
                 */
                size_t count( double lambda ) const {
                    return _sturm_count( lambda );
                }

                /**
                 * @brief Counts the number of eigenvalues in the interval
                 *        bounded by `lmin` and `lmax`.
                 * @param lmin First endpoint of the interval.
                 * @param lmax Second endpoint of the interval.
                 * @return Number of eigenvalues between `lmin` and `lmax`.
                 * @throws std::invalid_argument If the stored matrix is not
                 *                               square and tridiagonal.
                 * @throws std::logic_error      If Sturm counts are
                 *                               inconsistent.
                 */
                size_t count( double lmin, double lmax ) const {
                    const double lo = std::min( lmin, lmax );
                    const double hi = std::max( lmin, lmax );
                    const size_t maxcount = _sturm_count( hi );
                    const size_t mincount = _sturm_count( lo );
                    if (maxcount < mincount) {
                        throw std::logic_error(
                            "Eigenvalue counter returns negative count!" );
                    }
                    return maxcount - mincount;
                }

                /**
                 * @brief Returns the real eigenvalues found by the most recent
                 *        `solve()` call, sorted in ascending order.
                 * @return Const reference to the computed eigenvalue vector.
                 */
                virtual const std::vector<double>& eigenvalues() const {
                    return _eigs;
                }

                /**
                 * @brief Returns the unit eigenvectors corresponding to
                 *        `eigenvalues()`.
                 * @return Const reference to the vector of eigenvectors (empty
                 *         if `solve()` was called with `find_eigenvecs = false`).
                 */
                virtual const std::vector<std::vector<std::complex<double>>>&
                    eigenvectors() const {
                    return _eigvs;
                }

                /**
                 * @brief Sets the Hermitian tridiagonal matrix to analyze and
                 *        clears any previously computed eigenpairs.
                 * @param m Square, tridiagonal, Hermitian matrix.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `m` is not square,
                 *                               tridiagonal, and Hermitian.
                 */
                virtual TridiagonalEigensolver& set(
                    const NCPA::linear::Matrix<std::complex<double>>& m ) {
                    if (!m.is_square() || !m.is_tridiagonal()
                        || !m.is_hermitian()) {
                        throw std::invalid_argument(
                            "Matrix must be square, tridiagonal, and "
                            "Hermitian (or real symmetric)" );
                    }
                    _Q = m;
                    _eigs.clear();
                    _eigvs.clear();
                    return *this;
                }

                /**
                 * @brief Sets the eigenvalue search interval
                 *        \f$[\text{kkmin}, \text{kkmax}]\f$.
                 * @param kkmin Lower (or first) interval bound.
                 * @param kkmax Upper (or second) interval bound.
                 * @return Reference to `*this`.
                 */
                virtual TridiagonalEigensolver& set_range( double kkmin,
                                                           double kkmax ) {
                    _lmin = kkmin;
                    _lmax = kkmax;
                    return *this;
                }

                /**
                 * @brief Computes all eigenvalues (and optionally
                 *        eigenvectors) within the configured search range.
                 * @param find_eigenvecs If `true` (default), also compute unit
                 *                       eigenvectors via inverse iteration.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If the stored matrix is not
                 *                               square and tridiagonal.
                 */
                virtual TridiagonalEigensolver& solve(
                    bool find_eigenvecs = true ) {
                    _eigs.clear();
                    _eigvs.clear();
                    _calculate_eigenvalues( _lmin, _lmax );
                    if (find_eigenvecs) {
                        _calculate_eigenvectors();
                    }
                    return *this;
                }

                /**
                 * @brief Sets the search interval and computes eigenvalues
                 *        (and optionally eigenvectors).
                 * @param kmin           Lower (or first) interval bound.
                 * @param kmax           Upper (or second) interval bound.
                 * @param find_eigenvecs If `true` (default), also compute unit
                 *                       eigenvectors.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If the stored matrix is not
                 *                               square and tridiagonal.
                 */
                virtual TridiagonalEigensolver& solve(
                    double kmin, double kmax, bool find_eigenvecs = true ) {
                    set_range( kmin, kmax );
                    return solve( find_eigenvecs );
                }

                /**
                 * @brief Configures the matrix and search interval and
                 *        computes eigenvalues (and optionally eigenvectors).
                 * @param M              Square, tridiagonal, Hermitian matrix.
                 * @param kmin           Lower (or first) interval bound.
                 * @param kmax           Upper (or second) interval bound.
                 * @param find_eigenvecs If `true` (default), also compute unit
                 *                       eigenvectors.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `M` is not square,
                 *                               tridiagonal, and Hermitian.
                 */
                virtual TridiagonalEigensolver& solve(
                    const Matrix<std::complex<double>>& M, double kmin,
                    double kmax, bool find_eigenvecs = true ) {
                    this->set( M );
                    return this->solve( kmin, kmax, find_eigenvecs );
                }

            protected:
                double _lmax = -1.0, _lmin = -1.0;
                std::vector<double> _eigs;
                std::vector<std::vector<std::complex<double>>> _eigvs;

                Matrix<std::complex<double>> _Q;

                static constexpr double ERR
                    = NCPA_LINEAR_TRIDIAGONAL_EIGENSOLVER_TOLERANCE;

                void _calculate_eigenvalues( double lambda1, double lambda2 ) {
                    const double k1 = std::min( lambda1, lambda2 );
                    const double k2 = std::max( lambda1, lambda2 );
                    const size_t c_low  = _sturm_count( k1 );
                    const size_t c_high = _sturm_count( k2 );
                    _eigs.clear();
                    if (c_high <= c_low) {
                        return;
                    }
                    const size_t nphi = c_high - c_low;
                    _eigs.reserve( nphi );

                    // Isolate each eigenvalue m = c_low + 1 .. c_high by
                    // Sturm count bisection. This never skips clustered or
                    // repeated eigenvalues.
                    double lo_bound = k1;
                    for (size_t target = c_low + 1; target <= c_high;
                         ++target) {
                        double lo = lo_bound;
                        double hi = k2;
                        for (int iter = 0; iter < 120; ++iter) {
                            const double tol
                                = std::max( ERR,
                                            ERR
                                                * std::max( std::abs( lo ),
                                                            std::abs( hi ) ) );
                            if (hi - lo <= tol) {
                                break;
                            }
                            const double mid = 0.5 * ( lo + hi );
                            if (mid == lo || mid == hi) {
                                break;
                            }
                            if (_sturm_count( mid ) < target) {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        const double eig = 0.5 * ( lo + hi );
                        _eigs.push_back( eig );
                        lo_bound = lo;
                    }
                }

                std::vector<std::complex<double>> _calculate_eigenvector(
                    double lambda ) const {
                    const size_t rows = _Q.rows();
                    if (rows == 0) {
                        return {};
                    }
                    if (rows == 1) {
                        return { std::complex<double>( 1.0, 0.0 ) };
                    }

                    constexpr double tol      = 1.0e-11;
                    constexpr size_t max_iter = 25;

                    // Deterministic non-symmetric initial vector avoids exact
                    // orthogonality to antisymmetric modes.
                    Vector<std::complex<double>> yy(
                        std::make_unique<dense_vector<std::complex<double>>>(
                            rows ) );
                    double init_norm_sq = 0.0;
                    for (size_t i = 0; i < rows; ++i) {
                        const double v
                            = 1.0 + 0.137 * std::sin( 1.7 * ( i + 1 ) );
                        yy.set( i, std::complex<double>( v, 0.0 ) );
                        init_norm_sq += v * v;
                    }
                    yy.scale( std::complex<double>(
                        1.0 / std::sqrt( init_norm_sq ), 0.0 ) );

                    // Build shifted matrix Q - (lambda + shift)*I, perturbing
                    // slightly if lambda hits an exact eigenvalue and causes a
                    // zero pivot.
                    Solver<std::complex<double>> solver(
                        std::make_unique<
                            basic_tridiagonal_linear_system_solver<
                                std::complex<double>>>() );
                    bool factored = false;
                    const double base_shift
                        = std::max( 1.0e-12, 1.0e-12 * std::abs( lambda ) );
                    const double shifts[ 4 ]
                        = { 0.0, base_shift, -base_shift, 10.0 * base_shift };
                    for (double s : shifts) {
                        try {
                            Matrix<std::complex<double>> Qpert = _Q;
                            Qpert.set_diagonal(
                                *( _Q.get_diagonal( 0 ) )
                                - std::complex<double>( lambda + s, 0.0 ) );
                            solver.set_system_matrix( Qpert );
                            factored = true;
                            break;
                        } catch (const std::exception&) {
                            // Try next tiny shift
                        }
                    }
                    if (!factored) {
                        // Fall back to pivoted dense LU with tiny shift
                        Matrix<std::complex<double>> Qpert = _Q;
                        Qpert.set_diagonal(
                            *( _Q.get_diagonal( 0 ) )
                            - std::complex<double>( lambda + 100.0 * base_shift,
                                                    0.0 ) );
                        solver = Solver<std::complex<double>>(
                            std::make_unique<basic_linear_system_solver<
                                std::complex<double>>>() );
                        solver.set_system_matrix( Qpert );
                    }

                    Vector<std::complex<double>> lasty = yy;
                    for (size_t iter = 0; iter < max_iter; ++iter) {
                        Vector<std::complex<double>> xx = solver.solve( yy );
                        double norm_sq = 0.0;
                        for (size_t i = 0; i < rows; ++i) {
                            norm_sq += std::norm( xx.get( i ) );
                        }
                        if (norm_sq == 0.0 || !std::isfinite( norm_sq )) {
                            break;
                        }
                        const double inv_norm = 1.0 / std::sqrt( norm_sq );
                        yy = xx * std::complex<double>( inv_norm, 0.0 );

                        // Phase-invariant L2 convergence check:
                        // ||yy - phase * lasty||_2 < tol
                        std::complex<double> overlap( 0.0, 0.0 );
                        for (size_t i = 0; i < rows; ++i) {
                            overlap += std::conj( lasty.get( i ) ) * yy.get( i );
                        }
                        const double abs_ov = std::abs( overlap );
                        const std::complex<double> phase
                            = ( abs_ov > 0.0 ) ? ( overlap / abs_ov )
                                               : std::complex<double>( 1.0, 0.0 );
                        double diff_sq = 0.0;
                        for (size_t i = 0; i < rows; ++i) {
                            diff_sq
                                += std::norm( yy.get( i )
                                              - phase * lasty.get( i ) );
                        }
                        lasty = yy;
                        if (std::sqrt( diff_sq ) <= tol) {
                            break;
                        }
                    }
                    return yy.as_std();
                }

                void _calculate_eigenvectors() {
                    _eigvs.clear();
                    _eigvs.resize( _eigs.size() );
                    for (size_t i = 0; i < _eigs.size(); ++i) {
                        _eigvs[ i ] = _calculate_eigenvector( _eigs[ i ] );
                    }
                }

                size_t _sturm_count( double lambda ) const {
                    if (!_Q.is_square() || !_Q.is_tridiagonal()) {
                        throw std::invalid_argument(
                            "Matrix must be square and tridiagonal" );
                    }
                    const size_t rows = _Q.rows();
                    if (rows == 0) {
                        return 0;
                    }

                    // Overflow/underflow-safe Sturm ratio recurrence:
                    // q_0 = d_0 - lambda
                    // q_i = (d_i - lambda) - |e_{i-1}|^2 / q_{i-1}
                    size_t n = 0;
                    double q = _Q.get( 0, 0 ).real() - lambda;
                    if (q < 0.0) {
                        ++n;
                    }
                    for (size_t i = 1; i < rows; ++i) {
                        const double d_i = _Q.get( i, i ).real() - lambda;
                        const double e2  = std::norm( _Q.get( i, i - 1 ) );
                        if (e2 == 0.0) {
                            q = d_i;
                        } else if (q == 0.0) {
                            const double pivmin = std::max(
                                1.0e-300,
                                std::numeric_limits<double>::epsilon()
                                    * std::sqrt( e2 ) );
                            q = d_i - e2 / pivmin;
                        } else {
                            q = d_i - e2 / q;
                        }
                        if (q < 0.0) {
                            ++n;
                        }
                    }
                    return n;
                }
        };
    }  // namespace linear
}  // namespace NCPA

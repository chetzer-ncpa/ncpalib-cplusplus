/**
 * @file NCPA/linearalgebra/abstract_matrix.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 8, 2026
 * @version 1.1.0
 * @brief Polymorphic abstract base class for `NCPA::linear` matrix storage backends.
 *
 * Defines `NCPA::linear::abstract_matrix`, the virtual interface shared by
 * dense, band-diagonal, symmetric, and block matrix storage backends, along
 * with generic default implementations for arithmetic, structural predicates,
 * diagonal operations, multiplication, and stream formatting.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/dense_matrix.hpp"
 * #include <memory>
 *
 * std::unique_ptr<NCPA::linear::abstract_matrix<double>> A
 *     = std::make_unique<NCPA::linear::dense_matrix<double>>( 3, 3 );
 * A->identity();
 * bool sym = A->is_symmetric(); // true
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/functions.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <initializer_list>
#include <map>
#include <memory>
#include <numeric>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief Abstract polymorphic base class for numerical matrix backends.
         *
         * Inherits polymorphic cloning (`clone()` and `default_clone()`) from
         * `NCPA::CloneBase<abstract_matrix<ELEMENTTYPE>>`.
         *
         * @tparam ELEMENTTYPE Numeric element type stored in the matrix.
         */
        template<typename ELEMENTTYPE>
        class abstract_matrix
            : public CloneBase<abstract_matrix<ELEMENTTYPE>> {
            public:
                /**
                 * @brief Virtual destructor.
                 */
                virtual ~abstract_matrix() = default;

                /**
                 * @brief No-op base swap hook for derived matrix classes.
                 */
                friend void swap( abstract_matrix<ELEMENTTYPE>& /*a*/,
                                  abstract_matrix<ELEMENTTYPE>& /*b*/ ) noexcept {
                }

                // Pure virtual core interface
                /**
                 * @brief Exports matrix contents into a 2-D dynamically allocated C array.
                 * @param nrows In/out row count (allocated when both `nrows` and `ncols` are 0).
                 * @param ncols In/out column count.
                 * @param vals Destination 2-D array pointer.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& as_array(
                    size_t& nrows, size_t& ncols, ELEMENTTYPE **& vals ) = 0;

                /**
                 * @brief Returns the total bandwidth of the matrix.
                 * @return Total number of diagonals within the matrix band.
                 */
                virtual size_t bandwidth() const                         = 0;

                /**
                 * @brief Constructs a compatible concrete vector backend of length `n`.
                 * @param n Initial vector length (default 0).
                 * @return Owning pointer to a new `abstract_vector`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    build_vector( size_t n = 0 ) const = 0;

                /**
                 * @brief Zeroes elements whose magnitude is below `tol`.
                 * @param tol Zeroing tolerance threshold.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& clean( ELEMENTTYPE tol )
                    = 0;

                /**
                 * @brief Removes all stored elements and resets dimensions to 0x0.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& clear() = 0;

                /**
                 * @brief Returns the number of columns in the matrix.
                 * @return Column count.
                 */
                virtual size_t columns() const                = 0;

                /**
                 * @brief Copies dimensions and element values from another matrix.
                 * @param other Source matrix.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& copy(
                    const abstract_matrix<ELEMENTTYPE>& other ) = 0;

                /**
                 * @brief Creates an empty matrix of the same dynamic backend type.
                 *
                 * Defaults to `default_clone()`, and may be overridden by backends
                 * that preserve configuration metadata (such as `block_matrix`).
                 *
                 * @return Owning pointer to the new empty matrix.
                 */
                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>>
                    fresh_clone() const {
                    return this->default_clone();
                }

                /**
                 * @brief Returns a const reference to the element at `(row, col)`.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @return Const reference to the element.
                 */
                virtual const ELEMENTTYPE& get( size_t row, size_t col ) const
                    = 0;

                /**
                 * @brief Extracts column `column` as a new vector backend.
                 * @param column Zero-based column index.
                 * @return Owning pointer to the extracted column vector.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_column( size_t column ) const = 0;

                /**
                 * @brief Extracts row `row` as a new vector backend.
                 * @param row Zero-based row index.
                 * @return Owning pointer to the extracted row vector.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>> get_row(
                    size_t row ) const         = 0;

                /**
                 * @brief Returns a human-readable identifier string for the backend type.
                 * @return Backend identifier string.
                 */
                virtual std::string id() const = 0;

                /**
                 * @brief Checks whether `b` has the same concrete subclass type as `*this`.
                 * @param b Matrix to test.
                 * @return `true` if `b` is of the same dynamic subclass.
                 */
                virtual bool is_this_subclass(
                    const abstract_matrix<ELEMENTTYPE>& b ) const  = 0;

                /**
                 * @brief Checks whether all matrix entries are within `tol` of zero.
                 * @param tol Magnitude tolerance (default `1.0e-12`).
                 * @return `true` if all entries have magnitude `<= tol`.
                 */
                virtual bool is_zero( double tol = 1.0e-12 ) const = 0;

                /**
                 * @brief Checks whether entry `(r, c)` is within `tol` of zero.
                 * @param r Zero-based row index.
                 * @param c Zero-based column index.
                 * @param tol Magnitude tolerance (default `1.0e-12`).
                 * @return `true` if `|A(r, c)| <= tol`.
                 */
                virtual bool is_zero( size_t r, size_t c,
                                      double tol = 1.0e-12 ) const = 0;

                /**
                 * @brief Returns the number of nonzero subdiagonals below the main diagonal.
                 * @return Lower bandwidth.
                 */
                virtual size_t lower_bandwidth() const             = 0;

                /**
                 * @brief Resizes the matrix to `rows` by `cols`, preserving overlapping elements.
                 * @param rows New row count.
                 * @param cols New column count.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& resize( size_t rows,
                                                              size_t cols )
                    = 0;

                /**
                 * @brief Returns the number of rows in the matrix.
                 * @return Row count.
                 */
                virtual size_t rows() const = 0;

                /**
                 * @brief Sets the element at `(row, col)` to `val`.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set( size_t row,
                                                           size_t col,
                                                           ELEMENTTYPE val )
                    = 0;

                /**
                 * @brief Assigns `val` to every storable element of the matrix.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set( ELEMENTTYPE val )
                    = 0;

                /**
                 * @brief Sets selected rows of a single column from raw index/value arrays.
                 * @param column Zero-based column index.
                 * @param nvals Number of entries to set.
                 * @param row_inds Array of `nvals` row indices.
                 * @param vals Array of `nvals` values.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_column(
                    size_t column, size_t nvals, const size_t *row_inds,
                    const ELEMENTTYPE *vals ) = 0;

                /**
                 * @brief Sets selected columns of a single row from raw index/value arrays.
                 * @param row Zero-based row index.
                 * @param nvals Number of entries to set.
                 * @param column_inds Array of `nvals` column indices.
                 * @param vals Array of `nvals` values.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_row(
                    size_t row, size_t nvals, const size_t *column_inds,
                    const ELEMENTTYPE *vals ) = 0;

                /**
                 * @brief Swaps columns `ind1` and `ind2` in place.
                 * @param ind1 First zero-based column index.
                 * @param ind2 Second zero-based column index.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& swap_columns(
                    size_t ind1, size_t ind2 ) = 0;

                /**
                 * @brief Swaps rows `ind1` and `ind2` in place.
                 * @param ind1 First zero-based row index.
                 * @param ind2 Second zero-based row index.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& swap_rows( size_t ind1,
                                                                 size_t ind2 )
                    = 0;

                /**
                 * @brief Transposes the matrix in place.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& transpose() = 0;

                /**
                 * @brief Returns the number of nonzero superdiagonals above the main diagonal.
                 * @return Upper bandwidth.
                 */
                virtual size_t upper_bandwidth() const            = 0;

                // Conjugate, adjoint (conjugate transpose), and Hermitian check
                /**
                 * @brief Replaces every element with its complex conjugate in place (no-op for real types).
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& conjugate() {
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (size_t r = 0; r < rows(); ++r) {
                            for (size_t c = 0; c < columns(); ++c) {
                                if (!is_zero( r, c, 0.0 )) {
                                    set( r, c, std::conj( get( r, c ) ) );
                                }
                            }
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Replaces the matrix with its conjugate transpose (Hermitian adjoint) in place.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& adjoint() {
                    this->transpose();
                    return this->conjugate();
                }

                /**
                 * @brief Checks whether the matrix is Hermitian (\f$ A = A^H \f$).
                 *
                 * Equivalent to `is_symmetric()` for real element types.
                 *
                 * @return `true` if square and equal to its conjugate transpose.
                 */
                virtual bool is_hermitian() const {
                    if (!is_square()) {
                        return false;
                    }
                    if (is_empty()) {
                        return true;
                    }
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (size_t row = 0; row < rows(); ++row) {
                            if (!NCPA::math::equals(
                                    get( row, row ),
                                    std::conj( get( row, row ) ) )) {
                                return false;
                            }
                            for (size_t col = row + 1; col < columns(); ++col) {
                                if (!NCPA::math::equals(
                                        get( row, col ),
                                        std::conj( get( col, row ) ) )) {
                                    return false;
                                }
                            }
                        }
                        return true;
                    } else {
                        return is_symmetric();
                    }
                }

                /**
                 * @brief Adds `modifier * b` to this matrix in place.
                 * @param b Matrix to add.
                 * @param modifier Scalar multiplier for `b` (default 1.0).
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If matrix dimensions do not match.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& add(
                    const abstract_matrix<ELEMENTTYPE>& b,
                    ELEMENTTYPE modifier = 1.0 ) {
                    check_size( b );
                    for (size_t row = 0; row < rows(); ++row) {
                        for (size_t col = 0; col < columns(); ++col) {
                            set( row, col,
                                 get( row, col )
                                     + b.get( row, col ) * modifier );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Adds scalar `b` to every element in place.
                 * @param b Scalar offset.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& add( ELEMENTTYPE b ) {
                    for (size_t row = 0; row < rows(); ++row) {
                        for (size_t col = 0; col < columns(); ++col) {
                            set( row, col, get( row, col ) + b );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Verifies that `b` has the same dimensions as `*this`.
                 * @param b Matrix to compare dimensions against.
                 * @throws std::invalid_argument If row or column counts differ.
                 */
                virtual void check_size(
                    const abstract_matrix<ELEMENTTYPE>& b ) const {
                    if (rows() != b.rows() || columns() != b.columns()) {
                        std::ostringstream oss;
                        oss << "Size mismatch between Matrices: [" << rows()
                            << "," << columns() << "] vs [" << b.rows() << ","
                            << b.columns() << "]";
                        throw std::invalid_argument( oss.str() );
                    }
                }

                /**
                 * @brief Verifies that the matrix is non-empty and that `(nrows, ncols)` is a valid index.
                 * @param nrows Zero-based row index to validate.
                 * @param ncols Zero-based column index to validate.
                 * @throws std::logic_error If the matrix is empty.
                 * @throws std::range_error If either index is out of bounds.
                 */
                virtual void check_size( size_t nrows, size_t ncols ) const {
                    std::ostringstream oss;
                    if (rows() == 0 || columns() == 0) {
                        throw std::logic_error(
                            "Matrix has not been initialized!" );
                    }
                    if (rows() <= nrows) {
                        oss << "Index " << nrows
                            << " too large for Matrix with " << rows()
                            << " rows";
                        throw std::range_error( oss.str() );
                    }
                    if (columns() <= ncols) {
                        oss << "Index " << ncols
                            << " too large for Matrix with " << columns()
                            << " columns";
                        throw std::range_error( oss.str() );
                    }
                }

                /**
                 * @brief Verifies that `columns() == b.rows()` for matrix multiplication `(*this) * b`.
                 * @param b Right-hand matrix operand.
                 * @throws std::invalid_argument If inner dimensions do not match.
                 */
                virtual void check_size_for_mult(
                    const abstract_matrix<ELEMENTTYPE>& b ) const {
                    if (columns() != b.rows()) {
                        std::ostringstream oss;
                        oss << "Multiplication size mismatch between "
                               "Matrices: ["
                            << rows() << "," << columns() << "] vs ["
                            << b.rows() << "," << b.columns() << "]";
                        throw std::invalid_argument( oss.str() );
                    }
                }

                /**
                 * @brief Returns the number of elements on diagonal `offset`.
                 * @param offset Diagonal offset (0 = main, >0 = upper, <0 = lower).
                 * @return Number of elements along the diagonal.
                 */
                virtual size_t diagonal_size( int offset = 0 ) const {
                    return matrix_diagonal_size( rows(), columns(), offset );
                }

                /**
                 * @brief Returns all valid diagonal offsets for the matrix dimensions.
                 * @return Sorted vector of diagonal offsets from `-(rows-1)` to `columns-1`.
                 */
                virtual std::vector<int> diagonals() const {
                    std::vector<int> diags;
                    if (!this->is_empty()) {
                        const int lo = -static_cast<int>( this->rows() - 1 );
                        const int hi = static_cast<int>( this->columns() - 1 );
                        diags.reserve( static_cast<size_t>( hi - lo + 1 ) );
                        for (int d = lo; d <= hi; ++d) {
                            diags.push_back( d );
                        }
                    }
                    return diags;
                }

                /**
                 * @brief Tests approximate element-wise equality against `other`.
                 * @param other Matrix to compare against.
                 * @return `true` if dimensions match and all entries satisfy `NCPA::math::equals`.
                 */
                virtual bool equals(
                    const abstract_matrix<ELEMENTTYPE>& other ) const {
                    if (rows() != other.rows()
                        || columns() != other.columns()) {
                        return false;
                    }
                    for (size_t r = 0; r < rows(); ++r) {
                        for (size_t c = 0; c < columns(); ++c) {
                            if (!NCPA::math::equals( get( r, c ),
                                                     other.get( r, c ) )) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Finalizes backend assembly if required by the storage implementation.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& finalize() {
                    return *this;
                }

                /**
                 * @brief Extracts diagonal `offset` as a newly allocated vector backend.
                 * @param offset Diagonal offset (default 0 = main diagonal).
                 * @return Owning pointer to the diagonal vector.
                 * @throws std::logic_error If the matrix is empty.
                 * @throws std::range_error If `offset` is out of range for the matrix dimensions.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_diagonal( int offset = 0 ) const {
                    if (this->is_empty()) {
                        throw std::logic_error(
                            "Matrix has not been initialized!" );
                    }
                    const size_t ndiag = diagonal_size( offset );
                    if (ndiag == 0) {
                        std::ostringstream oss;
                        oss << "Diagonal " << offset
                            << " out of range for Matrix of size " << rows()
                            << "x" << columns();
                        throw std::range_error( oss.str() );
                    }
                    const matrix_coordinate_t start
                        = matrix_diagonal_start( offset );
                    std::vector<ELEMENTTYPE> diag( ndiag );
                    for (size_t i = 0; i < ndiag; ++i) {
                        diag[ i ] = get( start.row + i, start.column + i );
                    }
                    auto vdiag = build_vector();
                    vdiag->set( diag );
                    return vdiag;
                }

                /**
                 * @brief Resizes and sets the matrix to the `nrows x ncols` identity matrix.
                 * @param nrows Number of rows.
                 * @param ncols Number of columns (must equal `nrows`).
                 * @return Reference to `*this`.
                 * @throws std::logic_error If `nrows != ncols`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& identity(
                    size_t nrows, size_t ncols ) {
                    if (nrows != ncols) {
                        throw std::logic_error(
                            "identity(): Matrix must be square" );
                    }
                    return this->clear().resize( nrows, ncols ).identity();
                }

                /**
                 * @brief Overwrites the current square matrix with the identity matrix.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the matrix is not square.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& identity() {
                    if (!this->is_square()) {
                        throw std::logic_error(
                            "identity(): Matrix must be square" );
                    }
                    const ELEMENTTYPE one = NCPA::constants::one<ELEMENTTYPE>();
                    this->zero();
                    const size_t d = this->diagonal_size( 0 );
                    for (size_t i = 0; i < d; ++i) {
                        this->set( i, i, one );
                    }
                    return *this;
                }

                /**
                 * @brief Queries whether this backend uses band-diagonal storage.
                 * @return `true` for band-diagonal backends, `false` otherwise.
                 */
                virtual bool is_band_diagonal() const { return false; }

                /**
                 * @brief Queries whether this backend is a block matrix.
                 * @return `true` for block matrix backends, `false` otherwise.
                 */
                virtual bool is_block_matrix() const { return false; }

                /**
                 * @brief Checks whether all off-diagonal entries are zero.
                 * @return `true` if empty or diagonal.
                 */
                virtual bool is_diagonal() const {
                    if (is_empty()) {
                        return true;
                    }
                    for (size_t i = 0; i < rows(); ++i) {
                        for (size_t j = 0; j < columns(); ++j) {
                            if (i != j
                                && !NCPA::constants::is_zero( get( i, j ) )) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether the matrix has zero rows or zero columns.
                 * @return `true` if `rows() == 0 || columns() == 0`.
                 */
                virtual bool is_empty() const {
                    return ( rows() == 0 || columns() == 0 );
                }

                /**
                 * @brief Queries whether backend assembly is finalized.
                 * @return `true` if finalized.
                 */
                virtual bool is_finalized() const { return true; }

                /**
                 * @brief Checks whether the matrix equals the identity matrix.
                 * @return `true` if square, diagonal, and all main diagonal entries equal 1.
                 */
                virtual bool is_identity() const {
                    if (!is_square() || !is_diagonal()) {
                        return false;
                    }
                    const ELEMENTTYPE one = NCPA::constants::one<ELEMENTTYPE>();
                    const size_t d        = diagonal_size( 0 );
                    for (size_t i = 0; i < d; ++i) {
                        if (!NCPA::math::equals( get( i, i ), one )) {
                            return false;
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether all strictly upper-triangular entries are zero.
                 * @return `true` if lower triangular.
                 */
                virtual bool is_lower_triangular() const {
                    if (is_empty()) {
                        return true;
                    }
                    for (size_t i = 0; i < rows(); ++i) {
                        for (size_t j = i + 1; j < columns(); ++j) {
                            if (!NCPA::constants::is_zero( get( i, j ) )) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether the matrix has equal row and column counts.
                 * @return `true` if `rows() == columns()`.
                 */
                virtual bool is_square() const {
                    return ( rows() == columns() );
                }

                /**
                 * @brief Checks whether the matrix is symmetric (\f$ A = A^T \f$).
                 * @return `true` if square and symmetric.
                 */
                virtual bool is_symmetric() const {
                    if (!is_square()) {
                        return false;
                    }
                    if (is_empty() || is_diagonal()) {
                        return true;
                    }
                    for (size_t row = 0; row < rows(); ++row) {
                        for (size_t col = row + 1; col < columns(); ++col) {
                            if (!NCPA::math::equals( get( row, col ),
                                                     get( col, row ) )) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether all entries outside the tridiagonal band (`|i - j| > 1`) are zero.
                 * @return `true` if tridiagonal.
                 */
                virtual bool is_tridiagonal() const {
                    if (is_empty()) {
                        return true;
                    }
                    for (size_t i = 0; i < rows(); ++i) {
                        for (size_t j = 0; j < columns(); ++j) {
                            const size_t dist = ( i > j ) ? ( i - j ) : ( j - i );
                            if (dist > 1
                                && !NCPA::constants::is_zero( get( i, j ) )) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether all strictly lower-triangular entries are zero.
                 * @return `true` if upper triangular.
                 */
                virtual bool is_upper_triangular() const {
                    if (is_empty()) {
                        return true;
                    }
                    for (size_t i = 1; i < rows(); ++i) {
                        const size_t jmax = std::min( i, columns() );
                        for (size_t j = 0; j < jmax; ++j) {
                            if (!NCPA::constants::is_zero( get( i, j ) )) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Computes the left vector-matrix product \f$ \mathbf{v}^T A \f$.
                 * @param v Left-hand row vector of length `rows()`.
                 * @return Owning pointer to the resulting vector of length `columns()`.
                 * @throws std::invalid_argument If `rows() != v.size()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    left_multiply(
                        const abstract_vector<ELEMENTTYPE>& v ) const {
                    if (rows() != v.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in vector-matrix "
                               "multiplication: "
                            << v.size() << " elements in vector vs " << rows()
                            << " rows in matrix";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto product         = build_vector( columns() );
                    const ELEMENTTYPE z0 = NCPA::constants::zero<ELEMENTTYPE>();
                    for (size_t i = 0; i < columns(); ++i) {
                        ELEMENTTYPE sum = z0;
                        for (size_t j = 0; j < rows(); ++j) {
                            sum += get( j, i ) * v.get( j );
                        }
                        if (!NCPA::constants::is_zero( sum )) {
                            product->set( i, sum );
                        }
                    }
                    return product;
                }

                /**
                 * @brief Returns the maximum valid off-diagonal distance `min(rows, columns) - 1`.
                 * @return Maximum off-diagonal offset.
                 * @throws std::logic_error If the matrix is empty.
                 */
                virtual size_t max_off_diagonal() const {
                    check_size( 0, 0 );
                    return std::min( rows(), columns() ) - 1;
                }

                /**
                 * @brief Computes the matrix-matrix product `(*this) * b`.
                 * @param b Right-hand matrix operand.
                 * @return Owning pointer to the resulting product matrix.
                 * @throws std::invalid_argument If `columns() != b.rows()`.
                 */
                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> multiply(
                    const abstract_matrix<ELEMENTTYPE>& b ) const {
                    check_size_for_mult( b );
                    auto product = fresh_clone();
                    product->resize( rows(), b.columns() );
                    if (rows() == 0 || columns() == 0 || b.columns() == 0) {
                        return product;
                    }
                    const std::ptrdiff_t aubw
                        = static_cast<std::ptrdiff_t>( this->upper_bandwidth() );
                    const std::ptrdiff_t albw
                        = static_cast<std::ptrdiff_t>( this->lower_bandwidth() );
                    const std::ptrdiff_t bubw
                        = static_cast<std::ptrdiff_t>( b.upper_bandwidth() );
                    const std::ptrdiff_t blbw
                        = static_cast<std::ptrdiff_t>( b.lower_bandwidth() );
                    const std::ptrdiff_t max_r
                        = static_cast<std::ptrdiff_t>( this->rows() ) - 1;
                    const std::ptrdiff_t max_c
                        = static_cast<std::ptrdiff_t>( b.columns() ) - 1;

                    for (size_t k = 0; k < this->columns(); ++k) {
                        const std::ptrdiff_t sk
                            = static_cast<std::ptrdiff_t>( k );
                        const size_t rmin = static_cast<size_t>(
                            std::max<std::ptrdiff_t>( 0, sk - aubw ) );
                        const size_t rmax = static_cast<size_t>(
                            std::min<std::ptrdiff_t>( max_r, sk + albw ) );
                        const size_t cmin = static_cast<size_t>(
                            std::max<std::ptrdiff_t>( 0, sk - blbw ) );
                        const size_t cmax = static_cast<size_t>(
                            std::min<std::ptrdiff_t>( max_c, sk + bubw ) );
                        for (size_t r = rmin; r <= rmax; ++r) {
                            const ELEMENTTYPE a_rk = this->get( r, k );
                            if (NCPA::constants::is_zero( a_rk )) {
                                continue;
                            }
                            for (size_t c = cmin; c <= cmax; ++c) {
                                const ELEMENTTYPE b_kc = b.get( k, c );
                                if (!NCPA::constants::is_zero( b_kc )) {
                                    product->set(
                                        r, c,
                                        product->get( r, c ) + a_rk * b_kc );
                                }
                            }
                        }
                    }
                    return product;
                }

                /**
                 * @brief Computes the right matrix-vector product \f$ A \mathbf{v} \f$.
                 * @param v Right-hand column vector of length `columns()`.
                 * @return Owning pointer to the resulting vector of length `rows()`.
                 * @throws std::invalid_argument If `columns() != v.size()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    right_multiply(
                        const abstract_vector<ELEMENTTYPE>& v ) const {
                    if (columns() != v.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in matrix-vector "
                               "multiplication: "
                            << columns() << " columns in matrix vs "
                            << v.size() << " elements in vector";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto product         = build_vector( rows() );
                    const ELEMENTTYPE z0 = NCPA::constants::zero<ELEMENTTYPE>();
                    for (size_t i = 0; i < rows(); ++i) {
                        ELEMENTTYPE sum = z0;
                        for (size_t j = 0; j < columns(); ++j) {
                            sum += get( i, j ) * v.get( j );
                        }
                        if (!NCPA::constants::is_zero( sum )) {
                            product->set( i, sum );
                        }
                    }
                    return product;
                }

                /**
                 * @brief Scales all matrix elements by scalar `val` in place.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& scale( ELEMENTTYPE val ) {
                    for (size_t row = 0; row < rows(); ++row) {
                        for (size_t col = 0; col < columns(); ++col) {
                            set( row, col, get( row, col ) * val );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Multiplies this matrix element-wise (Hadamard product) by `b` in place.
                 * @param b Matrix of element-wise multipliers.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If dimensions do not match.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& scale(
                    const abstract_matrix<ELEMENTTYPE>& b ) {
                    check_size( b );
                    for (size_t row = 0; row < rows(); ++row) {
                        for (size_t col = 0; col < columns(); ++col) {
                            set( row, col,
                                 get( row, col ) * b.get( row, col ) );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Sets selected rows of `column` from vectors of indices and values.
                 * @param column Zero-based column index.
                 * @param row_inds Row indices to update.
                 * @param vals Values corresponding to `row_inds`.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `row_inds.size() != vals.size()`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_column(
                    size_t column, const std::vector<size_t>& row_inds,
                    const std::vector<ELEMENTTYPE>& vals ) {
                    if (row_inds.size() != vals.size()) {
                        throw std::invalid_argument(
                            "set_column: index and value vector sizes do not "
                            "match" );
                    }
                    if (row_inds.empty()) {
                        return *this;
                    }
                    return set_column( column, row_inds.size(),
                                       row_inds.data(), vals.data() );
                }

                /**
                 * @brief Sets selected rows of `column` from initializer lists of indices and values.
                 * @param column Zero-based column index.
                 * @param row_inds Initializer list of row indices.
                 * @param vals Initializer list of values.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_column(
                    size_t column, std::initializer_list<size_t> row_inds,
                    std::initializer_list<ELEMENTTYPE> vals ) {
                    return set_column( column, std::vector<size_t>( row_inds ),
                                       std::vector<ELEMENTTYPE>( vals ) );
                }

                /**
                 * @brief Sets column `column` sequentially from `vals`.
                 * @param column Zero-based column index.
                 * @param vals Values starting at row 0.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_column(
                    size_t column, const std::vector<ELEMENTTYPE>& vals ) {
                    std::vector<size_t> inds( vals.size() );
                    std::iota( inds.begin(), inds.end(), size_t { 0 } );
                    return set_column( column, inds, vals );
                }

                /**
                 * @brief Fills all rows of column `column` with scalar `val`.
                 * @param column Zero-based column index.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_column(
                    size_t column, ELEMENTTYPE val ) {
                    return set_column(
                        column, std::vector<ELEMENTTYPE>( rows(), val ) );
                }

                /**
                 * @brief Sets column `column` from an `abstract_vector`.
                 * @param column Zero-based column index.
                 * @param vec Source column vector.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_column(
                    size_t column, const abstract_vector<ELEMENTTYPE>& vec ) {
                    return set_column( column, vec.as_std() );
                }

                /**
                 * @brief Sets elements along diagonal `offset` from a raw array.
                 * @param nvals Number of diagonal values to assign.
                 * @param vals Pointer to source array.
                 * @param offset Diagonal offset (default 0 = main diagonal).
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the matrix is empty.
                 * @throws std::range_error If `offset` is out of range.
                 * @throws std::invalid_argument If `nvals` exceeds the diagonal length.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_diagonal(
                    size_t nvals, const ELEMENTTYPE *vals, int offset = 0 ) {
                    if (this->is_empty()) {
                        throw std::logic_error(
                            "Matrix has not been initialized!" );
                    }
                    const size_t dsize = diagonal_size( offset );
                    if (dsize == 0) {
                        std::ostringstream oss;
                        oss << "Diagonal " << offset
                            << " out of range for matrix of size " << rows()
                            << "x" << columns();
                        throw std::range_error( oss.str() );
                    }
                    if (nvals > dsize) {
                        std::ostringstream oss;
                        oss << nvals << " samples is too many for diagonal "
                            << offset << " of a " << rows() << "x" << columns()
                            << " matrix; max size is " << dsize << ".";
                        throw std::invalid_argument( oss.str() );
                    }
                    const matrix_coordinate_t start
                        = matrix_diagonal_start( offset );
                    for (size_t i = 0; i < nvals; ++i) {
                        set( start.row + i, start.column + i, vals[ i ] );
                    }
                    return *this;
                }

                /**
                 * @brief Sets elements along diagonal `offset` from a `std::vector`.
                 * @param vals Vector of values (truncated to diagonal length if longer).
                 * @param offset Diagonal offset (default 0).
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_diagonal(
                    const std::vector<ELEMENTTYPE>& vals, int offset = 0 ) {
                    const size_t n
                        = std::min( vals.size(), diagonal_size( offset ) );
                    if (n == 0) {
                        return *this;
                    }
                    return set_diagonal( n, vals.data(), offset );
                }

                /**
                 * @brief Sets elements along diagonal `offset` from an initializer list.
                 * @param vals Initializer list of diagonal values.
                 * @param offset Diagonal offset (default 0).
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_diagonal(
                    std::initializer_list<ELEMENTTYPE> vals, int offset = 0 ) {
                    return set_diagonal( std::vector<ELEMENTTYPE>( vals ),
                                         offset );
                }

                /**
                 * @brief Fills diagonal `offset` with constant value `val`.
                 * @param val Constant value to place along the diagonal.
                 * @param offset Diagonal offset (default 0).
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_diagonal(
                    ELEMENTTYPE val, int offset = 0 ) {
                    return set_diagonal( std::vector<ELEMENTTYPE>(
                                             diagonal_size( offset ), val ),
                                         offset );
                }

                /**
                 * @brief Sets diagonal `offset` from an `abstract_vector`.
                 * @param vals Source diagonal vector.
                 * @param offset Diagonal offset (default 0).
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_diagonal(
                    const abstract_vector<ELEMENTTYPE>& vals,
                    int offset = 0 ) {
                    return set_diagonal( vals.as_std(), offset );
                }

                /**
                 * @brief Sets selected columns of `row` from vectors of indices and values.
                 * @param row Zero-based row index.
                 * @param column_inds Column indices to update.
                 * @param vals Values corresponding to `column_inds`.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `column_inds.size() != vals.size()`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_row(
                    size_t row, const std::vector<size_t>& column_inds,
                    const std::vector<ELEMENTTYPE>& vals ) {
                    if (column_inds.size() != vals.size()) {
                        throw std::invalid_argument(
                            "set_row: index and value vector sizes do not "
                            "match" );
                    }
                    if (column_inds.empty()) {
                        return *this;
                    }
                    return set_row( row, column_inds.size(),
                                    column_inds.data(), vals.data() );
                }

                /**
                 * @brief Sets selected columns of `row` from initializer lists of indices and values.
                 * @param row Zero-based row index.
                 * @param column_inds Initializer list of column indices.
                 * @param vals Initializer list of values.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_row(
                    size_t row, std::initializer_list<size_t> column_inds,
                    std::initializer_list<ELEMENTTYPE> vals ) {
                    return set_row( row, std::vector<size_t>( column_inds ),
                                    std::vector<ELEMENTTYPE>( vals ) );
                }

                /**
                 * @brief Sets row `row` sequentially from `vals`.
                 * @param row Zero-based row index.
                 * @param vals Values starting at column 0.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_row(
                    size_t row, const std::vector<ELEMENTTYPE>& vals ) {
                    std::vector<size_t> inds( vals.size() );
                    std::iota( inds.begin(), inds.end(), size_t { 0 } );
                    return set_row( row, inds, vals );
                }

                /**
                 * @brief Fills all columns of row `row` with scalar `val`.
                 * @param row Zero-based row index.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_row(
                    size_t row, ELEMENTTYPE val ) {
                    return set_row(
                        row, std::vector<ELEMENTTYPE>( columns(), val ) );
                }

                /**
                 * @brief Sets row `row` from an `abstract_vector`.
                 * @param row Zero-based row index.
                 * @param vec Source row vector.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& set_row(
                    size_t row, const abstract_vector<ELEMENTTYPE>& vec ) {
                    return set_row( row, vec.as_std() );
                }

                /**
                 * @brief Sets the element at `(row, col)` to zero.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& zero( size_t row,
                                                            size_t col ) {
                    return set( row, col,
                                NCPA::constants::zero<ELEMENTTYPE>() );
                }

                /**
                 * @brief Sets all elements of the matrix to zero without changing dimensions.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& zero() {
                    return set( NCPA::constants::zero<ELEMENTTYPE>() );
                }

                /**
                 * @brief In-place matrix addition operator.
                 * @param other Matrix to add.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& operator+=(
                    const abstract_matrix<ELEMENTTYPE>& other ) {
                    add( other );
                    return *this;
                }

                /**
                 * @brief In-place scalar addition operator.
                 * @param other Scalar to add.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& operator+=(
                    const ELEMENTTYPE& other ) {
                    add( other );
                    return *this;
                }

                /**
                 * @brief In-place matrix subtraction operator.
                 * @param other Matrix to subtract.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& operator-=(
                    const abstract_matrix<ELEMENTTYPE>& other ) {
                    add( other, -NCPA::constants::one<ELEMENTTYPE>() );
                    return *this;
                }

                /**
                 * @brief In-place scalar subtraction operator.
                 * @param other Scalar to subtract.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& operator-=(
                    const ELEMENTTYPE& other ) {
                    add( -other );
                    return *this;
                }

                /**
                 * @brief In-place element-wise (Hadamard) matrix multiplication operator.
                 * @param other Matrix of multipliers.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& operator*=(
                    const abstract_matrix<ELEMENTTYPE>& other ) {
                    scale( other );
                    return *this;
                }

                /**
                 * @brief In-place scalar multiplication operator.
                 * @param other Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& operator*=(
                    const ELEMENTTYPE& other ) {
                    scale( other );
                    return *this;
                }

                /**
                 * @brief In-place scalar division operator.
                 * @param other Scalar divisor.
                 * @return Reference to `*this`.
                 */
                virtual abstract_matrix<ELEMENTTYPE>& operator/=(
                    const ELEMENTTYPE& other ) {
                    scale( NCPA::constants::one<ELEMENTTYPE>() / other );
                    return *this;
                }

                /**
                 * @brief Equality comparison operator between two `abstract_matrix` instances.
                 * @param a Left-hand matrix.
                 * @param b Right-hand matrix.
                 * @return `true` if `a.equals(b)`.
                 */
                friend bool operator==(
                    const abstract_matrix<ELEMENTTYPE>& a,
                    const abstract_matrix<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                /**
                 * @brief Inequality comparison operator between two `abstract_matrix` instances.
                 * @param a Left-hand matrix.
                 * @param b Right-hand matrix.
                 * @return `true` if `!a.equals(b)`.
                 */
                friend bool operator!=(
                    const abstract_matrix<ELEMENTTYPE>& a,
                    const abstract_matrix<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                /**
                 * @brief Stream insertion operator formatting the matrix row by row.
                 * @param output Target output stream.
                 * @param D Matrix to format.
                 * @return Reference to `output`.
                 */
                friend std::ostream& operator<<(
                    std::ostream& output,
                    const abstract_matrix<ELEMENTTYPE>& D ) {
                    output << "[ ";
                    for (size_t i = 0; i < D.rows(); ++i) {
                        if (i > 0) {
                            output << "  ";
                        }
                        output << "[ ";
                        for (size_t j = 0; j < D.columns(); ++j) {
                            if (j > 0) {
                                output << ", ";
                            }
                            output << D.get( i, j );
                        }
                        output << " ]\n";
                    }
                    output << "]\n";
                    return output;
                }
        };

    }  // namespace linear
}  // namespace NCPA

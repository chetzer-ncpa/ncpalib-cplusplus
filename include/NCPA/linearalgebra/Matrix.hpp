/**
 * @file NCPA/linearalgebra/Matrix.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @version 1.2.0
 * @brief Value-semantics wrapper for polymorphic linear-algebra matrices.
 *
 * `NCPA::linear::Matrix<ELEMENTTYPE>` wraps any concrete
 * `abstract_matrix<ELEMENTTYPE>` storage backend (dense, band-diagonal,
 * symmetric, block, or external library adapters) with copy/move/swap
 * semantics, named static constructors (`dense`, `band_diagonal`, `symmetric`,
 * `symmetric_finite_difference`, `block`, `from_type`), arithmetic operators,
 * LU caching, determinant, and inversion.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * auto A = Matrix<double>::dense( 3, 3 );
 * A.identity().set( 0, 1, 2.0 );
 * auto x = Vector<double>::dense( { 1.0, 2.0, 3.0 } );
 * Vector<double> y = A * x;
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/linearalgebra/abstract_matrix.hpp"
#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/dense_matrix.hpp"
#include "NCPA/linearalgebra/functions.hpp"
#include "NCPA/linearalgebra/symmetric_matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <cmath>
#include <complex>
#include <cstring>
#include <initializer_list>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace linear {
        /**
         * @brief Value-semantics wrapper around a polymorphic `abstract_matrix`.
         * @tparam ELEMENTTYPE Numeric element type (real or complex).
         */
        template<typename ELEMENTTYPE>
        class Matrix<ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public ConcreteCloneBase<Matrix<ELEMENTTYPE>> {
            public:
                friend class Vector<ELEMENTTYPE>;
                friend class LUDecomposition<ELEMENTTYPE>;
                friend class BlockMatrix<ELEMENTTYPE>;

                /**
                 * @brief Default-construct an empty (null) matrix wrapper.
                 */
                Matrix() = default;

                /**
                 * @brief Construct a matrix taking ownership of an `abstract_matrix`.
                 * @param ptr Owning pointer to the underlying matrix implementation.
                 */
                Matrix( std::unique_ptr<abstract_matrix<ELEMENTTYPE>> ptr ) :
                    _ptr { std::move( ptr ) } {}

                /**
                 * @brief Construct a matrix by cloning an `abstract_matrix`.
                 * @param mat Matrix implementation to clone.
                 */
                Matrix( const abstract_matrix<ELEMENTTYPE>& mat ) :
                    _ptr { mat.clone() } {}

                /**
                 * @brief Construct a matrix by moving a concrete
                 *        `abstract_matrix` subclass rvalue directly into owned
                 *        storage without cloning.
                 * @tparam ConcreteMat Concrete (non-abstract) subclass of
                 *         `abstract_matrix<ELEMENTTYPE>`.
                 * @param mat Rvalue concrete matrix backend to move from.
                 */
                template<
                    typename ConcreteMat,
                    std::enable_if_t<
                        std::is_base_of_v<abstract_matrix<ELEMENTTYPE>,
                                          std::decay_t<ConcreteMat>>
                            && !std::is_lvalue_reference_v<ConcreteMat>
                            && !std::is_const_v<
                                std::remove_reference_t<ConcreteMat>>
                            && !std::is_abstract_v<std::decay_t<ConcreteMat>>,
                        int>
                    = 0>
                Matrix( ConcreteMat&& mat ) :
                    _ptr { std::make_unique<std::decay_t<ConcreteMat>>(
                        std::move( mat ) ) } {}

                /**
                 * @brief Creates a zero-initialized dense matrix of dimensions
                 *        @p nrows by @p ncols.
                 * @param nrows Number of rows (default 0).
                 * @param ncols Number of columns (default 0).
                 * @return Newly constructed dense `Matrix<ELEMENTTYPE>`.
                 */
                static Matrix<ELEMENTTYPE> dense( size_t nrows = 0,
                                                  size_t ncols = 0 ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<dense_matrix<ELEMENTTYPE>>( nrows,
                                                                     ncols ) );
                }

                /**
                 * @brief Creates a zero-initialized band-diagonal matrix of
                 *        dimensions @p nrows by @p ncols.
                 * @param nrows Number of rows (default 0).
                 * @param ncols Number of columns (default 0).
                 * @return Newly constructed band-diagonal `Matrix<ELEMENTTYPE>`.
                 */
                static Matrix<ELEMENTTYPE> band_diagonal( size_t nrows = 0,
                                                          size_t ncols = 0 ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<band_diagonal_matrix<ELEMENTTYPE>>(
                            nrows, ncols ) );
                }

                /**
                 * @brief Creates a band-diagonal matrix with specified
                 *        dimensions and initial sub/super-diagonal bandwidths.
                 * @param nrows            Number of rows.
                 * @param ncols            Number of columns.
                 * @param n_lower_offdiags Initial number of subdiagonals.
                 * @param n_upper_offdiags Initial number of superdiagonals.
                 * @return Newly constructed band-diagonal `Matrix<ELEMENTTYPE>`.
                 */
                static Matrix<ELEMENTTYPE> band_diagonal(
                    size_t nrows, size_t ncols, size_t n_lower_offdiags,
                    size_t n_upper_offdiags ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<band_diagonal_matrix<ELEMENTTYPE>>(
                            nrows, ncols, n_lower_offdiags,
                            n_upper_offdiags ) );
                }

                /**
                 * @brief Creates a square symmetric band-diagonal matrix of
                 *        size @p n by @p n.
                 * @param n Matrix dimension (default 0).
                 * @return Newly constructed symmetric `Matrix<ELEMENTTYPE>`.
                 */
                static Matrix<ELEMENTTYPE> symmetric( size_t n = 0 ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<symmetric_matrix<ELEMENTTYPE>>( n,
                                                                         n ) );
                }

                /**
                 * @brief Creates a symmetric band-diagonal matrix of size
                 *        @p nrows by @p ncols.
                 * @param nrows Number of rows.
                 * @param ncols Number of columns (must equal @p nrows).
                 * @return Newly constructed symmetric `Matrix<ELEMENTTYPE>`.
                 * @throws std::invalid_argument If @p nrows != @p ncols.
                 */
                static Matrix<ELEMENTTYPE> symmetric( size_t nrows,
                                                      size_t ncols ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<symmetric_matrix<ELEMENTTYPE>>(
                            nrows, ncols ) );
                }

                /**
                 * @brief Creates a symmetric band-diagonal matrix with explicit
                 *        off-diagonal count and outermost-ones optimization hint.
                 * @param nrows                      Number of rows.
                 * @param ncols                      Number of columns (must equal @p nrows).
                 * @param n_offdiags                 Number of upper/lower off-diagonals.
                 * @param has_ones_on_last_diagonals Optimization hint for unit outermost diagonals (default `false`).
                 * @return Newly constructed symmetric `Matrix<ELEMENTTYPE>`.
                 * @throws std::invalid_argument If @p nrows != @p ncols.
                 */
                static Matrix<ELEMENTTYPE> symmetric(
                    size_t nrows, size_t ncols, size_t n_offdiags,
                    bool has_ones_on_last_diagonals = false ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<symmetric_matrix<ELEMENTTYPE>>(
                            nrows, ncols, n_offdiags,
                            has_ones_on_last_diagonals ) );
                }

                /**
                 * @brief Creates a square symmetric finite-difference matrix
                 *        of size @p n by @p n (outermost band diagonals set to 1).
                 * @param n Matrix dimension (default 0).
                 * @return Newly constructed symmetric finite-difference `Matrix<ELEMENTTYPE>`.
                 */
                static Matrix<ELEMENTTYPE> symmetric_finite_difference(
                    size_t n = 0 ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<symmetric_matrix<ELEMENTTYPE>>(
                            n, n, true ) );
                }

                /**
                 * @brief Creates a symmetric finite-difference matrix of size
                 *        @p nrows by @p ncols.
                 * @param nrows Number of rows.
                 * @param ncols Number of columns (must equal @p nrows).
                 * @return Newly constructed symmetric finite-difference `Matrix<ELEMENTTYPE>`.
                 * @throws std::invalid_argument If @p nrows != @p ncols.
                 */
                static Matrix<ELEMENTTYPE> symmetric_finite_difference(
                    size_t nrows, size_t ncols ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<symmetric_matrix<ELEMENTTYPE>>(
                            nrows, ncols, true ) );
                }

                /**
                 * @brief Creates a symmetric finite-difference matrix with
                 *        explicit off-diagonal bandwidth.
                 * @param nrows      Number of rows.
                 * @param ncols      Number of columns (must equal @p nrows).
                 * @param n_offdiags Number of upper/lower off-diagonals.
                 * @return Newly constructed symmetric finite-difference `Matrix<ELEMENTTYPE>`.
                 * @throws std::invalid_argument If @p nrows != @p ncols.
                 */
                static Matrix<ELEMENTTYPE> symmetric_finite_difference(
                    size_t nrows, size_t ncols, size_t n_offdiags ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<symmetric_matrix<ELEMENTTYPE>>(
                            nrows, ncols, n_offdiags, true ) );
                }

                /**
                 * @brief Creates an empty block matrix configured for the
                 *        specified sub-block storage type.
                 * @param blocktype Storage type for each sub-block (default
                 *                  `matrix_t::DENSE`).
                 * @return Newly constructed block `Matrix<ELEMENTTYPE>`.
                 */
                static Matrix<ELEMENTTYPE> block(
                    matrix_t blocktype = matrix_t::DENSE ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<block_matrix<ELEMENTTYPE>>(
                            blocktype ) );
                }

                /**
                 * @brief Creates a sized block matrix with uniform sub-block
                 *        dimensions.
                 * @param rows_of_blocks Number of block rows.
                 * @param cols_of_blocks Number of block columns.
                 * @param rows_per_block Scalar rows per block.
                 * @param cols_per_block Scalar columns per block.
                 * @param blocktype      Storage type for each sub-block
                 *                       (default `matrix_t::DENSE`).
                 * @return Newly constructed block `Matrix<ELEMENTTYPE>`.
                 */
                static Matrix<ELEMENTTYPE> block(
                    size_t rows_of_blocks, size_t cols_of_blocks,
                    size_t rows_per_block, size_t cols_per_block,
                    matrix_t blocktype = matrix_t::DENSE ) {
                    return Matrix<ELEMENTTYPE>(
                        std::make_unique<block_matrix<ELEMENTTYPE>>(
                            rows_of_blocks, cols_of_blocks, rows_per_block,
                            cols_per_block, blocktype ) );
                }

                /**
                 * @brief Creates a `Matrix<ELEMENTTYPE>` from a runtime
                 *        `matrix_t` storage tag.
                 * @param mattype Storage type (`DENSE`, `BAND_DIAGONAL`,
                 *                `SYMMETRIC`, `SYMMETRIC_FINITE_DIFFERENCE`,
                 *                or `BLOCK`).
                 * @param nrows   Initial number of rows (default 0).
                 * @param ncols   Initial number of columns (default 0).
                 * @return Newly constructed `Matrix<ELEMENTTYPE>`.
                 * @throws std::logic_error If @p mattype is unknown or
                 *                          unsupported.
                 */
                static Matrix<ELEMENTTYPE> from_type( matrix_t mattype,
                                                      size_t nrows = 0,
                                                      size_t ncols = 0 ) {
                    switch (mattype) {
                        case matrix_t::DENSE:
                            return dense( nrows, ncols );
                        case matrix_t::BAND_DIAGONAL:
                            return band_diagonal( nrows, ncols );
                        case matrix_t::SYMMETRIC:
                            return symmetric( nrows, ncols );
                        case matrix_t::SYMMETRIC_FINITE_DIFFERENCE:
                            return symmetric_finite_difference( nrows, ncols );
                        case matrix_t::BLOCK:
                            if (nrows > 0 && ncols > 0) {
                                return block( 1, 1, nrows, ncols,
                                              matrix_t::DENSE );
                            }
                            return block( matrix_t::DENSE );
                        default:
                            throw std::logic_error(
                                "Unknown or unsupported matrix type "
                                "requested" );
                    }
                }

                /**
                 * @brief Copy-construct by deep-cloning the underlying matrix.
                 * @param other Matrix to copy.
                 */
                Matrix( const Matrix<ELEMENTTYPE>& other ) :
                    ConcreteCloneBase<Matrix<ELEMENTTYPE>>( other ) {
                    if (other._ptr) {
                        _ptr = other._ptr->clone();
                    }
                }

                /**
                 * @brief Move-construct by transferring ownership from @p source.
                 * @param source Matrix to move from.
                 */
                Matrix( Matrix<ELEMENTTYPE>&& source ) noexcept {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~Matrix() = default;

                /**
                 * @brief Swap two `Matrix` wrappers and their cached LU decompositions.
                 * @param a First matrix.
                 * @param b Second matrix.
                 */
                friend void swap( Matrix<ELEMENTTYPE>& a,
                                  Matrix<ELEMENTTYPE>& b ) noexcept {
                    a._ptr.swap( b._ptr );
                    a._lu.swap( b._lu );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Matrix value to assign from.
                 * @return Reference to `*this`.
                 */
                Matrix<ELEMENTTYPE>& operator=(
                    Matrix<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Add another matrix element-wise in place.
                 * @param other Matrix of identical dimensions to add.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if either matrix is uninitialized.
                 * @throws std::invalid_argument if dimensions differ.
                 */
                virtual Matrix<ELEMENTTYPE>& add(
                    const Matrix<ELEMENTTYPE>& other ) {
                    check();
                    other.check();
                    check_same_size( other );
                    *_ptr += *( other._ptr );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Add a scalar value to stored entries in place.
                 * @param other Scalar value to add.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if the matrix is uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& add( ELEMENTTYPE other ) {
                    check();
                    *_ptr += other;
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Replace this matrix with its conjugate transpose (Hermitian adjoint).
                 * @return Reference to `*this`.
                 * @throws std::logic_error if the matrix is uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& adjoint() {
                    check();
                    _ptr->adjoint();
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Export matrix contents into a 2-D C array.
                 * @param nrows Row count (updated if allocated).
                 * @param ncols Column count (updated if allocated).
                 * @param vals Pointer to a 2-D array; allocated if null.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if the matrix is uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& as_array( size_t& nrows,
                                                       size_t& ncols,
                                                       ELEMENTTYPE **& vals ) {
                    check();
                    _ptr->as_array( nrows, ncols, vals );
                    return *this;
                }

                /**
                 * @brief Check whether this wrapper holds a non-null matrix backend.
                 * @return `true` if initialized, `false` otherwise.
                 */
                virtual explicit operator bool() const {
                    return static_cast<bool>( _ptr );
                }

                /**
                 * @brief Return the total bandwidth of the matrix.
                 * @return Total bandwidth, or 0 if uninitialized.
                 */
                virtual size_t bandwidth() const {
                    return ( _ptr ? _ptr->bandwidth() : 0 );
                }

                /**
                 * @brief Zero out entries whose magnitude is below @p tol.
                 * @param tol Magnitude threshold.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& clean( ELEMENTTYPE tol ) {
                    if (_ptr) {
                        _ptr->clean( tol );
                    }
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Clear all elements and reset dimensions to 0x0.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& clear() {
                    if (_ptr) {
                        _ptr->clear();
                    }
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Return the number of columns.
                 * @return Column count, or 0 if uninitialized.
                 */
                virtual size_t columns() const {
                    return ( _ptr ? _ptr->columns() : 0 );
                }

                /**
                 * @brief Replace every entry with its complex conjugate in place.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if the matrix is uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& conjugate() {
                    check();
                    _ptr->conjugate();
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Copy contents from another `Matrix` while retaining this backend when possible.
                 * @param other Source matrix.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& copy(
                    const Matrix<ELEMENTTYPE>& other ) {
                    this->_clear_cache();
                    if (!other._ptr) {
                        _ptr.reset();
                        return *this;
                    }
                    if (_ptr) {
                        _ptr->copy( *other._ptr );
                    } else {
                        _ptr = other._ptr->clone();
                    }
                    return *this;
                }

                /**
                 * @brief Compute the determinant of a square matrix.
                 * @return Matrix determinant (1 for empty, 0 for singular).
                 * @throws std::logic_error if the matrix is not square.
                 */
                virtual ELEMENTTYPE determinant() const {
                    if (!this->is_square()) {
                        throw std::logic_error(
                            "Cannot compute determinant of a non-square "
                            "matrix" );
                    }
                    if (this->is_empty()) {
                        return NCPA::math::one<ELEMENTTYPE>();
                    }
                    if (this->is_zero()) {
                        return _zero;
                    }
                    if (this->is_identity()) {
                        return NCPA::math::one<ELEMENTTYPE>();
                    }
                    if (this->is_diagonal() || this->is_upper_triangular()
                        || this->is_lower_triangular()) {
                        ELEMENTTYPE prod = NCPA::math::one<ELEMENTTYPE>();
                        for (size_t i = 0; i < this->diagonal_size( 0 ); ++i) {
                            prod *= this->get( i, i );
                        }
                        return prod;
                    }
                    if (this->is_band_diagonal()) {
                        try {
                            BandDiagonalLUDecomposition<ELEMENTTYPE> blu;
                            blu.decompose( *this );
                            return blu.lower().determinant()
                                 * blu.upper().determinant();
                        } catch (const std::exception&) {
                            // Fall back to pivoted dense LU if band LU
                            // encounters a zero pivot.
                        }
                    }
                    LUDecomposition<ELEMENTTYPE> lu;
                    try {
                        lu.decompose( *this, true );
                    } catch (const std::invalid_argument&) {
                        return _zero;
                    } catch (const std::runtime_error&) {
                        return _zero;
                    }
                    return static_cast<ELEMENTTYPE>( lu.pivot_sign() )
                         * lu.lower().determinant()
                         * lu.upper().determinant();
                }

                /**
                 * @brief Return the length of the diagonal at @p offset.
                 * @param offset Signed diagonal offset (0 = main, >0 = super, <0 = sub).
                 * @return Number of elements on that diagonal.
                 */
                virtual size_t diagonal_size( int offset = 0 ) const {
                    return matrix_diagonal_size( this->rows(), this->columns(),
                                                 offset );
                }

                /**
                 * @brief Return all populated signed diagonal offsets.
                 * @return Vector of diagonal offsets, or empty if uninitialized.
                 */
                virtual std::vector<int> diagonals() const {
                    return ( _ptr ? _ptr->diagonals() : std::vector<int>() );
                }

                /**
                 * @brief Test approximate equality with another matrix.
                 * @param other Matrix to compare against.
                 * @return `true` if both are empty or element-wise equal within tolerance.
                 */
                virtual bool equals( const Matrix<ELEMENTTYPE>& other ) const {
                    if (this->is_empty() && other.is_empty()) {
                        return true;
                    }
                    if (this->is_empty() || other.is_empty()) {
                        return false;
                    }
                    return _ptr->equals( *( other._ptr ) );
                }

                /**
                 * @brief Finalize the underlying matrix storage if required by the backend.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& finalize() {
                    if (_ptr) {
                        _ptr->finalize();
                    }
                    return *this;
                }

                /**
                 * @brief Read entry `(row, col)`.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @return Const reference to the entry (or zero if uninitialized).
                 */
                virtual const ELEMENTTYPE& get( size_t row,
                                                size_t col ) const {
                    return ( _ptr ? _ptr->get( row, col ) : _zero );
                }

                /**
                 * @brief Read element @p ind from a row matrix or column matrix.
                 * @param ind Zero-based element index.
                 * @return Const reference to the entry (or zero if uninitialized).
                 * @throws std::range_error if the matrix is neither a row nor column matrix.
                 */
                virtual const ELEMENTTYPE& get( size_t ind ) const {
                    if (*this) {
                        if (is_row_matrix()) {
                            return get( 0, ind );
                        } else if (is_column_matrix()) {
                            return get( ind, 0 );
                        } else {
                            throw std::range_error(
                                "Both dimensions must be specified for "
                                "non-row and non-column matrices" );
                        }
                    }
                    return _zero;
                }

                /**
                 * @brief Extract column @p col as a `Vector`.
                 * @param col Zero-based column index.
                 * @return Owning pointer to the column vector, or null if uninitialized.
                 */
                virtual std::unique_ptr<Vector<ELEMENTTYPE>> get_column(
                    size_t col ) const {
                    if (_ptr) {
                        return std::make_unique<Vector<ELEMENTTYPE>>(
                            _ptr->get_column( col ) );
                    }
                    return std::unique_ptr<Vector<ELEMENTTYPE>>();
                }

                /**
                 * @brief Extract diagonal @p offset as a `Vector`.
                 * @param offset Signed diagonal offset (0 = main).
                 * @return Owning pointer to the diagonal vector, or null if uninitialized.
                 */
                virtual std::unique_ptr<Vector<ELEMENTTYPE>> get_diagonal(
                    int offset = 0 ) const {
                    if (_ptr) {
                        return std::make_unique<Vector<ELEMENTTYPE>>(
                            _ptr->get_diagonal( offset ) );
                    }
                    return std::unique_ptr<Vector<ELEMENTTYPE>>();
                }

                /**
                 * @brief Extract row @p row as a `Vector`.
                 * @param row Zero-based row index.
                 * @return Owning pointer to the row vector, or null if uninitialized.
                 */
                virtual std::unique_ptr<Vector<ELEMENTTYPE>> get_row(
                    size_t row ) const {
                    if (_ptr) {
                        return std::make_unique<Vector<ELEMENTTYPE>>(
                            _ptr->get_row( row ) );
                    }
                    return std::unique_ptr<Vector<ELEMENTTYPE>>();
                }

                /**
                 * @brief Set this matrix to the identity matrix with its current dimensions.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if uninitialized or not square.
                 */
                virtual Matrix<ELEMENTTYPE>& identity() {
                    check();
                    this->_clear_cache();
                    _ptr->identity();
                    return *this;
                }

                /**
                 * @brief Resize and set this matrix to an identity matrix.
                 * @param rows Number of rows.
                 * @param cols Number of columns (defaults to @p rows when 0).
                 * @return Reference to `*this`.
                 * @throws std::logic_error if uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& identity( size_t rows,
                                                       size_t cols = 0 ) {
                    check();
                    if (cols == 0) {
                        cols = rows;
                    }
                    this->_clear_cache();
                    _ptr->identity( rows, cols );
                    return *this;
                }

                /**
                 * @brief Return a new matrix equal to the inverse of this matrix.
                 * @return Inverted matrix copy.
                 * @throws std::logic_error if not square.
                 * @throws std::runtime_error if singular.
                 */
                virtual Matrix<ELEMENTTYPE> inverse() const {
                    Matrix<ELEMENTTYPE> inv = *this;
                    return inv.invert();
                }

                /**
                 * @brief Invert this matrix in place, dispatching to specialized
                 *        diagonal, tridiagonal, or general LU inversion.
                 * @return Reference to `*this`.
                 * @throws std::runtime_error if the matrix is zero or singular.
                 * @throws std::logic_error if not square.
                 */
                virtual Matrix<ELEMENTTYPE>& invert() {
                    if (this->is_empty()) {
                        return *this;
                    }
                    if (this->is_zero()) {
                        throw std::runtime_error(
                            "Zero matrices are singular and cannot be "
                            "inverted" );
                    }
                    if (this->is_diagonal()) {
                        return this->invert_diagonal();
                    }
                    if (this->is_tridiagonal()) {
                        return this->invert_tridiagonal();
                    }
                    return this->invert_general();
                }

                /**
                 * @brief Invert a diagonal matrix in place.
                 * @return Reference to `*this`.
                 * @throws std::range_error if not square or any diagonal entry is zero.
                 */
                virtual Matrix<ELEMENTTYPE>& invert_diagonal() {
                    if (!this->is_square()) {
                        throw std::range_error(
                            "Cannot invert a non-square matrix" );
                    }
                    const size_t ds = this->diagonal_size( 0 );
                    for (size_t i = 0; i < ds; ++i) {
                        if (this->is_zero( i, i )) {
                            std::ostringstream oss;
                            oss << "Element " << i
                                << " of input matrix is zero, matrix is "
                                   "singular";
                            throw std::range_error( oss.str() );
                        }
                        this->set(
                            i, i,
                            NCPA::math::one<ELEMENTTYPE>() / this->get( i, i ) );
                    }
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Invert a general square matrix in place via LU solves.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if not square.
                 * @throws std::runtime_error if singular.
                 */
                virtual Matrix<ELEMENTTYPE>& invert_general() {
                    if (!this->is_square()) {
                        throw std::logic_error(
                            "Cannot invert a non-square matrix" );
                    }
                    Solver<ELEMENTTYPE> solver
                        = SolverFactory<ELEMENTTYPE>::build( solver_t::BASIC );
                    solver.set_system_matrix( *this );
                    Matrix<ELEMENTTYPE> inv
                        = Matrix<ELEMENTTYPE>::dense( this->rows(),
                                                      this->columns() );
                    Vector<ELEMENTTYPE> vec
                        = Vector<ELEMENTTYPE>::sparse( this->columns() );

                    for (size_t i = 0; i < this->columns(); ++i) {
                        vec.zero().set( i, NCPA::math::one<ELEMENTTYPE>() );
                        inv.set_column( i, solver.solve( vec ) );
                    }
                    swap( *this, inv );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Invert a tridiagonal matrix in place using the Usmani recurrence
                 *        (with automatic fallback to `invert_general()` on overflow/underflow).
                 * @return Reference to `*this`.
                 * @throws std::logic_error if not square.
                 * @throws std::runtime_error if singular.
                 */
                virtual Matrix<ELEMENTTYPE>& invert_tridiagonal() {
                    if (!this->is_square()) {
                        throw std::logic_error(
                            "Cannot invert a non-square matrix" );
                    }
                    const size_t n = this->diagonal_size( 0 );
                    if (n == 0) {
                        return *this;
                    }
                    const ELEMENTTYPE one = NCPA::math::one<ELEMENTTYPE>();
                    if (n == 1) {
                        if (NCPA::constants::is_zero( this->get( 0, 0 ) )) {
                            throw std::runtime_error(
                                "Tridiagonal matrix is singular and cannot be "
                                "inverted" );
                        }
                        Matrix<ELEMENTTYPE> T
                            = Matrix<ELEMENTTYPE>::dense( 1, 1 );
                        T.set( 0, 0, one / this->get( 0, 0 ) );
                        swap( *this, T );
                        this->_clear_cache();
                        return *this;
                    }

                    std::vector<ELEMENTTYPE> theta( n + 1 ), phi( n + 2 );
                    theta[ 0 ]   = one;
                    theta[ 1 ]   = this->get( 0, 0 );
                    phi[ n ]     = this->get( n - 1, n - 1 );
                    phi[ n + 1 ] = one;

                    for (size_t i = 2; i <= n; ++i) {
                        theta[ i ] = this->get( i - 1, i - 1 ) * theta[ i - 1 ]
                                   - this->get( i - 2, i - 1 )
                                         * this->get( i - 1, i - 2 )
                                         * theta[ i - 2 ];
                        const size_t iprime = n - i + 1;
                        phi[ iprime ]
                            = this->get( iprime - 1, iprime - 1 )
                                  * phi[ iprime + 1 ]
                            - this->get( iprime - 1, iprime )
                                  * this->get( iprime, iprime - 1 )
                                  * phi[ iprime + 2 ];
                    }

                    const double abs_det = std::abs( theta[ n ] );
                    if (abs_det == 0.0) {
                        throw std::runtime_error(
                            "Tridiagonal matrix is singular and cannot be "
                            "inverted" );
                    }
                    if (!std::isfinite( abs_det ) || abs_det < 1.0e-250
                        || abs_det > 1.0e250) {
                        // Recurrence overflowed/underflowed; fall back to
                        // pivoted LU inversion.
                        return this->invert_general();
                    }

                    Matrix<ELEMENTTYPE> T = Matrix<ELEMENTTYPE>::dense( n, n );

                    for (size_t i = 1; i <= n; ++i) {
                        const size_t r = i - 1;
                        T.set( r, r,
                               theta[ i - 1 ] * phi[ i + 1 ] / theta[ n ] );

                        if (i < n) {
                            ELEMENTTYPE bprod = one;
                            for (size_t j = i + 1; j <= n; ++j) {
                                const size_t c = j - 1;
                                const ELEMENTTYPE sign
                                    = ( ( i + j ) % 2 == 0 ) ? one : -one;
                                bprod *= this->get( j - 2, j - 1 );
                                T.set( r, c,
                                       sign * bprod * theta[ i - 1 ]
                                           * phi[ j + 1 ] / theta[ n ] );
                            }
                        }

                        if (i > 1) {
                            ELEMENTTYPE cprod = one;
                            for (size_t j = i - 1; j >= 1; --j) {
                                const size_t c = j - 1;
                                const ELEMENTTYPE sign
                                    = ( ( i + j ) % 2 == 0 ) ? one : -one;
                                cprod *= this->get( j, j - 1 );
                                T.set( r, c,
                                       sign * cprod * theta[ j - 1 ]
                                           * phi[ i + 1 ] / theta[ n ] );
                            }
                        }
                    }
                    swap( *this, T );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Report whether the matrix is band-diagonal.
                 * @return `true` if band-diagonal or uninitialized.
                 */
                virtual bool is_band_diagonal() const {
                    return ( _ptr ? _ptr->is_band_diagonal() : true );
                }

                /**
                 * @brief Report whether the underlying storage is a block matrix.
                 * @return `true` if block matrix, `false` otherwise.
                 */
                virtual bool is_block_matrix() const {
                    return ( _ptr ? _ptr->is_block_matrix() : false );
                }

                /**
                 * @brief Report whether the matrix has exactly one column.
                 * @return `true` if `columns() == 1`.
                 */
                virtual bool is_column_matrix() const {
                    return ( columns() == 1 );
                }

                /**
                 * @brief Report whether all non-zero entries lie on the main diagonal.
                 * @return `true` if diagonal or uninitialized.
                 */
                virtual bool is_diagonal() const {
                    return ( _ptr ? _ptr->is_diagonal() : true );
                }

                /**
                 * @brief Report whether the matrix is empty or uninitialized.
                 * @return `true` if empty/null.
                 */
                virtual bool is_empty() const {
                    return ( _ptr ? _ptr->is_empty() : true );
                }

                /**
                 * @brief Report whether the backend is finalized.
                 * @return `true` if finalized or uninitialized.
                 */
                virtual bool is_finalized() const {
                    return ( _ptr ? _ptr->is_finalized() : true );
                }

                /**
                 * @brief Report whether the matrix equals its conjugate transpose.
                 * @return `true` if Hermitian or uninitialized.
                 */
                virtual bool is_hermitian() const {
                    return ( _ptr ? _ptr->is_hermitian() : true );
                }

                /**
                 * @brief Report whether the matrix is an identity matrix.
                 * @return `true` if identity.
                 */
                virtual bool is_identity() const {
                    return ( _ptr ? _ptr->is_identity() : false );
                }

                /**
                 * @brief Report whether all entries above the main diagonal are zero.
                 * @return `true` if lower triangular or uninitialized.
                 */
                virtual bool is_lower_triangular() const {
                    return ( _ptr ? _ptr->is_lower_triangular() : true );
                }

                /**
                 * @brief Alias for `is_zero()`.
                 * @return `true` if all entries are zero.
                 */
                virtual bool is_null() const { return this->is_zero(); }

                /**
                 * @brief Report whether the matrix has exactly one row.
                 * @return `true` if `rows() == 1`.
                 */
                virtual bool is_row_matrix() const { return ( rows() == 1 ); }

                /**
                 * @brief Report whether the matrix has equal row and column counts.
                 * @return `true` if square or uninitialized.
                 */
                virtual bool is_square() const {
                    return ( _ptr ? _ptr->is_square() : true );
                }

                /**
                 * @brief Report whether the matrix is symmetric.
                 * @return `true` if symmetric or uninitialized.
                 */
                virtual bool is_symmetric() const {
                    return ( _ptr ? _ptr->is_symmetric() : true );
                }

                /**
                 * @brief Report whether the matrix is tridiagonal.
                 * @return `true` if tridiagonal or uninitialized.
                 */
                virtual bool is_tridiagonal() const {
                    return ( _ptr ? _ptr->is_tridiagonal() : true );
                }

                /**
                 * @brief Report whether all entries below the main diagonal are zero.
                 * @return `true` if upper triangular or uninitialized.
                 */
                virtual bool is_upper_triangular() const {
                    return ( _ptr ? _ptr->is_upper_triangular() : true );
                }

                /**
                 * @brief Report whether all matrix entries are zero.
                 * @return `true` if zero or uninitialized.
                 */
                virtual bool is_zero() const {
                    return ( _ptr ? _ptr->is_zero() : true );
                }

                /**
                 * @brief Report whether entry `(r, c)` is zero.
                 * @param r Zero-based row index.
                 * @param c Zero-based column index.
                 * @return `true` if zero or uninitialized.
                 */
                virtual bool is_zero( size_t r, size_t c ) const {
                    return ( _ptr ? _ptr->is_zero( r, c ) : true );
                }

                /**
                 * @brief Compute left vector-matrix product `other^T * (*this)`.
                 * @param other Left-hand vector operand.
                 * @return Product vector.
                 * @throws std::logic_error if uninitialized.
                 * @throws std::invalid_argument if `rows() != other.size()`.
                 */
                virtual Vector<ELEMENTTYPE> left_multiply(
                    const Vector<ELEMENTTYPE>& other ) const {
                    check();
                    other.check_pointer();
                    if (rows() != other.size()) {
                        throw std::invalid_argument(
                            "Vector-matrix size mismatch: cannot multiply" );
                    }
                    return Vector<ELEMENTTYPE>(
                        _ptr->left_multiply( *( other._ptr ) ) );
                }

                /**
                 * @brief Resize this matrix to match the dimensions of @p other.
                 * @param other Template matrix whose dimensions are copied.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& like(
                    const Matrix<ELEMENTTYPE>& other ) {
                    return this->resize( other.rows(), other.columns() );
                }

                /**
                 * @brief Return the number of non-zero subdiagonals.
                 * @return Lower bandwidth, or 0 if uninitialized.
                 */
                virtual size_t lower_bandwidth() const {
                    return ( _ptr ? _ptr->lower_bandwidth() : 0 );
                }

                /**
                 * @brief Return the cached LU decomposition, computing it lazily if needed.
                 * @return Reference to the cached `LUDecomposition`.
                 * @throws std::logic_error if uninitialized.
                 */
                virtual LUDecomposition<ELEMENTTYPE>& lu() {
                    check();
                    if (!_lu) {
                        this->lu_decompose();
                    }
                    return *_lu;
                }

                /**
                 * @brief Compute and cache the LU decomposition of this matrix.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& lu_decompose() {
                    check();
                    _lu = std::make_unique<LUDecomposition<ELEMENTTYPE>>();
                    _lu->decompose( *this );
                    return *this;
                }

                /**
                 * @brief Right-multiply this matrix by @p other in place (`*this = *this * other`).
                 * @param other Right-hand matrix operand.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if either matrix is uninitialized.
                 * @throws std::invalid_argument if `columns() != other.rows()`.
                 */
                virtual Matrix<ELEMENTTYPE>& multiply(
                    const Matrix<ELEMENTTYPE>& other ) {
                    check();
                    other.check();
                    if (columns() != other.rows()) {
                        throw std::invalid_argument(
                            "Matrix size mismatch: cannot multiply" );
                    }
                    Matrix<ELEMENTTYPE> newmat(
                        _ptr->multiply( *( other._ptr ) ) );
                    swap( *this, newmat );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Print the formatted matrix to an output stream.
                 * @param os Target output stream (defaults to `std::cout`).
                 */
                virtual void print( std::ostream& os = std::cout ) const {
                    os << *this << std::endl;
                }

                /**
                 * @brief Resize the matrix to `rows x cols`.
                 * @param rows New row count.
                 * @param cols New column count.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& resize( size_t rows,
                                                     size_t cols ) {
                    check();
                    if (rows != this->rows() || cols != this->columns()) {
                        this->_clear_cache();
                        _ptr->resize( rows, cols );
                    }
                    return *this;
                }

                /**
                 * @brief Compute right matrix-vector product `(*this) * other`.
                 * @param other Right-hand vector operand.
                 * @return Product vector.
                 * @throws std::logic_error if uninitialized.
                 * @throws std::invalid_argument if `columns() != other.size()`.
                 */
                virtual Vector<ELEMENTTYPE> right_multiply(
                    const Vector<ELEMENTTYPE>& other ) const {
                    check();
                    other.check_pointer();
                    if (columns() != other.size()) {
                        throw std::invalid_argument(
                            "Matrix-vector size mismatch: cannot multiply" );
                    }
                    return Vector<ELEMENTTYPE>(
                        _ptr->right_multiply( *( other._ptr ) ) );
                }

                /**
                 * @brief Return the number of rows.
                 * @return Row count, or 0 if uninitialized.
                 */
                virtual size_t rows() const {
                    return ( _ptr ? _ptr->rows() : 0 );
                }

                /**
                 * @brief Scale entries element-wise (Hadamard product) by @p other in place.
                 * @param other Matrix of matching dimensions.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if either matrix is uninitialized.
                 * @throws std::invalid_argument if dimensions differ.
                 */
                virtual Matrix<ELEMENTTYPE>& scale(
                    const Matrix<ELEMENTTYPE>& other ) {
                    check();
                    other.check();
                    check_same_size( other );
                    _ptr->scale( *other._ptr );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Scale every entry by a scalar multiplier in place.
                 * @param other Scalar factor.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& scale( ELEMENTTYPE other ) {
                    check();
                    *_ptr *= other;
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set entry `(row, col)` to @p val.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& set( size_t row, size_t col,
                                                  ELEMENTTYPE val ) {
                    check();
                    _ptr->set( row, col, val );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Fill stored entries with a constant value @p val.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE>& set( ELEMENTTYPE val ) {
                    check();
                    _ptr->set( val );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set all entries in column @p col to a constant value.
                 * @param col Zero-based column index.
                 * @param val Constant value to assign.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column( size_t col,
                                                         ELEMENTTYPE val ) {
                    check();
                    _ptr->set_column( col, val );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set selected entries in column @p col from raw arrays.
                 * @param col Zero-based column index.
                 * @param nvals Number of entries.
                 * @param indices Array of row indices.
                 * @param vals Array of element values.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, size_t nvals, const size_t *indices,
                    const ELEMENTTYPE *vals ) {
                    check();
                    _ptr->set_column( col, nvals, indices, vals );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set selected entries in column @p col from index/value vectors.
                 * @param col Zero-based column index.
                 * @param colinds Row indices to assign.
                 * @param vals Values corresponding to @p colinds.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, const std::vector<size_t>& colinds,
                    const std::vector<ELEMENTTYPE>& vals ) {
                    check();
                    _ptr->set_column( col, colinds, vals );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set all entries of column @p col from a vector.
                 * @param col Zero-based column index.
                 * @param vals Column values.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, const std::vector<ELEMENTTYPE>& vals ) {
                    check();
                    _ptr->set_column( col, vals );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set selected entries in column @p col from initializer lists.
                 * @param col Zero-based column index.
                 * @param colinds Row indices to assign.
                 * @param vals Values corresponding to @p colinds.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, std::initializer_list<size_t> colinds,
                    std::initializer_list<ELEMENTTYPE> vals ) {
                    check();
                    _ptr->set_column( col, colinds, vals );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set all entries of column @p col from an initializer list.
                 * @param col Zero-based column index.
                 * @param vals Column values.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, std::initializer_list<ELEMENTTYPE> vals ) {
                    return set_column( col, std::vector<ELEMENTTYPE>( vals ) );
                }

                /**
                 * @brief Set column @p col from an `abstract_vector`.
                 * @param col Zero-based column index.
                 * @param vec Source vector.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, const abstract_vector<ELEMENTTYPE>& vec ) {
                    return set_column( col, vec.as_std() );
                }

                /**
                 * @brief Set column @p col from a `Vector`.
                 * @param col Zero-based column index.
                 * @param vec Source vector.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, const Vector<ELEMENTTYPE>& vec ) {
                    return set_column( col, vec.as_std() );
                }

                /**
                 * @brief Set column @p col from a `unique_ptr<Vector>`.
                 * @param col Zero-based column index.
                 * @param vec Non-null owning pointer to source vector.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument if @p vec is null.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col,
                    const std::unique_ptr<Vector<ELEMENTTYPE>>& vec ) {
                    if (!vec) {
                        throw std::invalid_argument(
                            "Matrix.set_column(): null vector pointer" );
                    }
                    return set_column( col, *vec );
                }

                /**
                 * @brief Copy column @p matcol of @p mat into column @p col of this matrix.
                 * @param col Destination column index.
                 * @param mat Source matrix.
                 * @param matcol Source column index.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument if @p mat is empty.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, const Matrix<ELEMENTTYPE>& mat,
                    size_t matcol ) {
                    auto c = mat.get_column( matcol );
                    if (!c) {
                        throw std::invalid_argument(
                            "Matrix.set_column(): source matrix is empty" );
                    }
                    return set_column( col, c->as_std() );
                }

                /**
                 * @brief Copy column @p matcol of `@p *mat` into column @p col of this matrix.
                 * @param col Destination column index.
                 * @param mat Non-null pointer to source matrix.
                 * @param matcol Source column index.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument if @p mat is null.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col,
                    const std::unique_ptr<Matrix<ELEMENTTYPE>>& mat,
                    size_t matcol ) {
                    if (!mat) {
                        throw std::invalid_argument(
                            "Matrix.set_column(): null matrix pointer" );
                    }
                    return set_column( col, *mat, matcol );
                }

                /**
                 * @brief Copy a single-column matrix into column @p col.
                 * @param col Destination column index.
                 * @param mat Source column matrix (`columns() == 1`).
                 * @return Reference to `*this`.
                 * @throws std::logic_error if @p mat is not a column matrix.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col, const Matrix<ELEMENTTYPE>& mat ) {
                    if (!mat.is_column_matrix()) {
                        throw std::logic_error(
                            "Matrix is not a column matrix" );
                    }
                    return set_column( col, mat, 0 );
                }

                /**
                 * @brief Copy a single-column matrix pointer into column @p col.
                 * @param col Destination column index.
                 * @param mat Non-null pointer to a column matrix.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument if @p mat is null.
                 */
                virtual Matrix<ELEMENTTYPE>& set_column(
                    size_t col,
                    const std::unique_ptr<Matrix<ELEMENTTYPE>>& mat ) {
                    if (!mat) {
                        throw std::invalid_argument(
                            "Matrix.set_column(): null matrix pointer" );
                    }
                    return set_column( col, *mat );
                }

                /**
                 * @brief Fill diagonal @p offset with a constant value @p val.
                 * @param val Constant value.
                 * @param offset Signed diagonal offset (0 = main).
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_diagonal( ELEMENTTYPE val,
                                                           int offset = 0 ) {
                    check();
                    _ptr->set_diagonal( val, offset );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set diagonal @p offset from a raw array.
                 * @param nvals Number of elements.
                 * @param vals Pointer to diagonal values.
                 * @param offset Signed diagonal offset (0 = main).
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_diagonal(
                    size_t nvals, const ELEMENTTYPE *vals, int offset = 0 ) {
                    check();
                    _ptr->set_diagonal( nvals, vals, offset );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set diagonal @p offset from a `std::vector`.
                 * @param vals Diagonal values.
                 * @param offset Signed diagonal offset (0 = main).
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_diagonal(
                    const std::vector<ELEMENTTYPE>& vals, int offset = 0 ) {
                    check();
                    _ptr->set_diagonal( vals, offset );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set diagonal @p offset from an initializer list.
                 * @param vals Diagonal values.
                 * @param offset Signed diagonal offset (0 = main).
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_diagonal(
                    std::initializer_list<ELEMENTTYPE> vals, int offset = 0 ) {
                    return this->set_diagonal(
                        std::vector<ELEMENTTYPE>( vals ), offset );
                }

                /**
                 * @brief Set diagonal @p offset from an `abstract_vector`.
                 * @param vec Source vector.
                 * @param offset Signed diagonal offset (0 = main).
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_diagonal(
                    const abstract_vector<ELEMENTTYPE>& vec, int offset = 0 ) {
                    return set_diagonal( vec.as_std(), offset );
                }

                /**
                 * @brief Set diagonal @p offset from a `Vector`.
                 * @param vec Source vector.
                 * @param offset Signed diagonal offset (0 = main).
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_diagonal(
                    const Vector<ELEMENTTYPE>& vec, int offset = 0 ) {
                    return set_diagonal( vec.as_std(), offset );
                }

                /**
                 * @brief Fill row @p row with a constant value @p val.
                 * @param row Zero-based row index.
                 * @param val Constant value.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row( size_t row,
                                                      ELEMENTTYPE val ) {
                    check();
                    _ptr->set_row( row, val );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set selected entries in row @p row from raw arrays.
                 * @param row Zero-based row index.
                 * @param nvals Number of entries.
                 * @param indices Array of column indices.
                 * @param vals Array of values.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, size_t nvals, const size_t *indices,
                    const ELEMENTTYPE *vals ) {
                    check();
                    _ptr->set_row( row, nvals, indices, vals );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set selected entries in row @p row from index/value vectors.
                 * @param row Zero-based row index.
                 * @param rowinds Column indices to assign.
                 * @param vals Values corresponding to @p rowinds.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, const std::vector<size_t>& rowinds,
                    const std::vector<ELEMENTTYPE>& vals ) {
                    check();
                    _ptr->set_row( row, rowinds, vals );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set all entries of row @p row from a `std::vector`.
                 * @param row Zero-based row index.
                 * @param vals Row values.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, const std::vector<ELEMENTTYPE>& vals ) {
                    check();
                    _ptr->set_row( row, vals );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set selected entries in row @p row from initializer lists.
                 * @param row Zero-based row index.
                 * @param rowinds Column indices to assign.
                 * @param vals Values corresponding to @p rowinds.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, std::initializer_list<size_t> rowinds,
                    std::initializer_list<ELEMENTTYPE> vals ) {
                    check();
                    _ptr->set_row( row, rowinds, vals );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set all entries of row @p row from an initializer list.
                 * @param row Zero-based row index.
                 * @param vals Row values.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, std::initializer_list<ELEMENTTYPE> vals ) {
                    return set_row( row, std::vector<ELEMENTTYPE>( vals ) );
                }

                /**
                 * @brief Set row @p row from an `abstract_vector`.
                 * @param row Zero-based row index.
                 * @param vec Source vector.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, const abstract_vector<ELEMENTTYPE>& vec ) {
                    check();
                    _ptr->set_row( row, vec );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Set row @p row from a `Vector`.
                 * @param row Zero-based row index.
                 * @param vec Source vector.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, const Vector<ELEMENTTYPE>& vec ) {
                    return set_row( row, vec.as_std() );
                }

                /**
                 * @brief Set row @p row from a `unique_ptr<Vector>`.
                 * @param row Zero-based row index.
                 * @param vec Non-null pointer to source vector.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument if @p vec is null.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row,
                    const std::unique_ptr<Vector<ELEMENTTYPE>>& vec ) {
                    if (!vec) {
                        throw std::invalid_argument(
                            "Matrix.set_row(): null vector pointer" );
                    }
                    return set_row( row, *vec );
                }

                /**
                 * @brief Copy row @p matrow of @p mat into row @p row of this matrix.
                 * @param row Destination row index.
                 * @param mat Source matrix.
                 * @param matrow Source row index.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument if @p mat is empty.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, const Matrix<ELEMENTTYPE>& mat,
                    size_t matrow ) {
                    auto r = mat.get_row( matrow );
                    if (!r) {
                        throw std::invalid_argument(
                            "Matrix.set_row(): source matrix is empty" );
                    }
                    return set_row( row, r->as_std() );
                }

                /**
                 * @brief Copy row @p matrow of `@p *mat` into row @p row of this matrix.
                 * @param row Destination row index.
                 * @param mat Non-null pointer to source matrix.
                 * @param matrow Source row index.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument if @p mat is null.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row,
                    const std::unique_ptr<Matrix<ELEMENTTYPE>>& mat,
                    size_t matrow ) {
                    if (!mat) {
                        throw std::invalid_argument(
                            "Matrix.set_row(): null matrix pointer" );
                    }
                    return set_row( row, *mat, matrow );
                }

                /**
                 * @brief Copy a single-row matrix into row @p row.
                 * @param row Destination row index.
                 * @param mat Source row matrix (`rows() == 1`).
                 * @return Reference to `*this`.
                 * @throws std::logic_error if @p mat is not a row matrix.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row, const Matrix<ELEMENTTYPE>& mat ) {
                    if (!mat.is_row_matrix()) {
                        throw std::logic_error( "Matrix is not a row matrix" );
                    }
                    return set_row( row, mat, 0 );
                }

                /**
                 * @brief Copy a single-row matrix pointer into row @p row.
                 * @param row Destination row index.
                 * @param mat Non-null pointer to a row matrix.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument if @p mat is null.
                 */
                virtual Matrix<ELEMENTTYPE>& set_row(
                    size_t row,
                    const std::unique_ptr<Matrix<ELEMENTTYPE>>& mat ) {
                    if (!mat) {
                        throw std::invalid_argument(
                            "Matrix.set_row(): null matrix pointer" );
                    }
                    return set_row( row, *mat, 0 );
                }

                /**
                 * @brief Subtract another matrix element-wise in place.
                 * @param other Matrix of identical dimensions.
                 * @return Reference to `*this`.
                 * @throws std::logic_error if either matrix is uninitialized.
                 * @throws std::invalid_argument if dimensions differ.
                 */
                virtual Matrix<ELEMENTTYPE>& subtract(
                    const Matrix<ELEMENTTYPE>& other ) {
                    this->check();
                    other.check();
                    check_same_size( other );
                    *_ptr -= *( other._ptr );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Subtract a scalar value from stored entries in place.
                 * @param other Scalar value to subtract.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& subtract( ELEMENTTYPE other ) {
                    check();
                    *_ptr -= other;
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Swap columns @p ind1 and @p ind2 in place.
                 * @param ind1 First column index.
                 * @param ind2 Second column index.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& swap_columns( size_t ind1,
                                                           size_t ind2 ) {
                    check();
                    _ptr->swap_columns( ind1, ind2 );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Swap rows @p ind1 and @p ind2 in place.
                 * @param ind1 First row index.
                 * @param ind2 Second row index.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& swap_rows( size_t ind1,
                                                        size_t ind2 ) {
                    check();
                    _ptr->swap_rows( ind1, ind2 );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Transpose this matrix in place.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& transpose() {
                    check();
                    _ptr->transpose();
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Return the number of non-zero superdiagonals.
                 * @return Upper bandwidth, or 0 if uninitialized.
                 */
                virtual size_t upper_bandwidth() const {
                    return ( _ptr ? _ptr->upper_bandwidth() : 0 );
                }

                /**
                 * @brief Zero entry `(row, col)`.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& zero( size_t row, size_t col ) {
                    check();
                    _ptr->zero( row, col );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Zero all entries while keeping current dimensions.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& zero() {
                    check();
                    _ptr->zero();
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief In-place matrix addition operator.
                 * @param other Right-hand matrix operand.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& operator+=(
                    const Matrix<ELEMENTTYPE>& other ) {
                    return this->add( other );
                }

                /**
                 * @brief In-place scalar addition operator.
                 * @param other Scalar operand.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& operator+=(
                    const ELEMENTTYPE& other ) {
                    return this->add( other );
                }

                /**
                 * @brief In-place matrix subtraction operator.
                 * @param other Right-hand matrix operand.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& operator-=(
                    const Matrix<ELEMENTTYPE>& other ) {
                    return this->subtract( other );
                }

                /**
                 * @brief In-place scalar subtraction operator.
                 * @param other Scalar operand.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& operator-=(
                    const ELEMENTTYPE& other ) {
                    return this->add( -other );
                }

                /**
                 * @brief In-place matrix multiplication operator.
                 * @param other Right-hand matrix operand.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& operator*=(
                    const Matrix<ELEMENTTYPE>& other ) {
                    return this->multiply( other );
                }

                /**
                 * @brief In-place scalar multiplication operator.
                 * @param other Scalar factor.
                 * @return Reference to `*this`.
                 */
                virtual Matrix<ELEMENTTYPE>& operator*=(
                    const ELEMENTTYPE& other ) {
                    return this->scale( other );
                }

                /**
                 * @brief Unary negation operator returning `-1 * (*this)`.
                 * @return Negated copy of this matrix.
                 */
                Matrix<ELEMENTTYPE> operator-() const {
                    Matrix<ELEMENTTYPE> m = *this;
                    m.scale( -NCPA::math::one<ELEMENTTYPE>() );
                    return m;
                }

                /**
                 * @brief Stream insertion operator formatting the matrix in bracket notation.
                 * @param os Output stream.
                 * @param mat Matrix to write.
                 * @return Reference to @p os.
                 */
                friend std::ostream& operator<<(
                    std::ostream& os, const Matrix<ELEMENTTYPE>& mat ) {
                    if (mat.rows() == 0) {
                        os << "[ ]";
                        return os;
                    }
                    os << "[";
                    for (size_t r = 0; r < mat.rows(); ++r) {
                        if (r > 0) {
                            os << " ";
                        }
                        os << " [ ";
                        for (size_t c = 0; c < mat.columns(); ++c) {
                            if (c > 0) {
                                os << ", ";
                            }
                            os << mat.get( r, c );
                        }
                        if (r != mat.rows() - 1) {
                            os << " ] ;" << std::endl;
                        } else {
                            os << " ] ]";
                        }
                    }
                    return os;
                }

                /**
                 * @brief Write row count followed by `(row, col, value)` triples for non-zero entries.
                 * @param os Target output stream.
                 * @param sep Field separator string (defaults to `" "`).
                 */
                void print_nonzero( std::ostream& os,
                                    const std::string& sep = " " ) const {
                    os << this->rows() << std::endl;
                    for (size_t r = 0; r < this->rows(); ++r) {
                        auto rowvec = this->get_row( r );
                        if (!rowvec) {
                            continue;
                        }
                        auto nzinds = rowvec->internal()->nonzero_indices();
                        for (size_t c : nzinds) {
                            const ELEMENTTYPE element = this->get( r, c );
                            if constexpr (NCPA::types::is_complex<
                                              ELEMENTTYPE>::value) {
                                os << r << sep << c << sep << element.real()
                                   << sep << element.imag() << std::endl;
                            } else {
                                os << r << sep << c << sep << element
                                   << std::endl;
                            }
                        }
                    }
                }

                /**
                 * @brief Equality comparison operator delegating to `equals()`.
                 * @param a Left-hand matrix.
                 * @param b Right-hand matrix.
                 * @return `true` if approximately equal.
                 */
                friend bool operator==( const Matrix<ELEMENTTYPE>& a,
                                        const Matrix<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                /**
                 * @brief Inequality comparison operator.
                 * @param a Left-hand matrix.
                 * @param b Right-hand matrix.
                 * @return `true` if not approximately equal.
                 */
                friend bool operator!=( const Matrix<ELEMENTTYPE>& a,
                                        const Matrix<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                /**
                 * @brief Binary matrix addition operator.
                 * @param c1 Left-hand matrix.
                 * @param c2 Right-hand matrix.
                 * @return Sum matrix.
                 */
                friend Matrix<ELEMENTTYPE> operator+(
                    const Matrix<ELEMENTTYPE>& c1,
                    const Matrix<ELEMENTTYPE>& c2 ) {
                    Matrix<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                /**
                 * @brief Matrix-plus-scalar addition operator.
                 * @param c1 Matrix operand.
                 * @param c2 Scalar operand.
                 * @return Sum matrix.
                 */
                friend Matrix<ELEMENTTYPE> operator+(
                    const Matrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Matrix<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                /**
                 * @brief Scalar-plus-matrix addition operator.
                 * @param c1 Scalar operand.
                 * @param c2 Matrix operand.
                 * @return Sum matrix.
                 */
                friend Matrix<ELEMENTTYPE> operator+(
                    ELEMENTTYPE c1, const Matrix<ELEMENTTYPE>& c2 ) {
                    Matrix<ELEMENTTYPE> out( c2 );
                    out += c1;
                    return out;
                }

                /**
                 * @brief Binary matrix subtraction operator.
                 * @param c1 Left-hand matrix.
                 * @param c2 Right-hand matrix.
                 * @return Difference matrix.
                 */
                friend Matrix<ELEMENTTYPE> operator-(
                    const Matrix<ELEMENTTYPE>& c1,
                    const Matrix<ELEMENTTYPE>& c2 ) {
                    Matrix<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                /**
                 * @brief Matrix-minus-scalar subtraction operator.
                 * @param c1 Matrix operand.
                 * @param c2 Scalar operand.
                 * @return Difference matrix.
                 */
                friend Matrix<ELEMENTTYPE> operator-(
                    const Matrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Matrix<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                /**
                 * @brief Binary matrix multiplication operator.
                 * @param c1 Left-hand matrix.
                 * @param c2 Right-hand matrix.
                 * @return Product matrix.
                 * @throws std::invalid_argument if `c1.columns() != c2.rows()`.
                 */
                friend Matrix<ELEMENTTYPE> operator*(
                    const Matrix<ELEMENTTYPE>& c1,
                    const Matrix<ELEMENTTYPE>& c2 ) {
                    c1.check();
                    c2.check();
                    if (c1.columns() != c2.rows()) {
                        throw std::invalid_argument(
                            "Matrix size mismatch: cannot multiply" );
                    }
                    return Matrix<ELEMENTTYPE>(
                        c1._ptr->multiply( *( c2._ptr ) ) );
                }

                /**
                 * @brief Matrix-times-scalar multiplication operator.
                 * @param c1 Matrix operand.
                 * @param c2 Scalar factor.
                 * @return Scaled matrix.
                 */
                friend Matrix<ELEMENTTYPE> operator*(
                    const Matrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Matrix<ELEMENTTYPE> out( c1 );
                    out *= c2;
                    return out;
                }

                /**
                 * @brief Scalar-times-matrix multiplication operator.
                 * @param c1 Scalar factor.
                 * @param c2 Matrix operand.
                 * @return Scaled matrix.
                 */
                friend Matrix<ELEMENTTYPE> operator*(
                    ELEMENTTYPE c1, const Matrix<ELEMENTTYPE>& c2 ) {
                    Matrix<ELEMENTTYPE> out( c2 );
                    out *= c1;
                    return out;
                }

                /**
                 * @brief Left vector-matrix multiplication operator `vec^T * mat`.
                 * @param vec Left-hand vector.
                 * @param mat Right-hand matrix.
                 * @return Resulting vector.
                 */
                friend Vector<ELEMENTTYPE> operator*(
                    const Vector<ELEMENTTYPE>& vec,
                    const Matrix<ELEMENTTYPE>& mat ) {
                    return mat.left_multiply( vec );
                }

                /**
                 * @brief Right matrix-vector multiplication operator `mat * vec`.
                 * @param mat Left-hand matrix.
                 * @param vec Right-hand vector.
                 * @return Resulting vector.
                 */
                friend Vector<ELEMENTTYPE> operator*(
                    const Matrix<ELEMENTTYPE>& mat,
                    const Vector<ELEMENTTYPE>& vec ) {
                    return mat.right_multiply( vec );
                }

                /**
                 * @brief Verify that this wrapper holds a non-null backend pointer.
                 * @throws std::logic_error if the internal pointer is null.
                 */
                virtual void check() const { this->_check_pointer(); }

                /**
                 * @brief Verify that @p other has the same dimensions as this matrix.
                 * @param other Matrix to compare dimensions against.
                 * @throws std::invalid_argument if row or column counts differ.
                 */
                virtual void check_same_size(
                    const Matrix<ELEMENTTYPE>& other ) const {
                    if (rows() != other.rows()
                        || columns() != other.columns()) {
                        throw std::invalid_argument(
                            "Matrices are not the same size!" );
                    }
                }

                /**
                 * @brief Return a non-owning const pointer to the underlying `abstract_matrix`.
                 * @return Pointer to the wrapped matrix, or `nullptr` if uninitialized.
                 */
                const abstract_matrix<ELEMENTTYPE> *internal() const {
                    return _ptr.get();
                }

            protected:
                std::unique_ptr<abstract_matrix<ELEMENTTYPE>> _ptr;
                const ELEMENTTYPE _zero = NCPA::math::zero<ELEMENTTYPE>();
                std::unique_ptr<LUDecomposition<ELEMENTTYPE>> _lu;

                void _clear_cache() { _lu.reset(); }

                virtual void _check_pointer() const {
                    if (!_ptr) {
                        throw std::logic_error(
                            "Matrix: Internal pointer has not been set!" );
                    }
                }
        };
    }  // namespace linear
}  // namespace NCPA

// Include block_matrix after Matrix is completely defined so that
// Matrix<T>::block(...) and Matrix<T>::from_type(matrix_t::BLOCK, ...) are
// immediately instantiable even when Matrix.hpp is included standalone.
#include "NCPA/linearalgebra/block_matrix.hpp"

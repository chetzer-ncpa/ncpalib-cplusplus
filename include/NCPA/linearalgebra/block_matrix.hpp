/**
 * @file NCPA/linearalgebra/block_matrix.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Concrete `abstract_matrix` backend storing a uniform grid of `Matrix<ELEMENTTYPE>` sub-blocks.
 *
 * Implements `NCPA::linear::block_matrix<ELEMENTTYPE>`, which represents a
 * partitioned matrix composed of `block_rows() x block_columns()` uniform
 * sub-blocks of size `rows_per_block() x columns_per_block()`, each stored
 * using a configurable `matrix_t` representation (`DENSE`, `BAND_DIAGONAL`,
 * `SYMMETRIC`, or nested `BLOCK`).
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * block_matrix<double> bm( 2, 2, 3, 3, matrix_t::DENSE );
 * bm.identity();
 * Matrix<double>& b00 = bm.get_block( 0, 0 );
 * Matrix<double> flat = bm.flatten();
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/linearalgebra/abstract_matrix.hpp"
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/dense_matrix.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
#include "NCPA/linearalgebra/functions.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/sparse_vector.hpp"
#include "NCPA/linearalgebra/symmetric_matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief Concrete `abstract_matrix` implementation representing a
         *        uniform grid of `Matrix<ELEMENTTYPE>` sub-blocks.
         *
         * Supports block-aware operations (block access/mutation, flattening,
         * block-diagonal and block-tridiagonal predicates, block matrix
         * multiplication) as well as the full `abstract_matrix<ELEMENTTYPE>`
         * scalar interface.
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the matrix entries.
         */
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class block_matrix<ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public abstract_matrix<ELEMENTTYPE> {
            public:
                using abstract_matrix<ELEMENTTYPE>::set_row;
                using abstract_matrix<ELEMENTTYPE>::set_column;
                using abstract_matrix<ELEMENTTYPE>::set_diagonal;
                using abstract_matrix<ELEMENTTYPE>::identity;

                /**
                 * @brief Constructs an uninitialized `block_matrix` with block
                 *        type `matrix_t::INVALID`.
                 */
                block_matrix() :
                    block_matrix<ELEMENTTYPE>( matrix_t::INVALID ) {}

                /**
                 * @brief Constructs an empty `block_matrix` configured for a
                 *        given sub-block storage type.
                 * @param mattype Storage type for each sub-block.
                 */
                explicit block_matrix( matrix_t mattype ) :
                    _rows_of_blocks { 0 },
                    _cols_of_blocks { 0 },
                    _rows_per_block { 0 },
                    _cols_per_block { 0 },
                    _blocktype { mattype } {}

                /**
                 * @brief Constructs a sized `block_matrix` with uniform
                 *        sub-block dimensions.
                 * @param rows_of_blocks Number of block rows.
                 * @param cols_of_blocks Number of block columns.
                 * @param rows_per_block Scalar rows per block.
                 * @param cols_per_block Scalar columns per block.
                 * @param mattype        Storage type for each sub-block
                 *                       (default `matrix_t::DENSE`).
                 */
                block_matrix( size_t rows_of_blocks, size_t cols_of_blocks,
                              size_t rows_per_block, size_t cols_per_block,
                              matrix_t mattype = matrix_t::DENSE ) :
                    block_matrix<ELEMENTTYPE>( mattype ) {
                    this->resize( rows_of_blocks, cols_of_blocks,
                                  rows_per_block, cols_per_block );
                }

                /**
                 * @brief Copy constructor.
                 * @param other Block matrix to copy.
                 */
                block_matrix( const block_matrix<ELEMENTTYPE>& other ) :
                    abstract_matrix<ELEMENTTYPE>( other ),
                    _rows_of_blocks { other._rows_of_blocks },
                    _cols_of_blocks { other._cols_of_blocks },
                    _rows_per_block { other._rows_per_block },
                    _cols_per_block { other._cols_per_block },
                    _blocktype { other._blocktype },
                    _elements { other._elements } {}

                /**
                 * @brief Move constructor.
                 * @param source Block matrix to move from.
                 */
                block_matrix( block_matrix<ELEMENTTYPE>&& source ) noexcept :
                    block_matrix<ELEMENTTYPE>() {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~block_matrix() = default;

                /**
                 * @brief Exchanges the contents of two `block_matrix` objects.
                 * @param a First block matrix.
                 * @param b Second block matrix.
                 */
                friend void swap( block_matrix<ELEMENTTYPE>& a,
                                  block_matrix<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<abstract_matrix<ELEMENTTYPE>&>( a ),
                          static_cast<abstract_matrix<ELEMENTTYPE>&>( b ) );
                    swap( a._rows_of_blocks, b._rows_of_blocks );
                    swap( a._cols_of_blocks, b._cols_of_blocks );
                    swap( a._rows_per_block, b._rows_per_block );
                    swap( a._cols_per_block, b._cols_per_block );
                    swap( a._blocktype, b._blocktype );
                    swap( a._elements, b._elements );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Block matrix to assign from.
                 * @return Reference to `*this`.
                 */
                block_matrix<ELEMENTTYPE>& operator=(
                    block_matrix<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Checks whether a valid sub-block storage type has
                 *        been configured.
                 * @return `true` if `block_type() != matrix_t::INVALID`.
                 */
                virtual bool is_initialized() const {
                    return _blocktype != matrix_t::INVALID;
                }

                /**
                 * @brief Returns the configured sub-block storage type.
                 * @return Sub-block `matrix_t` tag.
                 */
                virtual matrix_t block_type() const { return _blocktype; }

                /**
                 * @brief Changes the sub-block storage type, converting all
                 *        existing non-zero sub-blocks in place.
                 *
                 * Setting `newtype` to `matrix_t::INVALID` clears all blocks
                 * and resets all dimensions to zero.
                 *
                 * @param newtype Target sub-block storage type.
                 * @return Reference to `*this`.
                 */
                virtual block_matrix<ELEMENTTYPE>& block_type(
                    matrix_t newtype ) {
                    if (newtype != _blocktype) {
                        _blocktype = newtype;
                        if (newtype == matrix_t::INVALID) {
                            _elements.clear();
                            _rows_of_blocks = 0;
                            _cols_of_blocks = 0;
                            _rows_per_block = 0;
                            _cols_per_block = 0;
                            return *this;
                        }
                        std::vector<Matrix<ELEMENTTYPE>> newelements;
                        newelements.reserve( _elements.size() );
                        for (const auto& blk : _elements) {
                            Matrix<ELEMENTTYPE> m = _make_block( _blocktype );
                            m.resize( _rows_per_block, _cols_per_block );
                            if (!blk.is_zero()) {
                                m.copy( blk );
                            }
                            newelements.push_back( std::move( m ) );
                        }
                        _elements.swap( newelements );
                    }
                    return *this;
                }

                /**
                 * @brief Returns the number of block rows.
                 * @return Number of block rows.
                 */
                virtual size_t block_rows() const { return _rows_of_blocks; }

                /**
                 * @brief Returns the number of block columns.
                 * @return Number of block columns.
                 */
                virtual size_t block_columns() const {
                    return _cols_of_blocks;
                }

                /**
                 * @brief Returns the number of scalar rows per sub-block.
                 * @return Scalar rows per block.
                 */
                virtual size_t rows_per_block() const {
                    return _rows_per_block;
                }

                /**
                 * @brief Returns the number of scalar columns per sub-block.
                 * @return Scalar columns per block.
                 */
                virtual size_t columns_per_block() const {
                    return _cols_per_block;
                }

                /**
                 * @brief Returns the total number of scalar rows
                 *        (`block_rows() * rows_per_block()`).
                 * @return Total row count.
                 */
                virtual size_t rows() const override {
                    return _rows_of_blocks * _rows_per_block;
                }

                /**
                 * @brief Returns the total number of scalar columns
                 *        (`block_columns() * columns_per_block()`).
                 * @return Total column count.
                 */
                virtual size_t columns() const override {
                    return _cols_of_blocks * _cols_per_block;
                }

                /**
                 * @brief Returns a mutable reference to the sub-block at
                 *        `(brow, bcol)`.
                 * @param brow Zero-based block row index.
                 * @param bcol Zero-based block column index.
                 * @return Mutable reference to the sub-block `Matrix`.
                 * @throws std::out_of_range If `(brow, bcol)` is out of
                 *                           bounds.
                 */
                virtual Matrix<ELEMENTTYPE>& get_block( size_t brow,
                                                        size_t bcol ) {
                    _check_block_bounds( brow, bcol );
                    return _elements[ _blockcoord2blockindex( brow, bcol ) ];
                }

                /**
                 * @brief Returns a const reference to the sub-block at
                 *        `(brow, bcol)`.
                 * @param brow Zero-based block row index.
                 * @param bcol Zero-based block column index.
                 * @return Const reference to the sub-block `Matrix`.
                 * @throws std::out_of_range If `(brow, bcol)` is out of
                 *                           bounds.
                 */
                virtual const Matrix<ELEMENTTYPE>& get_block(
                    size_t brow, size_t bcol ) const {
                    _check_block_bounds( brow, bcol );
                    return _elements[ _blockcoord2blockindex( brow, bcol ) ];
                }

                /**
                 * @brief Replaces the sub-block at `(block_r, block_c)` with
                 *        `m`.
                 * @param block_r Zero-based block row index.
                 * @param block_c Zero-based block column index.
                 * @param m       Matrix whose dimensions match
                 *                `rows_per_block() x columns_per_block()`.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::out_of_range     If block indices are out of
                 *                               bounds.
                 * @throws std::invalid_argument If `m` dimensions do not match
                 *                               the sub-block dimensions.
                 */
                virtual block_matrix<ELEMENTTYPE>& set_block(
                    size_t block_r, size_t block_c,
                    const Matrix<ELEMENTTYPE>& m ) {
                    _check_initialized();
                    _check_block_bounds( block_r, block_c );
                    if (m.rows() != _rows_per_block
                        || m.columns() != _cols_per_block) {
                        std::ostringstream oss;
                        oss << "Matrix size " << m.rows() << " x "
                            << m.columns() << " does not match block size "
                            << _rows_per_block << " x " << _cols_per_block;
                        throw std::invalid_argument( oss.str() );
                    }
                    _elements[ _blockcoord2blockindex( block_r, block_c ) ] = m;
                    return *this;
                }

                /**
                 * @brief Checks whether `other` has the exact same block-grid
                 *        and sub-block dimensions as `*this`.
                 * @param other Block matrix to compare layout with.
                 * @return `true` if all four layout dimensions match.
                 */
                virtual bool same_layout(
                    const block_matrix<ELEMENTTYPE>& other ) const {
                    return ( _rows_of_blocks == other._rows_of_blocks
                             && _cols_of_blocks == other._cols_of_blocks
                             && _rows_per_block == other._rows_per_block
                             && _cols_per_block == other._cols_per_block );
                }

                /**
                 * @brief Adds `modifier * babs` to `*this` in place.
                 * @param babs     Matrix of matching total dimensions to add.
                 * @param modifier Scalar multiplier applied to `babs` (default
                 *                 1).
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If matrix dimensions do not
                 *                               match.
                 */
                virtual block_matrix<ELEMENTTYPE>& add(
                    const abstract_matrix<ELEMENTTYPE>& babs,
                    ELEMENTTYPE modifier = NCPA::math::one<ELEMENTTYPE>() )
                    override {
                    _check_initialized();
                    this->check_size( babs );
                    if (const auto *b
                        = dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                            &babs )) {
                        if (this->same_layout( *b )) {
                            for (size_t i = 0; i < _elements.size(); ++i) {
                                if (!b->_elements[ i ].is_zero()) {
                                    if (modifier
                                        == NCPA::math::one<ELEMENTTYPE>()) {
                                        _elements[ i ] += b->_elements[ i ];
                                    } else if (modifier
                                               == -NCPA::math::one<
                                                   ELEMENTTYPE>()) {
                                        _elements[ i ] -= b->_elements[ i ];
                                    } else {
                                        _elements[ i ]
                                            += b->_elements[ i ] * modifier;
                                    }
                                }
                            }
                            return *this;
                        }
                    }
                    for (size_t r = 0; r < this->rows(); ++r) {
                        for (size_t c = 0; c < this->columns(); ++c) {
                            const ELEMENTTYPE bval = babs.get( r, c );
                            if (!NCPA::constants::is_zero( bval )) {
                                this->set( r, c,
                                           this->get( r, c )
                                               + bval * modifier );
                            }
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Adds scalar `val` to every element of every sub-block
                 *        in place.
                 * @param val Scalar value to add.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual block_matrix<ELEMENTTYPE>& add(
                    ELEMENTTYPE val ) override {
                    _check_initialized();
                    if (!NCPA::constants::is_zero( val )) {
                        for (auto& blk : _elements) {
                            blk.add( val );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Exports the matrix contents into a 2D C array,
                 *        allocating it if `vals` is `nullptr`.
                 * @param nrows On input, expected row count (or 0 to infer);
                 *              on output, actual row count.
                 * @param ncols On input, expected column count (or 0 to
                 *              infer); on output, actual column count.
                 * @param vals  Reference to a 2D array pointer (allocated if
                 *              `nullptr`).
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If a non-zero requested size
                 *                               does not match the matrix
                 *                               dimensions.
                 */
                virtual block_matrix<ELEMENTTYPE>& as_array(
                    size_t& nrows, size_t& ncols,
                    ELEMENTTYPE **& vals ) override {
                    if (vals == nullptr) {
                        nrows = this->rows();
                        ncols = this->columns();
                        if (nrows == 0 || ncols == 0) {
                            vals = nullptr;
                            return *this;
                        }
                        vals
                            = NCPA::arrays::zeros<ELEMENTTYPE>( nrows, ncols );
                    } else {
                        if (nrows == 0) {
                            nrows = this->rows();
                        } else if (nrows != this->rows()) {
                            throw std::invalid_argument(
                                "Wrong number of rows requested" );
                        }
                        if (ncols == 0) {
                            ncols = this->columns();
                        } else if (ncols != this->columns()) {
                            throw std::invalid_argument(
                                "Wrong number of columns requested" );
                        }
                        NCPA::arrays::fill( vals, nrows, ncols, _zero );
                    }
                    for (size_t r = 0; r < nrows; ++r) {
                        for (size_t c = 0; c < ncols; ++c) {
                            vals[ r ][ c ] = this->get( r, c );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Computes the total scalar bandwidth
                 *        (`lower_bandwidth() + upper_bandwidth() + 1`, or 0 if
                 *        empty/zero).
                 * @return Total matrix bandwidth.
                 */
                virtual size_t bandwidth() const override {
                    if (this->is_empty() || this->is_zero()) {
                        return 0;
                    }
                    return this->lower_bandwidth() + this->upper_bandwidth()
                         + 1;
                }

                /**
                 * @brief Builds a compatible `abstract_vector<ELEMENTTYPE>`
                 *        (sparse for band/symmetric sub-blocks, dense
                 *        otherwise).
                 * @param n Vector length (default 0).
                 * @return Unique pointer to a newly constructed vector.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    build_vector( size_t n = 0 ) const override {
                    if (_blocktype == matrix_t::BAND_DIAGONAL
                        || _blocktype == matrix_t::SYMMETRIC) {
                        return std::make_unique<sparse_vector<ELEMENTTYPE>>(
                            n );
                    }
                    return std::make_unique<dense_vector<ELEMENTTYPE>>( n );
                }

                /**
                 * @brief Zeros out entries whose magnitude is within `tol` in
                 *        every sub-block.
                 * @param tol Cleanup magnitude threshold.
                 * @return Reference to `*this`.
                 */
                virtual block_matrix<ELEMENTTYPE>& clean(
                    ELEMENTTYPE tol ) override {
                    for (auto& blk : _elements) {
                        blk.clean( tol );
                    }
                    return *this;
                }

                /**
                 * @brief Removes all sub-blocks and resets all dimensions to
                 *        zero while preserving `block_type()`.
                 * @return Reference to `*this`.
                 */
                virtual block_matrix<ELEMENTTYPE>& clear() override {
                    _elements.clear();
                    _rows_of_blocks = 0;
                    _cols_of_blocks = 0;
                    _rows_per_block = 0;
                    _cols_per_block = 0;
                    return *this;
                }

                /**
                 * @brief Creates a heap-allocated deep copy of this
                 *        `block_matrix`.
                 * @return Unique pointer to the cloned matrix.
                 */
                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> clone()
                    const override {
                    return std::make_unique<block_matrix<ELEMENTTYPE>>( *this );
                }

                /**
                 * @brief Replaces every entry with its complex conjugate in
                 *        place.
                 * @return Reference to `*this`.
                 */
                virtual block_matrix<ELEMENTTYPE>& conjugate() override {
                    for (auto& blk : _elements) {
                        blk.conjugate();
                    }
                    return *this;
                }

                /**
                 * @brief Copies values from another matrix into `*this`.
                 *
                 * If `other` is a `block_matrix`, copies its layout, block
                 * type, and blocks directly. Otherwise copies element-by-element
                 * into the existing block layout.
                 *
                 * @param other Source matrix to copy from.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If `other` is not a `block_matrix`
                 *                          and `*this` is uninitialized or
                 *                          dimensions do not agree.
                 */
                virtual block_matrix<ELEMENTTYPE>& copy(
                    const abstract_matrix<ELEMENTTYPE>& other ) override {
                    if (const auto *bptr
                        = dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                            &other )) {
                        _blocktype      = bptr->_blocktype;
                        _rows_of_blocks = bptr->_rows_of_blocks;
                        _cols_of_blocks = bptr->_cols_of_blocks;
                        _rows_per_block = bptr->_rows_per_block;
                        _cols_per_block = bptr->_cols_per_block;
                        _elements       = bptr->_elements;
                        return *this;
                    }
                    _check_initialized();
                    if (this->rows() != other.rows()
                        || this->columns() != other.columns()) {
                        throw std::logic_error(
                            "Cannot copy a non-block matrix into a "
                            "block_matrix if dimensions do not agree" );
                    }
                    this->zero();
                    for (size_t r = 0; r < other.rows(); ++r) {
                        auto rowvec = other.get_row( r );
                        auto nzinds = rowvec->nonzero_indices();
                        for (size_t c : nzinds) {
                            this->set( r, c, rowvec->get( c ) );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Returns the sorted list of global diagonal offsets
                 *        containing non-zero entries.
                 * @return Sorted, deduplicated vector of diagonal offsets
                 *         (negative below main diagonal, positive above).
                 */
                virtual std::vector<int> diagonals() const override {
                    std::vector<int> diags;
                    if (this->is_empty() || this->is_zero()) {
                        return diags;
                    }
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                            const auto& blk = get_block( br, bc );
                            if (blk.is_zero()) {
                                continue;
                            }
                            const std::ptrdiff_t base_offset
                                = static_cast<std::ptrdiff_t>(
                                      bc * _cols_per_block )
                                - static_cast<std::ptrdiff_t>(
                                      br * _rows_per_block );
                            for (int d : blk.diagonals()) {
                                diags.push_back(
                                    static_cast<int>( base_offset + d ) );
                            }
                        }
                    }
                    std::sort( diags.begin(), diags.end() );
                    diags.erase( std::unique( diags.begin(), diags.end() ),
                                 diags.end() );
                    return diags;
                }

                /**
                 * @brief Tests value equality with another matrix.
                 * @param other Matrix to compare against.
                 * @return `true` if dimensions and entries are equal.
                 */
                virtual bool equals( const abstract_matrix<ELEMENTTYPE>&
                                         other ) const override {
                    if (const auto *b
                        = dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                            &other )) {
                        if (this->is_initialized() != b->is_initialized()) {
                            return false;
                        }
                        if (!this->is_initialized() && !b->is_initialized()) {
                            return true;
                        }
                        if (this->rows() != b->rows()
                            || this->columns() != b->columns()) {
                            return false;
                        }
                        if (this->same_layout( *b )) {
                            for (size_t i = 0; i < _elements.size(); ++i) {
                                if (_elements[ i ] != b->_elements[ i ]) {
                                    return false;
                                }
                            }
                            return true;
                        }
                    }
                    return abstract_matrix<ELEMENTTYPE>::equals( other );
                }

                /**
                 * @brief Creates an empty `block_matrix` with the same
                 *        `block_type()` as `*this`.
                 * @return Unique pointer to an empty `block_matrix`.
                 */
                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>>
                    fresh_clone() const override {
                    return std::make_unique<block_matrix<ELEMENTTYPE>>(
                        _blocktype );
                }

                /**
                 * @brief Flattens the block grid into a single non-block
                 *        `Matrix<ELEMENTTYPE>` of storage type `block_type()`.
                 * @return Flattened `Matrix<ELEMENTTYPE>`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE> flatten() const {
                    _check_initialized();
                    Matrix<ELEMENTTYPE> m = _make_block( _blocktype );
                    m.resize( this->rows(), this->columns() );
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                            const auto& blk = get_block( br, bc );
                            if (blk.is_zero()) {
                                continue;
                            }
                            const size_t r0 = br * _rows_per_block;
                            const size_t c0 = bc * _cols_per_block;
                            for (size_t r = 0; r < _rows_per_block; ++r) {
                                auto rv = blk.get_row( r );
                                for (size_t c : rv->nonzero_indices()) {
                                    m.set( r0 + r, c0 + c, rv->get( c ) );
                                }
                            }
                        }
                    }
                    return m;
                }

                /**
                 * @brief Returns a const reference to the scalar element at
                 *        global coordinates `(row, col)`.
                 * @param row Zero-based global row index.
                 * @param col Zero-based global column index.
                 * @return Const reference to the element value.
                 * @throws std::out_of_range If `(row, col)` is out of bounds.
                 */
                virtual const ELEMENTTYPE& get( size_t row,
                                                size_t col ) const override {
                    this->check_size( row, col );
                    return _elements[ _coord2blockindex( row, col ) ].get(
                        _r2rowinblock( row ), _c2colinblock( col ) );
                }

                /**
                 * @brief Extracts global column `col` as a vector.
                 * @param col Zero-based global column index.
                 * @return Unique pointer to a vector containing column `col`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If `col >= columns()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_column( size_t col ) const override {
                    _check_initialized();
                    if (col >= this->columns()) {
                        std::ostringstream oss;
                        oss << "Requested column index " << col
                            << " invalid for matrix with " << this->columns()
                            << " columns.";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto c_vec      = this->build_vector( this->rows() );
                    const size_t bc = _c2blockcol( col );
                    const size_t ic = _c2colinblock( col );
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        const auto& blk = get_block( br, bc );
                        if (blk.is_zero()) {
                            continue;
                        }
                        auto rc = blk.get_column( ic );
                        for (size_t r : rc->nonzero_indices()) {
                            c_vec->set( br * _rows_per_block + r, rc->get( r ) );
                        }
                    }
                    return c_vec;
                }

                /**
                 * @brief Extracts the global diagonal at `offset` (0 = main,
                 *        positive = superdiagonal, negative = subdiagonal).
                 * @param offset Diagonal offset (default 0).
                 * @return Unique pointer to a dense vector containing the
                 *         diagonal entries.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If `offset` is invalid for the
                 *                               matrix dimensions.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_diagonal( int offset = 0 ) const override {
                    _check_initialized();
                    const size_t ndiag = this->diagonal_size( offset );
                    if (ndiag == 0) {
                        std::ostringstream oss;
                        oss << "Requested diagonal " << offset
                            << " invalid for " << this->rows() << " x "
                            << this->columns() << " matrix";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto diag = std::make_unique<dense_vector<ELEMENTTYPE>>(
                        ndiag );
                    const matrix_coordinate_t start
                        = matrix_diagonal_start( offset );
                    for (size_t i = 0; i < ndiag; ++i) {
                        diag->set( i,
                                   this->get( start.row + i,
                                              start.column + i ) );
                    }
                    return diag;
                }

                /**
                 * @brief Extracts global row `row` as a vector.
                 * @param row Zero-based global row index.
                 * @return Unique pointer to a vector containing row `row`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If `row >= rows()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>> get_row(
                    size_t row ) const override {
                    _check_initialized();
                    if (row >= this->rows()) {
                        std::ostringstream oss;
                        oss << "Requested row index " << row
                            << " invalid for matrix with " << this->rows()
                            << " rows.";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto r_vec      = this->build_vector( this->columns() );
                    const size_t br = _r2blockrow( row );
                    const size_t ir = _r2rowinblock( row );
                    for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                        const auto& blk = get_block( br, bc );
                        if (blk.is_zero()) {
                            continue;
                        }
                        auto cr = blk.get_row( ir );
                        for (size_t c : cr->nonzero_indices()) {
                            r_vec->set( bc * _cols_per_block + c, cr->get( c ) );
                        }
                    }
                    return r_vec;
                }

                /**
                 * @brief Returns a human-readable identifier for this matrix
                 *        backend.
                 * @return `"NCPA block matrix"`.
                 */
                virtual std::string id() const override {
                    return "NCPA block matrix";
                }

                /**
                 * @brief Sets this square block matrix to the identity matrix
                 *        in place.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If the matrix is not square.
                 */
                virtual block_matrix<ELEMENTTYPE>& identity() override {
                    _check_initialized();
                    if (!this->is_square()) {
                        throw std::invalid_argument(
                            "Cannot turn a non-square matrix into an identity "
                            "matrix" );
                    }
                    if (_rows_of_blocks == _cols_of_blocks
                        && _rows_per_block == _cols_per_block) {
                        for (size_t i = 0; i < _rows_of_blocks; ++i) {
                            for (size_t j = 0; j < _cols_of_blocks; ++j) {
                                if (i == j) {
                                    get_block( i, j ).identity();
                                } else {
                                    get_block( i, j ).zero();
                                }
                            }
                        }
                    } else {
                        this->zero();
                        const ELEMENTTYPE one = NCPA::math::one<ELEMENTTYPE>();
                        for (size_t i = 0; i < this->rows(); ++i) {
                            this->set( i, i, one );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Resizes to `nrows x ncols` (keeping existing block
                 *        dimensions) and sets to the identity matrix.
                 * @param nrows Total number of rows.
                 * @param ncols Total number of columns (must equal `nrows`).
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized or block
                 *                               dimensions are zero.
                 * @throws std::invalid_argument If `nrows != ncols`.
                 * @throws std::range_error      If dimensions are not evenly
                 *                               divisible by block size.
                 */
                virtual block_matrix<ELEMENTTYPE>& identity(
                    size_t nrows, size_t ncols ) override {
                    _check_initialized();
                    if (nrows != ncols) {
                        throw std::invalid_argument(
                            "Cannot create a non-square identity matrix!" );
                    }
                    this->zero();
                    this->resize( nrows, ncols );
                    return this->identity();
                }

                /**
                 * @brief Resizes to the specified square block layout and sets
                 *        to the identity matrix.
                 * @param rows_of_blocks Number of block rows.
                 * @param cols_of_blocks Number of block columns.
                 * @param rows_per_block Scalar rows per block.
                 * @param cols_per_block Scalar columns per block.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If total dimensions are not
                 *                               square.
                 */
                virtual block_matrix<ELEMENTTYPE>& identity(
                    size_t rows_of_blocks, size_t cols_of_blocks,
                    size_t rows_per_block, size_t cols_per_block ) {
                    _check_initialized();
                    if (rows_of_blocks * rows_per_block
                        != cols_of_blocks * cols_per_block) {
                        throw std::invalid_argument(
                            "Cannot create a non-square identity matrix!" );
                    }
                    this->clear();
                    this->resize( rows_of_blocks, cols_of_blocks,
                                  rows_per_block, cols_per_block );
                    return this->identity();
                }

                /**
                 * @brief Checks whether every sub-block is band-diagonal.
                 * @return `true` if empty or all sub-blocks are band-diagonal.
                 */
                virtual bool is_band_diagonal() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    for (const auto& blk : _elements) {
                        if (!blk.is_band_diagonal()) {
                            return false;
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether all off-diagonal sub-blocks are zero.
                 * @return `true` if block-diagonal.
                 */
                virtual bool is_block_diagonal() const {
                    for (size_t r = 0; r < _rows_of_blocks; ++r) {
                        for (size_t c = 0; c < _cols_of_blocks; ++c) {
                            if (r != c && !get_block( r, c ).is_zero()) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Indicates that this backend is a block matrix.
                 * @return Always `true`.
                 */
                virtual bool is_block_matrix() const override { return true; }

                /**
                 * @brief Checks whether all sub-blocks with \f$|r - c| > 1\f$
                 *        are zero.
                 * @return `true` if block-tridiagonal.
                 */
                virtual bool is_block_tridiagonal() const {
                    for (size_t r = 0; r < _rows_of_blocks; ++r) {
                        for (size_t c = 0; c < _cols_of_blocks; ++c) {
                            const std::ptrdiff_t diff
                                = static_cast<std::ptrdiff_t>( r )
                                - static_cast<std::ptrdiff_t>( c );
                            if (std::abs( diff ) > 1
                                && !get_block( r, c ).is_zero()) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether the global matrix is diagonal.
                 * @return `true` if empty or all off-diagonal scalar entries
                 *         are zero.
                 */
                virtual bool is_diagonal() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    if (_rows_per_block == _cols_per_block) {
                        for (size_t r = 0; r < _rows_of_blocks; ++r) {
                            for (size_t c = 0; c < _cols_of_blocks; ++c) {
                                if (r == c) {
                                    if (!get_block( r, c ).is_diagonal()) {
                                        return false;
                                    }
                                } else if (!get_block( r, c ).is_zero()) {
                                    return false;
                                }
                            }
                        }
                        return true;
                    }
                    return this->lower_bandwidth() == 0
                        && this->upper_bandwidth() == 0;
                }

                /**
                 * @brief Checks whether the global matrix is Hermitian
                 *        (\f$A = A^\dagger\f$).
                 * @return `true` if empty or Hermitian.
                 */
                virtual bool is_hermitian() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    if (!this->is_square()) {
                        return false;
                    }
                    if (_rows_of_blocks == _cols_of_blocks
                        && _rows_per_block == _cols_per_block) {
                        for (size_t r = 0; r < _rows_of_blocks; ++r) {
                            if (!get_block( r, r ).is_hermitian()) {
                                return false;
                            }
                            for (size_t c = r + 1; c < _cols_of_blocks; ++c) {
                                Matrix<ELEMENTTYPE> adj = get_block( r, c );
                                adj.adjoint();
                                if (get_block( c, r ) != adj) {
                                    return false;
                                }
                            }
                        }
                        return true;
                    }
                    return abstract_matrix<ELEMENTTYPE>::is_hermitian();
                }

                /**
                 * @brief Checks whether `b` has dynamic type
                 *        `block_matrix<ELEMENTTYPE>`.
                 * @param b Matrix reference to test.
                 * @return `true` if `b` is a `block_matrix<ELEMENTTYPE>`.
                 */
                virtual bool is_this_subclass(
                    const abstract_matrix<ELEMENTTYPE>& b ) const override {
                    return dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                               &b )
                        != nullptr;
                }

                /**
                 * @brief Checks whether the global matrix is a non-empty
                 *        identity matrix.
                 * @return `true` if square, non-empty, and equal to \f$I\f$.
                 */
                virtual bool is_identity() const override {
                    if (this->is_empty() || !this->is_square()) {
                        return false;
                    }
                    if (_rows_of_blocks == _cols_of_blocks
                        && _rows_per_block == _cols_per_block) {
                        for (size_t r = 0; r < _rows_of_blocks; ++r) {
                            for (size_t c = 0; c < _cols_of_blocks; ++c) {
                                if (r == c) {
                                    if (!get_block( r, c ).is_identity()) {
                                        return false;
                                    }
                                } else if (!get_block( r, c ).is_zero()) {
                                    return false;
                                }
                            }
                        }
                        return true;
                    }
                    return abstract_matrix<ELEMENTTYPE>::is_identity();
                }

                /**
                 * @brief Checks whether the global matrix is lower triangular.
                 * @return `true` if empty or all entries above the main
                 *         diagonal are zero.
                 */
                virtual bool is_lower_triangular() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    if (_rows_per_block == _cols_per_block) {
                        for (size_t r = 0; r < _rows_of_blocks; ++r) {
                            for (size_t c = r; c < _cols_of_blocks; ++c) {
                                if (r == c) {
                                    if (!get_block( r, c )
                                             .is_lower_triangular()) {
                                        return false;
                                    }
                                } else if (!get_block( r, c ).is_zero()) {
                                    return false;
                                }
                            }
                        }
                        return true;
                    }
                    return this->upper_bandwidth() == 0;
                }

                /**
                 * @brief Checks whether the global matrix is symmetric
                 *        (\f$A = A^T\f$).
                 * @return `true` if empty or symmetric.
                 */
                virtual bool is_symmetric() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    if (!this->is_square()) {
                        return false;
                    }
                    if (_rows_of_blocks == _cols_of_blocks
                        && _rows_per_block == _cols_per_block) {
                        for (size_t r = 0; r < _rows_of_blocks; ++r) {
                            if (!get_block( r, r ).is_symmetric()) {
                                return false;
                            }
                            for (size_t c = r + 1; c < _cols_of_blocks; ++c) {
                                Matrix<ELEMENTTYPE> trans = get_block( r, c );
                                trans.transpose();
                                if (get_block( c, r ) != trans) {
                                    return false;
                                }
                            }
                        }
                        return true;
                    }
                    return abstract_matrix<ELEMENTTYPE>::is_symmetric();
                }

                /**
                 * @brief Checks whether the global matrix is scalar
                 *        tridiagonal (`lower_bandwidth() <= 1 && upper_bandwidth() <= 1`).
                 * @return `true` if empty or tridiagonal.
                 */
                virtual bool is_tridiagonal() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    return this->lower_bandwidth() <= 1
                        && this->upper_bandwidth() <= 1;
                }

                /**
                 * @brief Checks whether the global matrix is upper triangular.
                 * @return `true` if empty or all entries below the main
                 *         diagonal are zero.
                 */
                virtual bool is_upper_triangular() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    if (_rows_per_block == _cols_per_block) {
                        for (size_t r = 0; r < _rows_of_blocks; ++r) {
                            const size_t cend = std::min( r, _cols_of_blocks );
                            for (size_t c = 0; c < cend; ++c) {
                                if (!get_block( r, c ).is_zero()) {
                                    return false;
                                }
                            }
                            if (r < _cols_of_blocks
                                && !get_block( r, r ).is_upper_triangular()) {
                                return false;
                            }
                        }
                        return true;
                    }
                    return this->lower_bandwidth() == 0;
                }

                /**
                 * @brief Checks whether all sub-blocks are zero.
                 * @param tol Unused tolerance parameter retained for interface
                 *            compatibility.
                 * @return `true` if empty or every sub-block reports zero.
                 */
                virtual bool is_zero( double tol = 1.0e-12 ) const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    for (const auto& blk : _elements) {
                        if (!blk.is_zero()) {
                            return false;
                        }
                    }
                    (void)tol;
                    return true;
                }

                /**
                 * @brief Checks whether the entry at `(r, c)` has magnitude
                 *        less than or equal to `tol`.
                 * @param r   Zero-based global row index.
                 * @param c   Zero-based global column index.
                 * @param tol Zero threshold (default `1.0e-12`).
                 * @return `true` if empty or `std::abs(get(r, c)) <= tol`.
                 */
                virtual bool is_zero( size_t r, size_t c,
                                      double tol = 1.0e-12 ) const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    return std::abs( this->get( r, c ) ) <= tol;
                }

                /**
                 * @brief Computes the vector-matrix product \f$v^T A\f$.
                 * @param v Left-hand vector of length `rows()`.
                 * @return Unique pointer to a dense result vector of length
                 *         `columns()`.
                 * @throws std::invalid_argument If `v.size() != rows()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    left_multiply( const abstract_vector<ELEMENTTYPE>& v )
                        const override {
                    if (this->rows() != v.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in vector-matrix "
                               "multiplication: "
                            << this->rows() << " rows in matrix vs "
                            << v.size() << " elements in vector";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto out = std::make_unique<dense_vector<ELEMENTTYPE>>(
                        this->columns() );
                    if (this->is_empty() || this->is_zero()) {
                        return out;
                    }
                    auto *out_data = out->data();
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        auto vseg
                            = v.subvector( br * _rows_per_block,
                                           _rows_per_block );
                        if (vseg->is_zero()) {
                            continue;
                        }
                        Vector<ELEMENTTYPE> vseg_w( std::move( vseg ) );
                        for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                            const auto& blk = get_block( br, bc );
                            if (blk.is_zero()) {
                                continue;
                            }
                            Vector<ELEMENTTYPE> contrib
                                = blk.left_multiply( vseg_w );
                            const size_t c0 = bc * _cols_per_block;
                            for (size_t j = 0; j < _cols_per_block; ++j) {
                                out_data[ c0 + j ] += contrib.get( j );
                            }
                        }
                    }
                    return out;
                }

                /**
                 * @brief Computes the global lower bandwidth (furthest
                 *        non-zero subdiagonal distance).
                 * @return Lower bandwidth (0 if empty, zero, or upper
                 *         triangular).
                 */
                virtual size_t lower_bandwidth() const override {
                    if (this->is_empty() || this->is_zero()) {
                        return 0;
                    }
                    size_t lbw = 0;
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                            const auto& blk = get_block( br, bc );
                            if (blk.is_zero()) {
                                continue;
                            }
                            const std::ptrdiff_t base_offset
                                = static_cast<std::ptrdiff_t>(
                                      bc * _cols_per_block )
                                - static_cast<std::ptrdiff_t>(
                                      br * _rows_per_block );
                            for (int d : blk.diagonals()) {
                                const std::ptrdiff_t overall = base_offset + d;
                                if (overall < 0) {
                                    lbw = std::max(
                                        lbw,
                                        static_cast<size_t>( -overall ) );
                                }
                            }
                        }
                    }
                    return lbw;
                }

                /**
                 * @brief Computes the matrix product \f$A \cdot \text{other}\f$.
                 *
                 * When `other` is a `block_matrix` with compatible inner block
                 * dimensions, performs block-by-block multiplication and
                 * returns a `block_matrix`; otherwise returns a `dense_matrix`.
                 *
                 * @param other Right-hand matrix operand.
                 * @return Unique pointer to the product matrix.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If `columns() != other.rows()`.
                 */
                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> multiply(
                    const abstract_matrix<ELEMENTTYPE>& other )
                    const override {
                    _check_initialized();
                    this->check_size_for_mult( other );

                    if (const auto *ob
                        = dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                            &other )) {
                        if (_cols_of_blocks == ob->_rows_of_blocks
                            && _cols_per_block == ob->_rows_per_block) {
                            auto product = std::make_unique<
                                block_matrix<ELEMENTTYPE>>( _blocktype );
                            product->resize( _rows_of_blocks,
                                             ob->_cols_of_blocks,
                                             _rows_per_block,
                                             ob->_cols_per_block );
                            for (size_t r = 0; r < _rows_of_blocks; ++r) {
                                for (size_t c = 0; c < ob->_cols_of_blocks;
                                     ++c) {
                                    Matrix<ELEMENTTYPE>& P
                                        = product->get_block( r, c );
                                    for (size_t k = 0; k < _cols_of_blocks;
                                         ++k) {
                                        const Matrix<ELEMENTTYPE>& A
                                            = this->get_block( r, k );
                                        const Matrix<ELEMENTTYPE>& B
                                            = ob->get_block( k, c );
                                        if (!A.is_zero() && !B.is_zero()) {
                                            if (P.is_zero()) {
                                                P = A * B;
                                            } else {
                                                P += A * B;
                                            }
                                        }
                                    }
                                }
                            }
                            return product;
                        }
                    }

                    // General fallback: block_matrix * arbitrary matrix
                    auto product = std::make_unique<dense_matrix<ELEMENTTYPE>>(
                        this->rows(), other.columns() );
                    if (this->is_zero() || other.is_zero()) {
                        return product;
                    }
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        for (size_t bk = 0; bk < _cols_of_blocks; ++bk) {
                            const auto& blk = get_block( br, bk );
                            if (blk.is_zero()) {
                                continue;
                            }
                            const size_t r0 = br * _rows_per_block;
                            const size_t k0 = bk * _cols_per_block;
                            for (size_t ir = 0; ir < _rows_per_block; ++ir) {
                                auto rv = blk.get_row( ir );
                                for (size_t ik : rv->nonzero_indices()) {
                                    const ELEMENTTYPE a_val = rv->get( ik );
                                    auto brow = other.get_row( k0 + ik );
                                    for (size_t j : brow->nonzero_indices()) {
                                        product->set(
                                            r0 + ir, j,
                                            product->get( r0 + ir, j )
                                                + a_val * brow->get( j ) );
                                    }
                                }
                            }
                        }
                    }
                    return product;
                }

                /**
                 * @brief Resizes the matrix to `nrows x ncols` while keeping
                 *        the current sub-block dimensions.
                 * @param nrows New total row count (must be divisible by
                 *              `rows_per_block()`, or 0 with `ncols == 0`).
                 * @param ncols New total column count (must be divisible by
                 *              `columns_per_block()`, or 0 with `nrows == 0`).
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized or sub-block
                 *                          dimensions are zero.
                 * @throws std::range_error If `nrows` or `ncols` is not evenly
                 *                          divisible by the sub-block size.
                 */
                virtual block_matrix<ELEMENTTYPE>& resize(
                    size_t nrows, size_t ncols ) override {
                    _check_initialized();
                    if (nrows == 0 && ncols == 0) {
                        return this->clear();
                    }
                    if (_rows_per_block == 0 || _cols_per_block == 0) {
                        throw std::logic_error(
                            "block_matrix.resize(rows, cols): block "
                            "dimensions are zero; call 4-argument resize "
                            "first" );
                    }
                    if (nrows % _rows_per_block != 0
                        || ncols % _cols_per_block != 0) {
                        std::ostringstream oss;
                        oss << "Requested new size " << nrows << " x " << ncols
                            << " cannot be divided evenly into blocks of size "
                            << _rows_per_block << " x " << _cols_per_block
                            << "!";
                        throw std::range_error( oss.str() );
                    }
                    return this->resize( nrows / _rows_per_block,
                                         ncols / _cols_per_block,
                                         _rows_per_block, _cols_per_block );
                }

                /**
                 * @brief Resizes both the block grid and every sub-block,
                 *        preserving overlapping blocks where possible.
                 * @param rows_of_blocks New number of block rows.
                 * @param cols_of_blocks New number of block columns.
                 * @param rows_per_block New scalar rows per block.
                 * @param cols_per_block New scalar columns per block.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual block_matrix<ELEMENTTYPE>& resize(
                    size_t rows_of_blocks, size_t cols_of_blocks,
                    size_t rows_per_block, size_t cols_per_block ) {
                    _check_initialized();
                    if (rows_of_blocks == _rows_of_blocks
                        && cols_of_blocks == _cols_of_blocks
                        && rows_per_block == _rows_per_block
                        && cols_per_block == _cols_per_block) {
                        return *this;
                    }
                    std::vector<Matrix<ELEMENTTYPE>> newelements(
                        rows_of_blocks * cols_of_blocks );
                    for (size_t rowind = 0; rowind < rows_of_blocks; ++rowind) {
                        for (size_t colind = 0; colind < cols_of_blocks;
                             ++colind) {
                            const size_t newind
                                = rc2index( rowind, colind, rows_of_blocks,
                                            cols_of_blocks );
                            if (rowind < _rows_of_blocks
                                && colind < _cols_of_blocks) {
                                using std::swap;
                                swap( newelements[ newind ],
                                      _elements[ _blockcoord2blockindex(
                                          rowind, colind ) ] );
                            } else {
                                newelements[ newind ]
                                    = _make_block( _blocktype );
                            }
                            newelements[ newind ].resize( rows_per_block,
                                                          cols_per_block );
                        }
                    }
                    _rows_of_blocks = rows_of_blocks;
                    _cols_of_blocks = cols_of_blocks;
                    _rows_per_block = rows_per_block;
                    _cols_per_block = cols_per_block;
                    _elements.swap( newelements );
                    return *this;
                }

                /**
                 * @brief Computes the matrix-vector product \f$A v\f$.
                 * @param v Right-hand vector of length `columns()`.
                 * @return Unique pointer to a dense result vector of length
                 *         `rows()`.
                 * @throws std::invalid_argument If `v.size() != columns()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    right_multiply( const abstract_vector<ELEMENTTYPE>& v )
                        const override {
                    if (this->columns() != v.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in matrix-vector "
                               "multiplication: "
                            << this->columns() << " columns in matrix vs "
                            << v.size() << " elements in vector";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto out = std::make_unique<dense_vector<ELEMENTTYPE>>(
                        this->rows() );
                    if (this->is_empty() || this->is_zero()) {
                        return out;
                    }
                    auto *out_data = out->data();
                    for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                        auto vseg
                            = v.subvector( bc * _cols_per_block,
                                           _cols_per_block );
                        if (vseg->is_zero()) {
                            continue;
                        }
                        Vector<ELEMENTTYPE> vseg_w( std::move( vseg ) );
                        for (size_t br = 0; br < _rows_of_blocks; ++br) {
                            const auto& blk = get_block( br, bc );
                            if (blk.is_zero()) {
                                continue;
                            }
                            Vector<ELEMENTTYPE> contrib
                                = blk.right_multiply( vseg_w );
                            const size_t r0 = br * _rows_per_block;
                            for (size_t i = 0; i < _rows_per_block; ++i) {
                                out_data[ r0 + i ] += contrib.get( i );
                            }
                        }
                    }
                    return out;
                }

                /**
                 * @brief Element-wise multiplies `*this` in place by `other`
                 *        (Hadamard product).
                 * @param other Matrix of matching dimensions.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If dimensions do not match.
                 */
                virtual block_matrix<ELEMENTTYPE>& scale(
                    const abstract_matrix<ELEMENTTYPE>& other ) override {
                    _check_initialized();
                    this->check_size( other );
                    if (const auto *ob
                        = dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                            &other )) {
                        if (this->same_layout( *ob )) {
                            for (size_t i = 0; i < _elements.size(); ++i) {
                                _elements[ i ].scale( ob->_elements[ i ] );
                            }
                            return *this;
                        }
                    }
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                            auto& blk = get_block( br, bc );
                            if (blk.is_zero()) {
                                continue;
                            }
                            const size_t r0 = br * _rows_per_block;
                            const size_t c0 = bc * _cols_per_block;
                            for (size_t r = 0; r < _rows_per_block; ++r) {
                                for (size_t c = 0; c < _cols_per_block; ++c) {
                                    const ELEMENTTYPE cur = blk.get( r, c );
                                    if (!NCPA::constants::is_zero( cur )) {
                                        blk.set( r, c,
                                                 cur
                                                     * other.get( r0 + r,
                                                                  c0 + c ) );
                                    }
                                }
                            }
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Multiplies every element of every sub-block in place
                 *        by scalar `val`.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual block_matrix<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    _check_initialized();
                    for (auto& blk : _elements) {
                        blk.scale( val );
                    }
                    return *this;
                }

                /**
                 * @brief Sets the scalar entry at global coordinates `(r, c)`.
                 * @param r   Zero-based global row index.
                 * @param c   Zero-based global column index.
                 * @param val New scalar value.
                 * @return Reference to `*this`.
                 * @throws std::logic_error  If uninitialized.
                 * @throws std::out_of_range If `(r, c)` is out of bounds.
                 */
                virtual block_matrix<ELEMENTTYPE>& set(
                    size_t r, size_t c, ELEMENTTYPE val ) override {
                    _check_initialized();
                    this->check_size( r, c );
                    _elements[ _coord2blockindex( r, c ) ].set(
                        _r2rowinblock( r ), _c2colinblock( c ), val );
                    return *this;
                }

                /**
                 * @brief Sets every entry in every sub-block to `val`.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual block_matrix<ELEMENTTYPE>& set(
                    ELEMENTTYPE val ) override {
                    _check_initialized();
                    for (auto& blk : _elements) {
                        blk.set( val );
                    }
                    return *this;
                }

                /**
                 * @brief Sets every entry in global column `col` to `val`.
                 * @param col Zero-based global column index.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 * @throws std::logic_error  If uninitialized.
                 * @throws std::out_of_range If `col >= columns()`.
                 */
                virtual block_matrix<ELEMENTTYPE>& set_column(
                    size_t col, ELEMENTTYPE val ) override {
                    _check_initialized();
                    if (col >= this->columns()) {
                        throw std::out_of_range(
                            "Column index out of range in block_matrix" );
                    }
                    const size_t bc = _c2blockcol( col );
                    const size_t ic = _c2colinblock( col );
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        get_block( br, bc ).set_column( ic, val );
                    }
                    return *this;
                }

                /**
                 * @brief Sets selected row entries in global column `col`.
                 * @param col     Zero-based global column index.
                 * @param nvals   Number of `(index, value)` pairs.
                 * @param indices Pointer to array of `nvals` row indices.
                 * @param vals    Pointer to array of `nvals` values.
                 * @return Reference to `*this`.
                 * @throws std::logic_error  If uninitialized.
                 * @throws std::out_of_range If any index is out of bounds.
                 */
                virtual block_matrix<ELEMENTTYPE>& set_column(
                    size_t col, size_t nvals, const size_t *indices,
                    const ELEMENTTYPE *vals ) override {
                    _check_initialized();
                    for (size_t i = 0; i < nvals; ++i) {
                        this->set( indices[ i ], col, vals[ i ] );
                    }
                    return *this;
                }

                /**
                 * @brief Sets every entry in global row `row` to `val`.
                 * @param row Zero-based global row index.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 * @throws std::logic_error  If uninitialized.
                 * @throws std::out_of_range If `row >= rows()`.
                 */
                virtual block_matrix<ELEMENTTYPE>& set_row(
                    size_t row, ELEMENTTYPE val ) override {
                    _check_initialized();
                    if (row >= this->rows()) {
                        throw std::out_of_range(
                            "Row index out of range in block_matrix" );
                    }
                    const size_t br = _r2blockrow( row );
                    const size_t ir = _r2rowinblock( row );
                    for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                        get_block( br, bc ).set_row( ir, val );
                    }
                    return *this;
                }

                /**
                 * @brief Sets selected column entries in global row `row`.
                 * @param row     Zero-based global row index.
                 * @param nvals   Number of `(index, value)` pairs.
                 * @param indices Pointer to array of `nvals` column indices.
                 * @param vals    Pointer to array of `nvals` values.
                 * @return Reference to `*this`.
                 * @throws std::logic_error  If uninitialized.
                 * @throws std::out_of_range If any index is out of bounds.
                 */
                virtual block_matrix<ELEMENTTYPE>& set_row(
                    size_t row, size_t nvals, const size_t *indices,
                    const ELEMENTTYPE *vals ) override {
                    _check_initialized();
                    for (size_t i = 0; i < nvals; ++i) {
                        this->set( row, indices[ i ], vals[ i ] );
                    }
                    return *this;
                }

                /**
                 * @brief Swaps two global columns `ind1` and `ind2` in place.
                 * @param ind1 First zero-based global column index.
                 * @param ind2 Second zero-based global column index.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If either index is out of
                 *                               bounds.
                 */
                virtual block_matrix<ELEMENTTYPE>& swap_columns(
                    size_t ind1, size_t ind2 ) override {
                    _check_initialized();
                    if (ind1 == ind2) {
                        return *this;
                    }
                    auto col1 = this->get_column( ind1 );
                    auto col2 = this->get_column( ind2 );
                    this->set_column( ind1, *col2 );
                    this->set_column( ind2, *col1 );
                    return *this;
                }

                /**
                 * @brief Swaps two global rows `ind1` and `ind2` in place.
                 * @param ind1 First zero-based global row index.
                 * @param ind2 Second zero-based global row index.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If either index is out of
                 *                               bounds.
                 */
                virtual block_matrix<ELEMENTTYPE>& swap_rows(
                    size_t ind1, size_t ind2 ) override {
                    _check_initialized();
                    if (ind1 == ind2) {
                        return *this;
                    }
                    auto row1 = this->get_row( ind1 );
                    auto row2 = this->get_row( ind2 );
                    this->set_row( ind1, *row2 );
                    this->set_row( ind2, *row1 );
                    return *this;
                }

                /**
                 * @brief Transposes the block grid and every sub-block in
                 *        place.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual block_matrix<ELEMENTTYPE>& transpose() override {
                    _check_initialized();
                    block_matrix<ELEMENTTYPE> T( _blocktype );
                    T.resize( _cols_of_blocks, _rows_of_blocks, _cols_per_block,
                              _rows_per_block );
                    for (size_t r = 0; r < _rows_of_blocks; ++r) {
                        for (size_t c = 0; c < _cols_of_blocks; ++c) {
                            Matrix<ELEMENTTYPE> bt = get_block( r, c );
                            bt.transpose();
                            T.set_block( c, r, bt );
                        }
                    }
                    swap( *this, T );
                    return *this;
                }

                /**
                 * @brief Computes the global upper bandwidth (furthest
                 *        non-zero superdiagonal distance).
                 * @return Upper bandwidth (0 if empty, zero, or lower
                 *         triangular).
                 */
                virtual size_t upper_bandwidth() const override {
                    if (this->is_empty() || this->is_zero()) {
                        return 0;
                    }
                    size_t ubw = 0;
                    for (size_t br = 0; br < _rows_of_blocks; ++br) {
                        for (size_t bc = 0; bc < _cols_of_blocks; ++bc) {
                            const auto& blk = get_block( br, bc );
                            if (blk.is_zero()) {
                                continue;
                            }
                            const std::ptrdiff_t base_offset
                                = static_cast<std::ptrdiff_t>(
                                      bc * _cols_per_block )
                                - static_cast<std::ptrdiff_t>(
                                      br * _rows_per_block );
                            for (int d : blk.diagonals()) {
                                const std::ptrdiff_t overall = base_offset + d;
                                if (overall > 0) {
                                    ubw = std::max(
                                        ubw, static_cast<size_t>( overall ) );
                                }
                            }
                        }
                    }
                    return ubw;
                }

                /**
                 * @brief Zeros out the single scalar entry at global
                 *        coordinates `(r, c)`.
                 * @param r Zero-based global row index.
                 * @param c Zero-based global column index.
                 * @return Reference to `*this`.
                 * @throws std::logic_error  If uninitialized.
                 * @throws std::out_of_range If `(r, c)` is out of bounds.
                 */
                virtual block_matrix<ELEMENTTYPE>& zero( size_t r,
                                                         size_t c ) override {
                    _check_initialized();
                    this->check_size( r, c );
                    _elements[ _coord2blockindex( r, c ) ].zero(
                        _r2rowinblock( r ), _c2colinblock( c ) );
                    return *this;
                }

                /**
                 * @brief Zeros out all entries in every sub-block while
                 *        preserving the block layout.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual block_matrix<ELEMENTTYPE>& zero() override {
                    _check_initialized();
                    for (auto& blk : _elements) {
                        blk.zero();
                    }
                    return *this;
                }

            protected:
                size_t _rows_of_blocks = 0;
                size_t _cols_of_blocks = 0;
                size_t _rows_per_block = 0;
                size_t _cols_per_block = 0;
                matrix_t _blocktype    = matrix_t::INVALID;
                std::vector<Matrix<ELEMENTTYPE>> _elements;
                const ELEMENTTYPE _zero = NCPA::math::zero<ELEMENTTYPE>();

                void _check_initialized() const {
                    if (!this->is_initialized()) {
                        throw std::logic_error(
                            "Block matrix has not been initialized (block "
                            "type is INVALID)" );
                    }
                }

                void _check_block_bounds( size_t brow, size_t bcol ) const {
                    if (brow >= _rows_of_blocks || bcol >= _cols_of_blocks) {
                        std::ostringstream oss;
                        oss << "Block index [" << brow << ", " << bcol
                            << "] out of range for " << _rows_of_blocks
                            << " x " << _cols_of_blocks << " block matrix";
                        throw std::out_of_range( oss.str() );
                    }
                }

                static Matrix<ELEMENTTYPE> _make_block( matrix_t t ) {
                    switch (t) {
                        case matrix_t::DENSE:
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<dense_matrix<ELEMENTTYPE>>() );
                        case matrix_t::BAND_DIAGONAL:
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<
                                    band_diagonal_matrix<ELEMENTTYPE>>() );
                        case matrix_t::SYMMETRIC:
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<
                                    symmetric_matrix<ELEMENTTYPE>>() );
                        case matrix_t::BLOCK:
                            return Matrix<ELEMENTTYPE>(
                                std::make_unique<block_matrix<ELEMENTTYPE>>(
                                    matrix_t::DENSE ) );
                        default:
                            throw std::logic_error(
                                "Cannot construct sub-block for invalid "
                                "matrix_t" );
                    }
                }

                size_t _r2blockrow( size_t row ) const {
                    return row / _rows_per_block;
                }

                size_t _c2blockcol( size_t col ) const {
                    return col / _cols_per_block;
                }

                size_t _r2rowinblock( size_t row ) const {
                    return row % _rows_per_block;
                }

                size_t _c2colinblock( size_t col ) const {
                    return col % _cols_per_block;
                }

                size_t _blockcoord2blockindex( size_t brow,
                                               size_t bcol ) const {
                    return rc2index( brow, bcol, _rows_of_blocks,
                                     _cols_of_blocks );
                }

                size_t _coord2blockindex( size_t row, size_t col ) const {
                    return _blockcoord2blockindex( _r2blockrow( row ),
                                                   _c2blockcol( col ) );
                }
        };

    }  // namespace linear
}  // namespace NCPA

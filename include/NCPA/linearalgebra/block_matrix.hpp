#pragma once

/**
 * @file block_matrix.hpp
 * @brief Concrete `abstract_matrix` backend storing a uniform grid of
 *        `Matrix<ELEMENTTYPE>` sub-blocks.
 */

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

        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class block_matrix<ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public abstract_matrix<ELEMENTTYPE> {
            public:
                using abstract_matrix<ELEMENTTYPE>::set_row;
                using abstract_matrix<ELEMENTTYPE>::set_column;
                using abstract_matrix<ELEMENTTYPE>::set_diagonal;
                using abstract_matrix<ELEMENTTYPE>::identity;

                block_matrix() :
                    block_matrix<ELEMENTTYPE>( matrix_t::INVALID ) {}

                explicit block_matrix( matrix_t mattype ) :
                    _rows_of_blocks { 0 },
                    _cols_of_blocks { 0 },
                    _rows_per_block { 0 },
                    _cols_per_block { 0 },
                    _blocktype { mattype } {}

                block_matrix( size_t rows_of_blocks, size_t cols_of_blocks,
                              size_t rows_per_block, size_t cols_per_block,
                              matrix_t mattype = matrix_t::DENSE ) :
                    block_matrix<ELEMENTTYPE>( mattype ) {
                    this->resize( rows_of_blocks, cols_of_blocks,
                                  rows_per_block, cols_per_block );
                }

                block_matrix( const block_matrix<ELEMENTTYPE>& other ) :
                    abstract_matrix<ELEMENTTYPE>( other ),
                    _rows_of_blocks { other._rows_of_blocks },
                    _cols_of_blocks { other._cols_of_blocks },
                    _rows_per_block { other._rows_per_block },
                    _cols_per_block { other._cols_per_block },
                    _blocktype { other._blocktype },
                    _elements { other._elements } {}

                block_matrix( block_matrix<ELEMENTTYPE>&& source ) noexcept :
                    block_matrix<ELEMENTTYPE>() {
                    swap( *this, source );
                }

                virtual ~block_matrix() = default;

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

                block_matrix<ELEMENTTYPE>& operator=(
                    block_matrix<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                virtual bool is_initialized() const {
                    return _blocktype != matrix_t::INVALID;
                }

                virtual matrix_t block_type() const { return _blocktype; }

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

                virtual size_t block_rows() const { return _rows_of_blocks; }

                virtual size_t block_columns() const {
                    return _cols_of_blocks;
                }

                virtual size_t rows_per_block() const {
                    return _rows_per_block;
                }

                virtual size_t columns_per_block() const {
                    return _cols_per_block;
                }

                virtual size_t rows() const override {
                    return _rows_of_blocks * _rows_per_block;
                }

                virtual size_t columns() const override {
                    return _cols_of_blocks * _cols_per_block;
                }

                virtual Matrix<ELEMENTTYPE>& get_block( size_t brow,
                                                        size_t bcol ) {
                    _check_block_bounds( brow, bcol );
                    return _elements[ _blockcoord2blockindex( brow, bcol ) ];
                }

                virtual const Matrix<ELEMENTTYPE>& get_block(
                    size_t brow, size_t bcol ) const {
                    _check_block_bounds( brow, bcol );
                    return _elements[ _blockcoord2blockindex( brow, bcol ) ];
                }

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

                virtual bool same_layout(
                    const block_matrix<ELEMENTTYPE>& other ) const {
                    return ( _rows_of_blocks == other._rows_of_blocks
                             && _cols_of_blocks == other._cols_of_blocks
                             && _rows_per_block == other._rows_per_block
                             && _cols_per_block == other._cols_per_block );
                }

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

                virtual size_t bandwidth() const override {
                    if (this->is_empty() || this->is_zero()) {
                        return 0;
                    }
                    return this->lower_bandwidth() + this->upper_bandwidth()
                         + 1;
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    build_vector( size_t n = 0 ) const override {
                    if (_blocktype == matrix_t::BAND_DIAGONAL
                        || _blocktype == matrix_t::SYMMETRIC) {
                        return std::make_unique<sparse_vector<ELEMENTTYPE>>(
                            n );
                    }
                    return std::make_unique<dense_vector<ELEMENTTYPE>>( n );
                }

                virtual block_matrix<ELEMENTTYPE>& clean(
                    ELEMENTTYPE tol ) override {
                    for (auto& blk : _elements) {
                        blk.clean( tol );
                    }
                    return *this;
                }

                virtual block_matrix<ELEMENTTYPE>& clear() override {
                    _elements.clear();
                    _rows_of_blocks = 0;
                    _cols_of_blocks = 0;
                    _rows_per_block = 0;
                    _cols_per_block = 0;
                    return *this;
                }

                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> clone()
                    const override {
                    return std::make_unique<block_matrix<ELEMENTTYPE>>( *this );
                }

                virtual block_matrix<ELEMENTTYPE>& conjugate() override {
                    for (auto& blk : _elements) {
                        blk.conjugate();
                    }
                    return *this;
                }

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

                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>>
                    fresh_clone() const override {
                    return std::make_unique<block_matrix<ELEMENTTYPE>>(
                        _blocktype );
                }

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

                virtual const ELEMENTTYPE& get( size_t row,
                                                size_t col ) const override {
                    this->check_size( row, col );
                    return _elements[ _coord2blockindex( row, col ) ].get(
                        _r2rowinblock( row ), _c2colinblock( col ) );
                }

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

                virtual std::string id() const override {
                    return "NCPA block matrix";
                }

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

                virtual bool is_block_matrix() const override { return true; }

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

                virtual bool is_this_subclass(
                    const abstract_matrix<ELEMENTTYPE>& b ) const override {
                    return dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                               &b )
                        != nullptr;
                }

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

                virtual bool is_tridiagonal() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    return this->lower_bandwidth() <= 1
                        && this->upper_bandwidth() <= 1;
                }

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

                virtual bool is_zero( size_t r, size_t c,
                                      double tol = 1.0e-12 ) const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    return std::abs( this->get( r, c ) ) <= tol;
                }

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

                virtual block_matrix<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    _check_initialized();
                    for (auto& blk : _elements) {
                        blk.scale( val );
                    }
                    return *this;
                }

                virtual block_matrix<ELEMENTTYPE>& set(
                    size_t r, size_t c, ELEMENTTYPE val ) override {
                    _check_initialized();
                    this->check_size( r, c );
                    _elements[ _coord2blockindex( r, c ) ].set(
                        _r2rowinblock( r ), _c2colinblock( c ), val );
                    return *this;
                }

                virtual block_matrix<ELEMENTTYPE>& set(
                    ELEMENTTYPE val ) override {
                    _check_initialized();
                    for (auto& blk : _elements) {
                        blk.set( val );
                    }
                    return *this;
                }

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

                virtual block_matrix<ELEMENTTYPE>& set_column(
                    size_t col, size_t nvals, const size_t *indices,
                    const ELEMENTTYPE *vals ) override {
                    _check_initialized();
                    for (size_t i = 0; i < nvals; ++i) {
                        this->set( indices[ i ], col, vals[ i ] );
                    }
                    return *this;
                }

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

                virtual block_matrix<ELEMENTTYPE>& set_row(
                    size_t row, size_t nvals, const size_t *indices,
                    const ELEMENTTYPE *vals ) override {
                    _check_initialized();
                    for (size_t i = 0; i < nvals; ++i) {
                        this->set( row, indices[ i ], vals[ i ] );
                    }
                    return *this;
                }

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

                virtual block_matrix<ELEMENTTYPE>& zero( size_t r,
                                                         size_t c ) override {
                    _check_initialized();
                    this->check_size( r, c );
                    _elements[ _coord2blockindex( r, c ) ].zero(
                        _r2rowinblock( r ), _c2colinblock( c ) );
                    return *this;
                }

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

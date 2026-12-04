/**
 * @file dense_matrix.hpp
 * @brief Row-major contiguous dense matrix implementation of `abstract_matrix`.
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/linearalgebra/abstract_matrix.hpp"
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <initializer_list>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace NCPA {
    namespace linear {

        template<typename ELEMENTTYPE>
        class dense_matrix<
            ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>>
            : public abstract_matrix<ELEMENTTYPE> {
            public:
                dense_matrix() = default;

                dense_matrix( size_t nrows, size_t ncols ) :
                    _contents( nrows * ncols,
                               NCPA::constants::zero<ELEMENTTYPE>() ),
                    _rows( nrows ),
                    _cols( ncols ) {}

                dense_matrix( const dense_matrix<ELEMENTTYPE>& other ) :
                    _contents( other._contents ),
                    _rows( other._rows ),
                    _cols( other._cols ),
                    _finalized( other._finalized ) {}

                dense_matrix( dense_matrix<ELEMENTTYPE>&& source ) noexcept :
                    _contents( std::move( source._contents ) ),
                    _rows( source._rows ),
                    _cols( source._cols ),
                    _finalized( source._finalized ) {
                    source._rows = 0;
                    source._cols = 0;
                }

                explicit dense_matrix(
                    const abstract_matrix<ELEMENTTYPE>& other ) {
                    this->copy( other );
                }

                virtual ~dense_matrix() = default;

                dense_matrix<ELEMENTTYPE>& operator=(
                    dense_matrix<ELEMENTTYPE> other ) {
                    swap( *this, other );
                    return *this;
                }

                dense_matrix<ELEMENTTYPE>& operator=(
                    const abstract_matrix<ELEMENTTYPE>& other ) {
                    dense_matrix<ELEMENTTYPE> othercopy( other );
                    swap( *this, othercopy );
                    return *this;
                }

                friend void swap( dense_matrix<ELEMENTTYPE>& a,
                                  dense_matrix<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<abstract_matrix<ELEMENTTYPE>&>( a ),
                          static_cast<abstract_matrix<ELEMENTTYPE>&>( b ) );
                    swap( a._contents, b._contents );
                    swap( a._rows, b._rows );
                    swap( a._cols, b._cols );
                    swap( a._finalized, b._finalized );
                }

                using abstract_matrix<ELEMENTTYPE>::add;
                using abstract_matrix<ELEMENTTYPE>::identity;
                using abstract_matrix<ELEMENTTYPE>::scale;
                using abstract_matrix<ELEMENTTYPE>::set_column;
                using abstract_matrix<ELEMENTTYPE>::set_diagonal;
                using abstract_matrix<ELEMENTTYPE>::set_row;
                using abstract_matrix<ELEMENTTYPE>::zero;

                // Contiguous row-major buffer access for BLAS/LAPACK backends
                ELEMENTTYPE *data() noexcept { return _contents.data(); }

                const ELEMENTTYPE *data() const noexcept {
                    return _contents.data();
                }

                virtual dense_matrix<ELEMENTTYPE>& add(
                    ELEMENTTYPE b ) override {
                    for (auto& elem : _contents) {
                        elem += b;
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& add(
                    const abstract_matrix<ELEMENTTYPE>& b,
                    ELEMENTTYPE modifier = 1.0 ) override {
                    this->check_size( b );
                    if (const auto *db
                        = dynamic_cast<const dense_matrix<ELEMENTTYPE> *>(
                            &b )) {
                        for (size_t i = 0; i < _contents.size(); ++i) {
                            _contents[ i ] += db->_contents[ i ] * modifier;
                        }
                    } else {
                        for (size_t r = 0; r < _rows; ++r) {
                            for (size_t c = 0; c < _cols; ++c) {
                                _contents[ r * _cols + c ]
                                    += b.get( r, c ) * modifier;
                            }
                        }
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& as_array(
                    size_t& nrows, size_t& ncols,
                    ELEMENTTYPE **& vals ) override {
                    if (nrows == 0 && ncols == 0) {
                        nrows = rows();
                        ncols = columns();
                        vals
                            = NCPA::arrays::zeros<ELEMENTTYPE>( nrows, ncols );
                    } else if (nrows != rows() || ncols != columns()) {
                        throw std::invalid_argument(
                            "Size mismatch between matrix and target array" );
                    }
                    for (size_t i = 0; i < rows(); ++i) {
                        std::copy_n( _contents.data() + _rc2ind( i, 0 ), _cols,
                                     vals[ i ] );
                    }
                    return *this;
                }

                virtual size_t bandwidth() const override {
                    if (this->is_empty()) {
                        return 0;
                    }
                    return this->upper_bandwidth() + this->lower_bandwidth()
                         + 1;
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    build_vector( size_t n = 0 ) const override {
                    return std::make_unique<dense_vector<ELEMENTTYPE>>( n );
                }

                virtual dense_matrix<ELEMENTTYPE>& clean(
                    ELEMENTTYPE tol ) override {
                    for (auto& elem : _contents) {
                        NCPA::constants::zero_out( elem, tol );
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& clear() override {
                    _contents.clear();
                    _rows = 0;
                    _cols = 0;
                    return *this;
                }

                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> clone()
                    const override {
                    return std::make_unique<dense_matrix<ELEMENTTYPE>>( *this );
                }

                virtual size_t columns() const override { return _cols; }

                virtual dense_matrix<ELEMENTTYPE>& conjugate() override {
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (auto& elem : _contents) {
                            elem = std::conj( elem );
                        }
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& copy(
                    const abstract_matrix<ELEMENTTYPE>& other ) override {
                    if (const auto *db
                        = dynamic_cast<const dense_matrix<ELEMENTTYPE> *>(
                            &other )) {
                        _rows      = db->_rows;
                        _cols      = db->_cols;
                        _contents  = db->_contents;
                        _finalized = db->_finalized;
                        return *this;
                    }
                    resize( other.rows(), other.columns() );
                    for (size_t i = 0; i < _rows; ++i) {
                        for (size_t j = 0; j < _cols; ++j) {
                            _contents[ i * _cols + j ] = other.get( i, j );
                        }
                    }
                    return *this;
                }

                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>>
                    fresh_clone() const override {
                    return std::make_unique<dense_matrix<ELEMENTTYPE>>();
                }

                virtual const ELEMENTTYPE& get( size_t row,
                                                size_t col ) const override {
                    _check_bounds( row, col );
                    return _contents[ _rc2ind( row, col ) ];
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_column( size_t column ) const override {
                    this->check_size( 0, column );
                    std::vector<ELEMENTTYPE> vcol( _rows );
                    for (size_t row = 0; row < _rows; ++row) {
                        vcol[ row ] = _contents[ row * _cols + column ];
                    }
                    return std::make_unique<dense_vector<ELEMENTTYPE>>(
                        std::move( vcol ) );
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>> get_row(
                    size_t row ) const override {
                    this->check_size( row, 0 );
                    return std::make_unique<dense_vector<ELEMENTTYPE>>(
                        _cols, _contents.data() + _rc2ind( row, 0 ) );
                }

                virtual std::string id() const override {
                    return "NCPA Basic Dense Matrix";
                }

                virtual bool is_this_subclass(
                    const abstract_matrix<ELEMENTTYPE>& b ) const override {
                    return dynamic_cast<const dense_matrix<ELEMENTTYPE> *>(
                               &b )
                        != nullptr;
                }

                virtual bool is_zero( double tol = 1.0e-12 ) const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    const double atol = std::abs( tol );
                    for (const auto& elem : _contents) {
                        if (static_cast<double>( std::abs( elem ) ) > atol) {
                            return false;
                        }
                    }
                    return true;
                }

                virtual bool is_zero( size_t r, size_t c,
                                      double tol = 1.0e-12 ) const override {
                    return static_cast<double>( std::abs( this->get( r, c ) ) )
                        <= std::abs( tol );
                }

                virtual size_t lower_bandwidth() const override {
                    if (_rows <= 1 || _cols == 0) {
                        return 0;
                    }
                    return _rows - 1;
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    left_multiply(
                        const abstract_vector<ELEMENTTYPE>& v ) const override {
                    if (_rows != v.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in vector-matrix "
                               "multiplication: "
                            << v.size() << " elements in vector vs " << _rows
                            << " rows in matrix";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto product = std::make_unique<dense_vector<ELEMENTTYPE>>(
                        _cols );
                    ELEMENTTYPE *out = product->data();
                    if (const auto *dv
                        = dynamic_cast<const dense_vector<ELEMENTTYPE> *>(
                            &v )) {
                        const ELEMENTTYPE *vx = dv->data();
                        for (size_t r = 0; r < _rows; ++r) {
                            const ELEMENTTYPE vr = vx[ r ];
                            if (NCPA::constants::is_zero( vr )) {
                                continue;
                            }
                            const ELEMENTTYPE *rowp = _contents.data()
                                                    + r * _cols;
                            for (size_t c = 0; c < _cols; ++c) {
                                out[ c ] += vr * rowp[ c ];
                            }
                        }
                    } else {
                        for (const auto& kv : v.nonzero()) {
                            const ELEMENTTYPE *rowp = _contents.data()
                                                    + kv.first * _cols;
                            for (size_t c = 0; c < _cols; ++c) {
                                out[ c ] += kv.second * rowp[ c ];
                            }
                        }
                    }
                    return product;
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    right_multiply(
                        const abstract_vector<ELEMENTTYPE>& v ) const override {
                    if (_cols != v.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in matrix-vector "
                               "multiplication: "
                            << _cols << " columns in matrix vs " << v.size()
                            << " elements in vector";
                        throw std::invalid_argument( oss.str() );
                    }
                    auto product = std::make_unique<dense_vector<ELEMENTTYPE>>(
                        _rows );
                    ELEMENTTYPE *out = product->data();
                    if (const auto *dv
                        = dynamic_cast<const dense_vector<ELEMENTTYPE> *>(
                            &v )) {
                        const ELEMENTTYPE *vx = dv->data();
                        for (size_t r = 0; r < _rows; ++r) {
                            const ELEMENTTYPE *rowp = _contents.data()
                                                    + r * _cols;
                            ELEMENTTYPE sum = _zero;
                            for (size_t c = 0; c < _cols; ++c) {
                                sum += rowp[ c ] * vx[ c ];
                            }
                            out[ r ] = sum;
                        }
                    } else {
                        const auto nz = v.nonzero();
                        for (size_t r = 0; r < _rows; ++r) {
                            const ELEMENTTYPE *rowp = _contents.data()
                                                    + r * _cols;
                            ELEMENTTYPE sum = _zero;
                            for (const auto& kv : nz) {
                                sum += rowp[ kv.first ] * kv.second;
                            }
                            out[ r ] = sum;
                        }
                    }
                    return product;
                }

                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> multiply(
                    const abstract_matrix<ELEMENTTYPE>& b ) const override {
                    this->check_size_for_mult( b );
                    if (const auto *db
                        = dynamic_cast<const dense_matrix<ELEMENTTYPE> *>(
                            &b )) {
                        const size_t m = _rows;
                        const size_t k = _cols;
                        const size_t n = db->_cols;
                        auto prod = std::make_unique<dense_matrix<ELEMENTTYPE>>(
                            m, n );
                        ELEMENTTYPE *C       = prod->data();
                        const ELEMENTTYPE *A = _contents.data();
                        const ELEMENTTYPE *B = db->_contents.data();
                        // Cache-friendly i-p-j loop order
                        for (size_t i = 0; i < m; ++i) {
                            ELEMENTTYPE *ci = C + i * n;
                            for (size_t p = 0; p < k; ++p) {
                                const ELEMENTTYPE aip = A[ i * k + p ];
                                if (NCPA::constants::is_zero( aip )) {
                                    continue;
                                }
                                const ELEMENTTYPE *bp = B + p * n;
                                for (size_t j = 0; j < n; ++j) {
                                    ci[ j ] += aip * bp[ j ];
                                }
                            }
                        }
                        return prod;
                    }
                    return abstract_matrix<ELEMENTTYPE>::multiply( b );
                }

                virtual dense_matrix<ELEMENTTYPE>& resize(
                    size_t rows, size_t cols ) override {
                    if (_contents.empty() || _rows == 0 || _cols == 0) {
                        _contents.assign( rows * cols, _zero );
                        _rows = rows;
                        _cols = cols;
                    } else {
                        std::vector<ELEMENTTYPE> newcontents( rows * cols,
                                                              _zero );
                        const size_t min_r = std::min( rows, _rows );
                        const size_t min_c = std::min( cols, _cols );
                        for (size_t r = 0; r < min_r; ++r) {
                            std::copy_n( _contents.data() + _rc2ind( r, 0 ),
                                         min_c,
                                         newcontents.data() + r * cols );
                        }
                        _contents = std::move( newcontents );
                        _rows     = rows;
                        _cols     = cols;
                    }
                    return *this;
                }

                virtual size_t rows() const override { return _rows; }

                virtual dense_matrix<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    if (NCPA::constants::is_zero( val )) {
                        std::fill( _contents.begin(), _contents.end(), _zero );
                    } else {
                        for (auto& elem : _contents) {
                            elem *= val;
                        }
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& scale(
                    const abstract_matrix<ELEMENTTYPE>& b ) override {
                    this->check_size( b );
                    if (const auto *db
                        = dynamic_cast<const dense_matrix<ELEMENTTYPE> *>(
                            &b )) {
                        for (size_t i = 0; i < _contents.size(); ++i) {
                            _contents[ i ] *= db->_contents[ i ];
                        }
                    } else {
                        for (size_t r = 0; r < _rows; ++r) {
                            for (size_t c = 0; c < _cols; ++c) {
                                _contents[ r * _cols + c ] *= b.get( r, c );
                            }
                        }
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& set(
                    size_t row, size_t col, ELEMENTTYPE val ) override {
                    _check_bounds( row, col );
                    _contents[ _rc2ind( row, col ) ] = val;
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& set(
                    ELEMENTTYPE val ) override {
                    std::fill( _contents.begin(), _contents.end(), val );
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& set_column(
                    size_t column, size_t nvals, const size_t *row_inds,
                    const ELEMENTTYPE *vals ) override {
                    if (column >= _cols) {
                        this->check_size( 0, column );
                    }
                    for (size_t i = 0; i < nvals; ++i) {
                        this->set( row_inds[ i ], column, vals[ i ] );
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& set_row(
                    size_t row, size_t nvals, const size_t *column_inds,
                    const ELEMENTTYPE *vals ) override {
                    if (row >= _rows) {
                        this->check_size( row, 0 );
                    }
                    const size_t start = _rc2ind( row, 0 );
                    for (size_t i = 0; i < nvals; ++i) {
                        if (column_inds[ i ] >= _cols) {
                            _check_bounds( row, column_inds[ i ] );
                        }
                        _contents[ start + column_inds[ i ] ] = vals[ i ];
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& swap_columns(
                    size_t ind1, size_t ind2 ) override {
                    this->check_size( 0, ind1 );
                    this->check_size( 0, ind2 );
                    if (ind1 == ind2) {
                        return *this;
                    }
                    for (size_t r = 0; r < _rows; ++r) {
                        std::swap( _contents[ r * _cols + ind1 ],
                                   _contents[ r * _cols + ind2 ] );
                    }
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& swap_rows(
                    size_t ind1, size_t ind2 ) override {
                    this->check_size( ind1, 0 );
                    this->check_size( ind2, 0 );
                    if (ind1 == ind2) {
                        return *this;
                    }
                    auto it1 = _contents.begin()
                             + static_cast<std::ptrdiff_t>( ind1 * _cols );
                    auto it2 = _contents.begin()
                             + static_cast<std::ptrdiff_t>( ind2 * _cols );
                    std::swap_ranges( it1,
                                      it1 + static_cast<std::ptrdiff_t>( _cols ),
                                      it2 );
                    return *this;
                }

                virtual dense_matrix<ELEMENTTYPE>& transpose() override {
                    if (_rows == _cols) {
                        for (size_t i = 0; i < _rows; ++i) {
                            for (size_t j = i + 1; j < _cols; ++j) {
                                std::swap( _contents[ i * _cols + j ],
                                           _contents[ j * _cols + i ] );
                            }
                        }
                    } else {
                        std::vector<ELEMENTTYPE> transposed( _rows * _cols );
                        for (size_t i = 0; i < _rows; ++i) {
                            for (size_t j = 0; j < _cols; ++j) {
                                transposed[ j * _rows + i ]
                                    = _contents[ i * _cols + j ];
                            }
                        }
                        _contents = std::move( transposed );
                        std::swap( _rows, _cols );
                    }
                    return *this;
                }

                virtual size_t upper_bandwidth() const override {
                    if (_cols <= 1 || _rows == 0) {
                        return 0;
                    }
                    return _cols - 1;
                }

            protected:
                void _check_bounds( size_t row, size_t col ) const {
                    if (row >= _rows || col >= _cols) {
                        std::ostringstream oss;
                        oss << "Index (" << row << ", " << col
                            << ") out of range for " << _rows << "x" << _cols
                            << " dense_matrix";
                        throw std::out_of_range( oss.str() );
                    }
                }

                size_t _rc2ind( size_t row, size_t col ) const noexcept {
                    return row * _cols + col;
                }

                std::vector<ELEMENTTYPE> _contents;
                size_t _rows            = 0;
                size_t _cols            = 0;
                bool _finalized         = true;
                const ELEMENTTYPE _zero = NCPA::constants::zero<ELEMENTTYPE>();
        };

    }  // namespace linear
}  // namespace NCPA

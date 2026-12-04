#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/linearalgebra/abstract_matrix.hpp"
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/dense_matrix.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
#include "NCPA/linearalgebra/sparse_vector.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <initializer_list>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class symmetric_matrix<ELEMENTTYPE,
                                   _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public band_diagonal_matrix<ELEMENTTYPE> {
            public:
                using band_diagonal_matrix<ELEMENTTYPE>::get;
                using band_diagonal_matrix<ELEMENTTYPE>::set;
                using band_diagonal_matrix<ELEMENTTYPE>::set_row;
                using band_diagonal_matrix<ELEMENTTYPE>::set_column;
                using band_diagonal_matrix<ELEMENTTYPE>::set_diagonal;
                using band_diagonal_matrix<ELEMENTTYPE>::set_safe;
                using band_diagonal_matrix<ELEMENTTYPE>::contents;
                using band_diagonal_matrix<ELEMENTTYPE>::is_zero;
                using band_diagonal_matrix<ELEMENTTYPE>::identity;

                friend class BandDiagonalLUDecomposition<ELEMENTTYPE>;
                friend class basic_band_diagonal_linear_system_solver<
                    ELEMENTTYPE>;

                symmetric_matrix( size_t nrows, size_t ncols,
                                  size_t n_offdiags,
                                  bool has_ones_on_last_diagonals ) :
                    band_diagonal_matrix<ELEMENTTYPE>(),
                    _n_offdiag { n_offdiags },
                    _ones_on_last_diagonals { has_ones_on_last_diagonals } {
                    if (nrows != ncols) {
                        throw std::invalid_argument(
                            "Symmetric matrix must be square!" );
                    }
                    this->_nrows   = nrows;
                    this->_ncols   = ncols;
                    this->_n_lower = n_offdiags;
                    this->_n_upper = n_offdiags;
                    _prep_diagonals();
                }

                symmetric_matrix( size_t nrows, size_t ncols,
                                  bool has_ones_on_last_diagonals ) :
                    symmetric_matrix<ELEMENTTYPE>(
                        nrows, ncols, 0, has_ones_on_last_diagonals ) {}

                symmetric_matrix( size_t nrows, size_t ncols ) :
                    symmetric_matrix<ELEMENTTYPE>( nrows, ncols, 0, false ) {}

                symmetric_matrix() :
                    symmetric_matrix<ELEMENTTYPE>( 0, 0, 0, false ) {}

                symmetric_matrix(
                    const symmetric_matrix<ELEMENTTYPE>& other ) :
                    band_diagonal_matrix<ELEMENTTYPE>( other ),
                    _n_offdiag { other._n_offdiag },
                    _ones_on_last_diagonals {
                        other._ones_on_last_diagonals
                    } {}

                symmetric_matrix( const abstract_matrix<ELEMENTTYPE>& other ) :
                    symmetric_matrix<ELEMENTTYPE>() {
                    this->copy( other );
                }

                symmetric_matrix(
                    symmetric_matrix<ELEMENTTYPE>&& source ) noexcept :
                    symmetric_matrix<ELEMENTTYPE>() {
                    swap( *this, source );
                }

                virtual ~symmetric_matrix() = default;

                friend void swap( symmetric_matrix<ELEMENTTYPE>& a,
                                  symmetric_matrix<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap(
                        static_cast<band_diagonal_matrix<ELEMENTTYPE>&>( a ),
                        static_cast<band_diagonal_matrix<ELEMENTTYPE>&>( b ) );
                    swap( a._n_offdiag, b._n_offdiag );
                    swap( a._ones_on_last_diagonals,
                          b._ones_on_last_diagonals );
                }

                symmetric_matrix<ELEMENTTYPE>& operator=(
                    symmetric_matrix<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& add(
                    const abstract_matrix<ELEMENTTYPE>& babs,
                    ELEMENTTYPE modifier = NCPA::math::one<ELEMENTTYPE>() )
                    override {
                    this->check_size( babs );
                    if (!is_this_subclass( babs )) {
                        if (!babs.is_symmetric()) {
                            throw std::invalid_argument(
                                "Cannot add a non-symmetric matrix to a "
                                "symmetric_matrix" );
                        }
                        for (size_t r = 0; r < this->rows(); ++r) {
                            for (size_t c = r; c < this->columns(); ++c) {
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
                    const symmetric_matrix<ELEMENTTYPE> *b = downcast( &babs );
                    if (b->_n_offdiag > _n_offdiag) {
                        this->_add_offdiagonal( b->_n_offdiag - _n_offdiag );
                    }
                    for (size_t ind1 = 0; ind1 < b->contents().size();
                         ++ind1) {
                        const auto& src = b->contents()[ ind1 ];
                        if (src.empty()) {
                            continue;
                        }
                        const size_t dsize
                            = this->diagonal_size( static_cast<int>( ind1 ) );
                        auto& dst = this->contents()[ ind1 ];
                        if (dst.size() < dsize) {
                            dst.resize( dsize, this->_zero );
                        }
                        const size_t n = std::min( dsize, src.size() );
                        for (size_t k = 0; k < n; ++k) {
                            dst[ k ] += src[ k ] * modifier;
                        }
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& add(
                    ELEMENTTYPE b ) override {
                    for (size_t ind1 = 0; ind1 < contents().size(); ++ind1) {
                        const size_t dsize = _max_ind2( ind1 );
                        if (dsize == 0) {
                            continue;
                        }
                        auto& diag = contents()[ ind1 ];
                        if (diag.size() < dsize) {
                            diag.resize( dsize, this->_zero );
                        }
                        for (size_t ind2 = 0; ind2 < dsize; ++ind2) {
                            diag[ ind2 ] += b;
                        }
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& as_array(
                    size_t& nrows, size_t& ncols,
                    ELEMENTTYPE **& vals ) override {
                    if (vals == nullptr) {
                        nrows = this->rows();
                        ncols = this->columns();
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
                        NCPA::arrays::fill( vals, nrows, ncols, this->_zero );
                    }
                    int row = 0, col = 0;
                    for (size_t ind1 = 0; ind1 < contents().size(); ++ind1) {
                        const size_t n
                            = std::min( _max_ind2( ind1 ),
                                        contents()[ ind1 ].size() );
                        for (size_t ind2 = 0; ind2 < n; ++ind2) {
                            if (internal2rowcol( ind1, ind2, row, col )
                                == diagonal_index_status_t::VALID) {
                                vals[ row ][ col ]
                                    = contents()[ ind1 ][ ind2 ];
                                if (row != col) {
                                    vals[ col ][ row ]
                                        = contents()[ ind1 ][ ind2 ];
                                }
                            }
                        }
                    }
                    return *this;
                }

                virtual std::vector<size_t> band_column_indices(
                    size_t row ) const override {
                    std::vector<size_t> inds;
                    const std::ptrdiff_t r = static_cast<std::ptrdiff_t>( row );
                    const std::ptrdiff_t cmin = std::max<std::ptrdiff_t>(
                        0, r - static_cast<std::ptrdiff_t>( _n_offdiag ) );
                    const std::ptrdiff_t cmax = std::min<std::ptrdiff_t>(
                        static_cast<std::ptrdiff_t>( this->columns() ),
                        r + static_cast<std::ptrdiff_t>( _n_offdiag ) + 1 );
                    if (cmax > cmin) {
                        inds.reserve( static_cast<size_t>( cmax - cmin ) );
                        for (std::ptrdiff_t i = cmin; i < cmax; ++i) {
                            inds.push_back( static_cast<size_t>( i ) );
                        }
                    }
                    return inds;
                }

                virtual std::vector<size_t> band_row_indices(
                    size_t col ) const override {
                    std::vector<size_t> inds;
                    const std::ptrdiff_t c = static_cast<std::ptrdiff_t>( col );
                    const std::ptrdiff_t rmin = std::max<std::ptrdiff_t>(
                        0, c - static_cast<std::ptrdiff_t>( _n_offdiag ) );
                    const std::ptrdiff_t rmax = std::min<std::ptrdiff_t>(
                        static_cast<std::ptrdiff_t>( this->rows() ),
                        c + static_cast<std::ptrdiff_t>( _n_offdiag ) + 1 );
                    if (rmax > rmin) {
                        inds.reserve( static_cast<size_t>( rmax - rmin ) );
                        for (std::ptrdiff_t i = rmin; i < rmax; ++i) {
                            inds.push_back( static_cast<size_t>( i ) );
                        }
                    }
                    return inds;
                }

                virtual size_t bandwidth() const override {
                    if (this->is_empty()) {
                        return 0;
                    }
                    const size_t ubw = this->upper_bandwidth();
                    if (ubw == 0 && ( contents().empty()
                                      || contents()[ 0 ].empty() )) {
                        return 0;
                    }
                    return 1 + 2 * ubw;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& clear() override {
                    this->_nrows   = 0;
                    this->_ncols   = 0;
                    this->_n_lower = 0;
                    this->_n_upper = 0;
                    _n_offdiag     = 0;
                    contents().clear();
                    contents().resize( 1 );
                    return *this;
                }

                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> clone()
                    const override {
                    return std::make_unique<symmetric_matrix<ELEMENTTYPE>>(
                        *this );
                }

                virtual symmetric_matrix<ELEMENTTYPE>& copy(
                    const abstract_matrix<ELEMENTTYPE>& other ) override {
                    if (!other.is_square()) {
                        throw std::invalid_argument(
                            "Symmetric matrix must be square!" );
                    }
                    this->clear().resize( other.rows(), other.columns() );
                    if (other.is_empty() || other.is_zero()) {
                        return *this;
                    }
                    auto d0 = other.get_diagonal( 0 );
                    if (!d0->is_zero()) {
                        this->set_diagonal( d0->as_std(), 0 );
                    }
                    const size_t max_off = other.max_off_diagonal();
                    for (size_t ndiag = 1; ndiag <= max_off; ++ndiag) {
                        auto diag = other.get_diagonal(
                            static_cast<int>( ndiag ) );
                        if (!diag->is_zero()) {
                            this->set_diagonal( diag->as_std(),
                                                static_cast<int>( ndiag ) );
                        }
                    }
                    return *this;
                }

                virtual bool diag2internal( int diag,
                                            int& ind1 ) const override {
                    ind1 = std::abs( diag );
                    return ( ind1 >= 0
                             && static_cast<size_t>( ind1 )
                                    < contents().size() );
                }

                virtual std::vector<int> diagonals() const override {
                    std::vector<int> diags;
                    if (this->is_zero()) {
                        return diags;
                    }
                    for (size_t k = _n_offdiag; k > 0; --k) {
                        if (k < contents().size() && !contents()[ k ].empty()) {
                            diags.push_back( -static_cast<int>( k ) );
                        }
                    }
                    if (!contents().empty() && !contents()[ 0 ].empty()) {
                        diags.push_back( 0 );
                    }
                    for (size_t k = 1; k <= _n_offdiag && k < contents().size();
                         ++k) {
                        if (!contents()[ k ].empty()) {
                            diags.push_back( static_cast<int>( k ) );
                        }
                    }
                    return diags;
                }

                const symmetric_matrix<ELEMENTTYPE> *downcast(
                    const abstract_matrix<ELEMENTTYPE> *in ) const {
                    return dynamic_cast<const symmetric_matrix<ELEMENTTYPE> *>(
                        in );
                }

                virtual bool equals( const abstract_matrix<ELEMENTTYPE>&
                                         other ) const override {
                    if (this->rows() != other.rows()
                        || this->columns() != other.columns()) {
                        return false;
                    }
                    if (!is_this_subclass( other )) {
                        return abstract_matrix<ELEMENTTYPE>::equals( other );
                    }
                    const symmetric_matrix<ELEMENTTYPE> *b = downcast( &other );
                    const size_t ubw = this->upper_bandwidth();
                    if (ubw != b->upper_bandwidth()) {
                        return false;
                    }
                    for (size_t k = 0; k <= ubw; ++k) {
                        const size_t dsize
                            = this->diagonal_size( static_cast<int>( k ) );
                        const bool has_a
                            = k < contents().size() && !contents()[ k ].empty();
                        const bool has_b = k < b->contents().size()
                                        && !b->contents()[ k ].empty();
                        if (!has_a && !has_b) {
                            continue;
                        }
                        for (size_t j = 0; j < dsize; ++j) {
                            const ELEMENTTYPE va
                                = ( has_a && j < contents()[ k ].size() )
                                    ? contents()[ k ][ j ]
                                    : this->_zero;
                            const ELEMENTTYPE vb
                                = ( has_b && j < b->contents()[ k ].size() )
                                    ? b->contents()[ k ][ j ]
                                    : this->_zero;
                            if (!NCPA::math::within( va, vb, 1.0e-12 )) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>>
                    fresh_clone() const override {
                    return std::make_unique<symmetric_matrix<ELEMENTTYPE>>();
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_column( size_t col ) const override {
                    auto v = std::make_unique<sparse_vector<ELEMENTTYPE>>(
                        this->rows() );
                    if (this->is_zero() || col >= this->columns()) {
                        return v;
                    }
                    const std::ptrdiff_t c = static_cast<std::ptrdiff_t>( col );
                    const size_t rmin = static_cast<size_t>(
                        std::max<std::ptrdiff_t>(
                            0,
                            c - static_cast<std::ptrdiff_t>( _n_offdiag ) ) );
                    const size_t rmax = static_cast<size_t>(
                        std::min<std::ptrdiff_t>(
                            static_cast<std::ptrdiff_t>( this->rows() ),
                            c + static_cast<std::ptrdiff_t>( _n_offdiag )
                                + 1 ) );
                    for (size_t r = rmin; r < rmax; ++r) {
                        const ELEMENTTYPE& val = this->get( r, col );
                        if (!NCPA::constants::is_zero( val )) {
                            v->set( r, val );
                        }
                    }
                    return v;
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_diagonal( int offset = 0 ) const override {
                    const size_t dsize = this->diagonal_size( offset );
                    std::vector<ELEMENTTYPE> diag( dsize, this->_zero );
                    const size_t ind1 = static_cast<size_t>( std::abs( offset ) );
                    if (ind1 < contents().size()
                        && !contents()[ ind1 ].empty()) {
                        const size_t n
                            = std::min( dsize, contents()[ ind1 ].size() );
                        std::copy_n( contents()[ ind1 ].cbegin(), n,
                                     diag.begin() );
                    }
                    return std::make_unique<dense_vector<ELEMENTTYPE>>( diag );
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>> get_row(
                    size_t row ) const override {
                    return this->get_column( row );
                }

                virtual bool has_diagonal( int diag ) const override {
                    int idx = 0;
                    return this->diag2internal( diag, idx )
                        && !contents()[ static_cast<size_t>( idx ) ].empty();
                }

                virtual std::string id() const override {
                    return "NCPA symmetric band-diagonal matrix";
                }

                virtual diagonal_index_status_t internal2rowcol(
                    const size_t& ind1, const size_t& ind2, int& row,
                    int& col ) const override {
                    col = static_cast<int>( ind1 ) + static_cast<int>( ind2 );
                    row = static_cast<int>( ind2 );
                    if (ind1 >= contents().size() || col < 0 || row < 0
                        || static_cast<size_t>( col ) >= this->columns()
                        || static_cast<size_t>( row ) >= this->rows()) {
                        return diagonal_index_status_t::INVALID;
                    } else if (ind2 >= contents()[ ind1 ].size()) {
                        return diagonal_index_status_t::VALID_BUT_NOT_DEFINED;
                    } else {
                        return diagonal_index_status_t::VALID;
                    }
                }

                virtual symmetric_matrix<ELEMENTTYPE>& identity(
                    size_t nrows, size_t ncols ) override {
                    if (nrows != ncols) {
                        throw std::invalid_argument(
                            "Symmetric identity matrix must be square!" );
                    }
                    this->clear();
                    this->_nrows   = nrows;
                    this->_ncols   = ncols;
                    this->_n_lower = 0;
                    this->_n_upper = 0;
                    _n_offdiag     = 0;
                    if (nrows > 0) {
                        contents()[ 0 ].assign( nrows, _one );
                    }
                    return *this;
                }

                virtual bool is_band_diagonal() const override { return true; }

                virtual bool is_diagonal() const override {
                    return this->upper_bandwidth() == 0;
                }

                virtual bool is_identity() const override {
                    if (this->is_empty() || !this->is_square()
                        || !this->is_diagonal()) {
                        return false;
                    }
                    if (contents().empty()
                        || contents()[ 0 ].size() != this->rows()) {
                        return false;
                    }
                    for (const auto& elem : contents()[ 0 ]) {
                        if (!NCPA::math::within( elem, _one, 1.0e-12 )) {
                            return false;
                        }
                    }
                    return true;
                }

                virtual bool is_lower_triangular() const override {
                    return this->is_diagonal();
                }

                virtual bool is_symmetric() const override { return true; }

                virtual bool is_this_subclass(
                    const abstract_matrix<ELEMENTTYPE>& b ) const override {
                    return dynamic_cast<const symmetric_matrix<ELEMENTTYPE> *>(
                               &b )
                        != nullptr;
                }

                virtual bool is_tridiagonal() const override {
                    return this->upper_bandwidth() <= 1;
                }

                virtual bool is_upper_triangular() const override {
                    return this->is_diagonal();
                }

                virtual bool is_zero( size_t r, size_t c,
                                      double tol = 1.0e-12 ) const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    return std::abs( this->get( r, c ) ) <= tol;
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    left_multiply( const abstract_vector<ELEMENTTYPE>& x )
                        const override {
                    if (this->rows() != x.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in vector-matrix "
                               "multiplication: "
                            << x.size() << " elements in vector vs "
                            << this->rows() << " rows in matrix";
                        throw std::invalid_argument( oss.str() );
                    }
                    return _sym_vec_multiply( x );
                }

                virtual size_t lower_bandwidth() const override {
                    return this->upper_bandwidth();
                }

                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> multiply(
                    const abstract_matrix<ELEMENTTYPE>& other )
                    const override {
                    this->check_size_for_mult( other );
                    if (!is_this_subclass( other )) {
                        if (dynamic_cast<
                                const band_diagonal_matrix<ELEMENTTYPE> *>(
                                &other )) {
                            return band_diagonal_matrix<ELEMENTTYPE>::multiply(
                                other );
                        }
                        // General non-band RHS: product is not symmetric in
                        // general, so accumulate into a dense_matrix.
                        auto prod = std::make_unique<
                            dense_matrix<ELEMENTTYPE>>( this->rows(),
                                                        other.columns() );
                        if (this->is_empty() || other.is_empty()
                            || this->is_zero() || other.is_zero()) {
                            return prod;
                        }
                        const size_t n     = this->rows();
                        const size_t ncols = other.columns();
                        const size_t ubw   = this->upper_bandwidth();
                        for (size_t r = 0; r < n; ++r) {
                            const size_t kmin = ( r > ubw ) ? ( r - ubw ) : 0;
                            const size_t kmax = std::min( n, r + ubw + 1 );
                            for (size_t k = kmin; k < kmax; ++k) {
                                const ELEMENTTYPE a_rk = this->get( r, k );
                                if (NCPA::constants::is_zero( a_rk )) {
                                    continue;
                                }
                                for (size_t c = 0; c < ncols; ++c) {
                                    const ELEMENTTYPE b_kc = other.get( k, c );
                                    if (!NCPA::constants::is_zero( b_kc )) {
                                        prod->set(
                                            r, c,
                                            prod->get( r, c ) + a_rk * b_kc );
                                    }
                                }
                            }
                        }
                        return prod;
                    }
                    const symmetric_matrix<ELEMENTTYPE> *b = downcast( &other );
                    const size_t new_n_offdiag
                        = this->upper_bandwidth() + b->upper_bandwidth();
                    // Note: the product of two symmetric matrices is in
                    // general NOT symmetric unless they commute, so return a
                    // band_diagonal_matrix to preserve exactness.
                    auto product
                        = std::make_unique<band_diagonal_matrix<ELEMENTTYPE>>(
                            this->rows(), b->columns(), new_n_offdiag,
                            new_n_offdiag );
                    if (this->is_empty() || this->is_zero() || b->is_zero()) {
                        return product;
                    }
                    const std::ptrdiff_t n
                        = static_cast<std::ptrdiff_t>( this->rows() );
                    const std::ptrdiff_t a_off
                        = static_cast<std::ptrdiff_t>(
                            this->upper_bandwidth() );
                    const std::ptrdiff_t b_off
                        = static_cast<std::ptrdiff_t>( b->upper_bandwidth() );
                    const std::ptrdiff_t new_off
                        = static_cast<std::ptrdiff_t>( new_n_offdiag );

                    for (std::ptrdiff_t r = 0; r < n; ++r) {
                        const std::ptrdiff_t cmin
                            = std::max<std::ptrdiff_t>( 0, r - new_off );
                        const std::ptrdiff_t cmax
                            = std::min<std::ptrdiff_t>( n - 1, r + new_off );
                        const std::ptrdiff_t kmin_a
                            = std::max<std::ptrdiff_t>( 0, r - a_off );
                        const std::ptrdiff_t kmax_a
                            = std::min<std::ptrdiff_t>( n - 1, r + a_off );
                        for (std::ptrdiff_t c = cmin; c <= cmax; ++c) {
                            ELEMENTTYPE val = this->_zero;
                            if (_ones_on_last_diagonals
                                && b->_ones_on_last_diagonals
                                && std::abs( c - r ) == new_off) {
                                val = _one;
                            } else {
                                const std::ptrdiff_t kmin = std::max(
                                    kmin_a,
                                    std::max<std::ptrdiff_t>( 0, c - b_off ) );
                                const std::ptrdiff_t kmax = std::min(
                                    kmax_a,
                                    std::min<std::ptrdiff_t>( n - 1,
                                                              c + b_off ) );
                                for (std::ptrdiff_t k = kmin; k <= kmax; ++k) {
                                    val += this->get( static_cast<size_t>( r ),
                                                      static_cast<size_t>( k ) )
                                         * b->get( static_cast<size_t>( k ),
                                                   static_cast<size_t>( c ) );
                                }
                            }
                            if (!NCPA::constants::is_zero( val )) {
                                product->set( static_cast<size_t>( r ),
                                              static_cast<size_t>( c ), val );
                            }
                        }
                    }
                    return product;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& resize(
                    size_t r, size_t c ) override {
                    if (r != c) {
                        throw std::invalid_argument(
                            "Symmetric matrix must be square!" );
                    }
                    if (contents().empty()) {
                        this->_nrows   = r;
                        this->_ncols   = c;
                        this->_n_lower = 0;
                        this->_n_upper = 0;
                        _n_offdiag     = 0;
                        _prep_diagonals();
                    } else {
                        for (size_t ind1 = 0; ind1 < contents().size();
                             ++ind1) {
                            if (!contents()[ ind1 ].empty()) {
                                const size_t new_len
                                    = ( ind1 < r ) ? ( r - ind1 ) : 0;
                                contents()[ ind1 ].resize( new_len,
                                                           this->_zero );
                            }
                        }
                        this->_nrows = r;
                        this->_ncols = c;
                    }
                    return *this;
                }

                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    right_multiply( const abstract_vector<ELEMENTTYPE>& x )
                        const override {
                    if (this->columns() != x.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in matrix-vector "
                               "multiplication: "
                            << this->columns() << " columns in matrix vs "
                            << x.size() << " elements in vector";
                        throw std::invalid_argument( oss.str() );
                    }
                    return _sym_vec_multiply( x );
                }

                virtual diagonal_index_status_t rowcol2internal(
                    const size_t& row, const size_t& col, int& ind1,
                    int& ind2 ) const override {
                    if (col < row) {
                        return this->rowcol2internal( col, row, ind1, ind2 );
                    }
                    ind1 = static_cast<int>( col ) - static_cast<int>( row );
                    ind2 = static_cast<int>( row );
                    if (ind1 < 0
                        || static_cast<size_t>( ind1 ) >= contents().size()
                        || col >= this->columns() || row >= this->rows()) {
                        return diagonal_index_status_t::INVALID;
                    } else if (ind2 < 0
                               || static_cast<size_t>( ind2 )
                                      >= contents()[ static_cast<size_t>(
                                                         ind1 ) ]
                                             .size()) {
                        return diagonal_index_status_t::VALID_BUT_NOT_DEFINED;
                    } else {
                        return diagonal_index_status_t::VALID;
                    }
                }

                virtual symmetric_matrix<ELEMENTTYPE>& scale(
                    const abstract_matrix<ELEMENTTYPE>& b ) override {
                    this->check_size( b );
                    int r = 0, c = 0;
                    for (size_t ind1 = 0; ind1 < contents().size(); ++ind1) {
                        for (size_t ind2 = 0; ind2 < contents()[ ind1 ].size();
                             ++ind2) {
                            if (internal2rowcol( ind1, ind2, r, c )
                                == diagonal_index_status_t::VALID) {
                                contents()[ ind1 ][ ind2 ]
                                    *= b.get( static_cast<size_t>( r ),
                                              static_cast<size_t>( c ) );
                            }
                        }
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    band_diagonal_matrix<ELEMENTTYPE>::scale( val );
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set(
                    size_t row, size_t col, ELEMENTTYPE val ) override {
                    this->check_size( row, col );
                    int ind1 = 0, ind2 = 0;
                    while (rowcol2internal( row, col, ind1, ind2 )
                           == diagonal_index_status_t::INVALID) {
                        this->_add_offdiagonal(
                            static_cast<size_t>( ind1 )
                            - contents().size() + 1 );
                    }
                    const size_t uind1 = static_cast<size_t>( ind1 );
                    const size_t dsize = this->diagonal_size( ind1 );
                    if (contents()[ uind1 ].size() < dsize) {
                        contents()[ uind1 ].resize( dsize, this->_zero );
                    }
                    contents()[ uind1 ][ static_cast<size_t>( ind2 ) ] = val;
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set(
                    ELEMENTTYPE val ) override {
                    for (size_t i = 0; i < contents().size(); ++i) {
                        const size_t dsize
                            = this->diagonal_size( static_cast<int>( i ) );
                        contents()[ i ].assign( dsize, val );
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set_column(
                    size_t, const std::vector<ELEMENTTYPE>& ) override {
                    throw std::logic_error(
                        "symmetric_matrix.set_column(): cannot set column "
                        "without indices, because subdiagonals of symmetric "
                        "matrix cannot be set." );
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set_column(
                    size_t column, size_t nvals, const size_t *row_inds,
                    const ELEMENTTYPE *vals ) override {
                    for (size_t i = 0; i < nvals; ++i) {
                        if (column >= row_inds[ i ]) {
                            this->set_safe( row_inds[ i ], column, vals[ i ] );
                        } else {
                            throw std::range_error(
                                "symmetric_matrix.set_column(): cannot "
                                "directly set subdiagonals of "
                                "symmetric_matrix" );
                        }
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set_column(
                    size_t col, ELEMENTTYPE val ) override {
                    const std::ptrdiff_t icol
                        = static_cast<std::ptrdiff_t>( col );
                    const std::ptrdiff_t rmin = std::max<std::ptrdiff_t>(
                        0, icol - static_cast<std::ptrdiff_t>( _n_offdiag ) );
                    for (std::ptrdiff_t row = icol; row >= rmin; --row) {
                        this->set( static_cast<size_t>( row ), col, val );
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set_diagonal(
                    size_t nvals, const ELEMENTTYPE *vals,
                    int offset = 0 ) override {
                    const size_t dsize = this->diagonal_size( offset );
                    if (nvals > dsize) {
                        throw std::out_of_range(
                            "Too many values for requested diagonal" );
                    }
                    const size_t uoff
                        = static_cast<size_t>( std::abs( offset ) );
                    if (uoff > _n_offdiag) {
                        this->_add_offdiagonal( uoff - _n_offdiag );
                    }
                    if (contents()[ uoff ].size() < dsize) {
                        contents()[ uoff ].resize( dsize, this->_zero );
                    }
                    std::copy_n( vals, nvals, contents()[ uoff ].begin() );
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set_row(
                    size_t row, size_t nvals, const size_t *column_inds,
                    const ELEMENTTYPE *vals ) override {
                    for (size_t i = 0; i < nvals; ++i) {
                        if (row <= column_inds[ i ]) {
                            this->set_safe( row, column_inds[ i ], vals[ i ] );
                        } else {
                            throw std::range_error(
                                "symmetric_matrix.set_row(): cannot directly "
                                "set subdiagonals of symmetric_matrix" );
                        }
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set_row(
                    size_t, const std::vector<ELEMENTTYPE>& ) override {
                    throw std::logic_error(
                        "symmetric_matrix.set_row(): cannot set row without "
                        "indices, because subdiagonals of symmetric matrix "
                        "cannot be set." );
                }

                virtual symmetric_matrix<ELEMENTTYPE>& set_row(
                    size_t row, ELEMENTTYPE val ) override {
                    const size_t cmax
                        = std::min( this->columns(), row + _n_offdiag + 1 );
                    for (size_t col = row; col < cmax; ++col) {
                        this->set( row, col, val );
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& transpose() override {
                    return *this;
                }

                virtual size_t upper_bandwidth() const override {
                    for (size_t k = _n_offdiag; k > 0; --k) {
                        if (k < contents().size()) {
                            for (const auto& elem : contents()[ k ]) {
                                if (!NCPA::constants::is_zero( elem )) {
                                    return k;
                                }
                            }
                        }
                    }
                    return 0;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& zero(
                    size_t row, size_t col ) override {
                    this->check_size( row, col );
                    int ind1 = 0, ind2 = 0;
                    if (rowcol2internal( row, col, ind1, ind2 )
                        == diagonal_index_status_t::VALID) {
                        contents()[ static_cast<size_t>( ind1 ) ]
                                  [ static_cast<size_t>( ind2 ) ]
                            = this->_zero;
                    }
                    return *this;
                }

                virtual symmetric_matrix<ELEMENTTYPE>& zero() override {
                    _n_offdiag     = 0;
                    this->_n_lower = 0;
                    this->_n_upper = 0;
                    contents().clear();
                    contents().resize( 1 );
                    return *this;
                }

            protected:
                size_t _n_offdiag             = 0;
                bool _ones_on_last_diagonals  = false;
                const ELEMENTTYPE _one        = NCPA::math::one<ELEMENTTYPE>();

                void _prep_diagonals() {
                    contents().clear();
                    contents().resize( _n_offdiag + 1 );
                }

                void _add_offdiagonal( size_t n = 1 ) {
                    if (n == 0) {
                        return;
                    }
                    const bool was_empty = contents().empty();
                    contents().insert( contents().end(), n,
                                       std::vector<ELEMENTTYPE>() );
                    if (was_empty) {
                        --n;
                    }
                    _n_offdiag     += n;
                    this->_n_lower  = _n_offdiag;
                    this->_n_upper  = _n_offdiag;
                }

                size_t _max_ind2( size_t ind1 ) const {
                    return ( ind1 < this->rows() ) ? ( this->rows() - ind1 )
                                                   : 0;
                }

                std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    _sym_vec_multiply(
                        const abstract_vector<ELEMENTTYPE>& x ) const {
                    auto b = std::make_unique<dense_vector<ELEMENTTYPE>>(
                        this->rows() );
                    if (this->is_empty() || this->is_zero()) {
                        return b;
                    }
                    auto *b_data = b->data();
                    if (const auto *xd
                        = dynamic_cast<const dense_vector<ELEMENTTYPE> *>(
                            &x )) {
                        const auto *x_data = xd->data();
                        if (!contents().empty() && !contents()[ 0 ].empty()) {
                            const auto& d0 = contents()[ 0 ];
                            const size_t n = std::min( d0.size(), this->rows() );
                            for (size_t i = 0; i < n; ++i) {
                                b_data[ i ] += d0[ i ] * x_data[ i ];
                            }
                        }
                        for (size_t k = 1; k < contents().size(); ++k) {
                            const auto& dk = contents()[ k ];
                            if (dk.empty()) {
                                continue;
                            }
                            const size_t n
                                = std::min( dk.size(), _max_ind2( k ) );
                            for (size_t i = 0; i < n; ++i) {
                                b_data[ i ]     += dk[ i ] * x_data[ i + k ];
                                b_data[ i + k ] += dk[ i ] * x_data[ i ];
                            }
                        }
                    } else {
                        if (!contents().empty() && !contents()[ 0 ].empty()) {
                            const auto& d0 = contents()[ 0 ];
                            const size_t n = std::min( d0.size(), this->rows() );
                            for (size_t i = 0; i < n; ++i) {
                                b_data[ i ] += d0[ i ] * x.get( i );
                            }
                        }
                        for (size_t k = 1; k < contents().size(); ++k) {
                            const auto& dk = contents()[ k ];
                            if (dk.empty()) {
                                continue;
                            }
                            const size_t n
                                = std::min( dk.size(), _max_ind2( k ) );
                            for (size_t i = 0; i < n; ++i) {
                                b_data[ i ]     += dk[ i ] * x.get( i + k );
                                b_data[ i + k ] += dk[ i ] * x.get( i );
                            }
                        }
                    }
                    return b;
                }
        };

    }  // namespace linear
}  // namespace NCPA

/**
 * @file NCPA/linearalgebra/band_diagonal_matrix.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Band-diagonal matrix storage backend implementing `abstract_matrix`.
 *
 * Implements `NCPA::linear::band_diagonal_matrix`, storing only diagonals
 * within the active lower and upper bandwidths in diagonal-major vectors,
 * together with `diagonal_index_status_t` for internal index validation.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
 *
 * NCPA::linear::band_diagonal_matrix<double> B( 4, 4, 1, 1 );
 * B.set_diagonal( { 2.0, 2.0, 2.0, 2.0 }, 0 );
 * B.set_diagonal( { -1.0, -1.0, -1.0 }, 1 );
 * B.set_diagonal( { -1.0, -1.0, -1.0 }, -1 );
 * bool tri = B.is_tridiagonal(); // true
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/linearalgebra/abstract_matrix.hpp"
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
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
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief Status returned when translating between `(row, col)` and internal diagonal indices.
         */
        enum class diagonal_index_status_t {
            INVALID,               ///< Coordinate is outside matrix bounds or allocated band.
            VALID_BUT_NOT_DEFINED, ///< Coordinate is within the allocated band, but its diagonal vector has not been populated to that index.
            VALID                  ///< Coordinate maps to a valid, populated internal element.
        };

        /**
         * @brief Band-diagonal matrix backend storing only diagonals within its lower and upper bandwidths.
         * @tparam ELEMENTTYPE Numeric element type (floating-point or complex).
         */
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class band_diagonal_matrix<ELEMENTTYPE,
                                       _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public abstract_matrix<ELEMENTTYPE> {
            public:
                using abstract_matrix<ELEMENTTYPE>::set_row;
                using abstract_matrix<ELEMENTTYPE>::set_column;
                using abstract_matrix<ELEMENTTYPE>::set_diagonal;
                using abstract_matrix<ELEMENTTYPE>::identity;

                friend class BandDiagonalLUDecomposition<ELEMENTTYPE>;
                friend class basic_band_diagonal_linear_system_solver<
                    ELEMENTTYPE>;

                /**
                 * @brief Constructs a band-diagonal matrix with specified dimensions and initial bandwidths.
                 * @param nrows Number of rows.
                 * @param ncols Number of columns.
                 * @param n_lower_offdiags Initial number of allocated subdiagonals.
                 * @param n_upper_offdiags Initial number of allocated superdiagonals.
                 */
                band_diagonal_matrix( size_t nrows, size_t ncols,
                                      size_t n_lower_offdiags,
                                      size_t n_upper_offdiags ) :
                    _nrows { nrows },
                    _ncols { ncols },
                    _n_lower { n_lower_offdiags },
                    _n_upper { n_upper_offdiags } {
                    _prep_diagonals();
                }

                /**
                 * @brief Constructs a zero-initialized diagonal-only band matrix of size `nrows x ncols`.
                 * @param nrows Number of rows.
                 * @param ncols Number of columns.
                 */
                band_diagonal_matrix( size_t nrows, size_t ncols ) :
                    band_diagonal_matrix<ELEMENTTYPE>( nrows, ncols, 0, 0 ) {}

                /**
                 * @brief Default constructor creating an empty 0x0 band-diagonal matrix.
                 */
                band_diagonal_matrix() :
                    band_diagonal_matrix<ELEMENTTYPE>( 0, 0, 0, 0 ) {}

                /**
                 * @brief Copy constructor.
                 * @param other Band-diagonal matrix to copy.
                 */
                band_diagonal_matrix(
                    const band_diagonal_matrix<ELEMENTTYPE>& other ) :
                    abstract_matrix<ELEMENTTYPE>( other ),
                    _nrows { other._nrows },
                    _ncols { other._ncols },
                    _n_lower { other._n_lower },
                    _n_upper { other._n_upper },
                    _contents { other._contents } {}

                /**
                 * @brief Converting constructor copying any `abstract_matrix` into band-diagonal storage.
                 * @param other Source matrix backend.
                 */
                band_diagonal_matrix(
                    const abstract_matrix<ELEMENTTYPE>& other ) :
                    band_diagonal_matrix<ELEMENTTYPE>() {
                    this->copy( other );
                }

                /**
                 * @brief Move constructor.
                 * @param source Band-diagonal matrix to move from.
                 */
                band_diagonal_matrix(
                    band_diagonal_matrix<ELEMENTTYPE>&& source ) noexcept :
                    band_diagonal_matrix<ELEMENTTYPE>() {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~band_diagonal_matrix() = default;

                /**
                 * @brief Exchanges the state of two band-diagonal matrices.
                 * @param a First matrix.
                 * @param b Second matrix.
                 */
                friend void swap(
                    band_diagonal_matrix<ELEMENTTYPE>& a,
                    band_diagonal_matrix<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<abstract_matrix<ELEMENTTYPE>&>( a ),
                          static_cast<abstract_matrix<ELEMENTTYPE>&>( b ) );
                    swap( a._nrows, b._nrows );
                    swap( a._ncols, b._ncols );
                    swap( a._n_lower, b._n_lower );
                    swap( a._n_upper, b._n_upper );
                    swap( a._contents, b._contents );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Matrix to assign from.
                 * @return Reference to `*this`.
                 */
                band_diagonal_matrix<ELEMENTTYPE>& operator=(
                    band_diagonal_matrix<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Adds `modifier * babs` in place, expanding the band as needed.
                 * @param babs Matrix to add.
                 * @param modifier Scalar multiplier applied to `babs` (default 1).
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If matrix dimensions differ.
                 * @throws std::logic_error If internal diagonal mapping fails.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& add(
                    const abstract_matrix<ELEMENTTYPE>& babs,
                    ELEMENTTYPE modifier = NCPA::math::one<ELEMENTTYPE>() )
                    override {
                    const band_diagonal_matrix<ELEMENTTYPE> *b
                        = downcast( &babs );
                    if (!b) {
                        return dynamic_cast<
                            band_diagonal_matrix<ELEMENTTYPE>&>(
                            abstract_matrix<ELEMENTTYPE>::add( babs,
                                                               modifier ) );
                    }

                    this->check_size( *b );
                    const size_t b_lbw = b->lower_bandwidth();
                    const size_t b_ubw = b->upper_bandwidth();
                    if (_n_lower < b_lbw) {
                        this->_add_subdiagonal( b_lbw - _n_lower );
                    }
                    if (_n_upper < b_ubw) {
                        this->_add_superdiagonal( b_ubw - _n_upper );
                    }
                    const int min_d = -static_cast<int>( b_lbw );
                    const int max_d = static_cast<int>( b_ubw );
                    for (int d = min_d; d <= max_d; ++d) {
                        if (!b->has_diagonal( d )) {
                            continue;
                        }
                        int i1 = 0, i2 = 0;
                        if (!this->diag2internal( d, i1 )
                            || !b->diag2internal( d, i2 )) {
                            throw std::logic_error(
                                "Diagonal index mismatch in band addition" );
                        }
                        const size_t dsize = this->diagonal_size( d );
                        auto& dst          = this->internal(
                            static_cast<size_t>( i1 ) );
                        const auto& src = b->internal(
                            static_cast<size_t>( i2 ) );
                        if (dst.size() < dsize) {
                            dst.resize( dsize, _zero );
                        }
                        const size_t n = std::min( dsize, src.size() );
                        for (size_t k = 0; k < n; ++k) {
                            dst[ k ] += src[ k ] * modifier;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Adds scalar `b` to every element within the allocated diagonals.
                 * @param b Scalar offset.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& add(
                    ELEMENTTYPE b ) override {
                    for (size_t ind1 = 0; ind1 < _contents.size(); ++ind1) {
                        const size_t dsize = _max_ind2( ind1 );
                        if (dsize == 0) {
                            continue;
                        }
                        auto& diag = _contents[ ind1 ];
                        if (diag.size() < dsize) {
                            diag.resize( dsize, _zero );
                        }
                        for (size_t ind2 = 0; ind2 < dsize; ++ind2) {
                            diag[ ind2 ] += b;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Exports the matrix to a 2-D dense C array, allocating if `vals == nullptr`.
                 * @param nrows In/out row count.
                 * @param ncols In/out column count.
                 * @param vals Destination 2-D array pointer.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If provided dimensions do not match.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& as_array(
                    size_t& nrows, size_t& ncols,
                    ELEMENTTYPE **& vals ) override {
                    if (vals == nullptr) {
                        nrows = rows();
                        ncols = columns();
                        vals
                            = NCPA::arrays::zeros<ELEMENTTYPE>( nrows, ncols );
                    } else {
                        if (nrows == 0) {
                            nrows = rows();
                        } else if (nrows != rows()) {
                            throw std::invalid_argument(
                                "Wrong number of rows requested" );
                        }
                        if (ncols == 0) {
                            ncols = columns();
                        } else if (ncols != columns()) {
                            throw std::invalid_argument(
                                "Wrong number of columns requested" );
                        }
                        NCPA::arrays::fill( vals, nrows, ncols, _zero );
                    }
                    int row = 0, col = 0;
                    for (size_t ind1 = 0; ind1 < _contents.size(); ++ind1) {
                        const size_t n
                            = std::min( _max_ind2( ind1 ),
                                        _contents[ ind1 ].size() );
                        for (size_t ind2 = 0; ind2 < n; ++ind2) {
                            if (internal2rowcol( ind1, ind2, row, col )
                                == diagonal_index_status_t::VALID) {
                                vals[ row ][ col ]
                                    = _contents[ ind1 ][ ind2 ];
                            }
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Returns all column indices that fall within the allocated band for `row`.
                 * @param row Zero-based row index.
                 * @return Sorted vector of in-band column indices.
                 */
                virtual std::vector<size_t> band_column_indices(
                    size_t row ) const {
                    std::vector<size_t> inds;
                    const std::ptrdiff_t r = static_cast<std::ptrdiff_t>( row );
                    const std::ptrdiff_t cmin = std::max<std::ptrdiff_t>(
                        0, r - static_cast<std::ptrdiff_t>( _n_lower ) );
                    const std::ptrdiff_t cmax = std::min<std::ptrdiff_t>(
                        static_cast<std::ptrdiff_t>( columns() ),
                        r + static_cast<std::ptrdiff_t>( _n_upper ) + 1 );
                    if (cmax > cmin) {
                        inds.reserve( static_cast<size_t>( cmax - cmin ) );
                        for (std::ptrdiff_t i = cmin; i < cmax; ++i) {
                            inds.push_back( static_cast<size_t>( i ) );
                        }
                    }
                    return inds;
                }

                /**
                 * @brief Returns all row indices that fall within the allocated band for `col`.
                 * @param col Zero-based column index.
                 * @return Sorted vector of in-band row indices.
                 */
                virtual std::vector<size_t> band_row_indices(
                    size_t col ) const {
                    std::vector<size_t> inds;
                    const std::ptrdiff_t c = static_cast<std::ptrdiff_t>( col );
                    const std::ptrdiff_t rmin = std::max<std::ptrdiff_t>(
                        0, c - static_cast<std::ptrdiff_t>( _n_upper ) );
                    const std::ptrdiff_t rmax = std::min<std::ptrdiff_t>(
                        static_cast<std::ptrdiff_t>( rows() ),
                        c + static_cast<std::ptrdiff_t>( _n_lower ) + 1 );
                    if (rmax > rmin) {
                        inds.reserve( static_cast<size_t>( rmax - rmin ) );
                        for (std::ptrdiff_t i = rmin; i < rmax; ++i) {
                            inds.push_back( static_cast<size_t>( i ) );
                        }
                    }
                    return inds;
                }

                /**
                 * @brief Returns the span of populated diagonals (`last_diag - first_diag + 1`, or 0 if none).
                 * @return Active diagonal bandwidth.
                 */
                virtual size_t bandwidth() const override {
                    bool found   = false;
                    int first_d  = 0;
                    int last_d   = 0;
                    for (size_t i = 0; i < _contents.size(); ++i) {
                        if (!_contents[ i ].empty()) {
                            const int d
                                = static_cast<int>( i )
                                - static_cast<int>( _n_lower );
                            if (!found) {
                                first_d = d;
                                found   = true;
                            }
                            last_d = d;
                        }
                    }
                    return found ? static_cast<size_t>( last_d - first_d + 1 )
                                 : 0;
                }

                /**
                 * @brief Builds a compatible `sparse_vector` of length `n`.
                 * @param n Initial logical length (default 0).
                 * @return Owning pointer to a new `sparse_vector`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    build_vector( size_t n = 0 ) const override {
                    return std::make_unique<sparse_vector<ELEMENTTYPE>>( n );
                }

                /**
                 * @brief Zeroes elements smaller than `tol` and clears diagonals that become entirely zero.
                 * @param tol Zeroing tolerance.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& clean(
                    ELEMENTTYPE tol ) override {
                    for (auto& diag : _contents) {
                        bool not_zero = false;
                        for (auto& elem : diag) {
                            if (!NCPA::constants::zero_out( elem, tol )) {
                                not_zero = true;
                            }
                        }
                        if (!not_zero) {
                            diag.clear();
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Clears all stored diagonals and resets dimensions and bandwidths to zero.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& clear() override {
                    _nrows   = 0;
                    _ncols   = 0;
                    _n_lower = 0;
                    _n_upper = 0;
                    _contents.clear();
                    _contents.resize( 1 );
                    return *this;
                }

                /**
                 * @brief Creates a deep copy of this band-diagonal matrix.
                 * @return Owning pointer to the cloned matrix.
                 */
                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> clone()
                    const override {
                    return std::make_unique<band_diagonal_matrix<ELEMENTTYPE>>(
                        *this );
                }

                /**
                 * @brief Returns the number of columns.
                 * @return Column count.
                 */
                virtual size_t columns() const override { return _ncols; }

                /**
                 * @brief Conjugates all stored elements in place (no-op for real types).
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& conjugate()
                    override {
                    if constexpr (NCPA::types::is_complex<ELEMENTTYPE>::value) {
                        for (auto& diag : _contents) {
                            for (auto& elem : diag) {
                                elem = std::conj( elem );
                            }
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Returns a mutable reference to the internal vector of stored diagonals.
                 * @return Reference to internal diagonal storage.
                 */
                virtual std::vector<std::vector<ELEMENTTYPE>>& contents() {
                    return _contents;
                }

                /**
                 * @brief Returns a const reference to the internal vector of stored diagonals.
                 * @return Const reference to internal diagonal storage.
                 */
                virtual const std::vector<std::vector<ELEMENTTYPE>>& contents()
                    const {
                    return _contents;
                }

                /**
                 * @brief Copies nonzero diagonals from `other` into this band-diagonal matrix.
                 * @param other Source matrix backend.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& copy(
                    const abstract_matrix<ELEMENTTYPE>& other ) override {
                    this->clear().resize( other.rows(), other.columns() );
                    if (other.is_empty() || other.is_zero()) {
                        return *this;
                    }
                    const std::vector<int> otherdiags = other.diagonals();
                    for (int d : otherdiags) {
                        auto otherd = other.get_diagonal( d );
                        if (!otherd->is_zero()) {
                            this->set_diagonal( otherd->as_std(), d );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Maps a signed diagonal offset to an index in `contents()`.
                 * @param diag Signed diagonal offset (0 = main, <0 = sub, >0 = super).
                 * @param ind1 Output internal diagonal slot index.
                 * @return `true` if `ind1` falls within the currently allocated diagonal slots.
                 */
                virtual bool diag2internal( int diag, int& ind1 ) const {
                    ind1 = diag + static_cast<int>( _n_lower );
                    return ( ind1 >= 0
                             && static_cast<size_t>( ind1 )
                                    < _contents.size() );
                }

                /**
                 * @brief Returns the sorted offsets of all currently populated diagonals.
                 * @return Vector of populated diagonal offsets.
                 */
                virtual std::vector<int> diagonals() const override {
                    std::vector<int> diag;
                    if (this->is_zero()) {
                        return diag;
                    }
                    for (size_t ii = 0; ii < _contents.size(); ++ii) {
                        if (!_contents[ ii ].empty()) {
                            diag.push_back( static_cast<int>( ii )
                                            - static_cast<int>( _n_lower ) );
                        }
                    }
                    return diag;
                }

                /**
                 * @brief Dynamically casts a base `abstract_matrix` pointer to `band_diagonal_matrix`.
                 * @param in Base matrix pointer.
                 * @return Pointer to `band_diagonal_matrix`, or `nullptr` if types do not match.
                 */
                const band_diagonal_matrix<ELEMENTTYPE> *downcast(
                    const abstract_matrix<ELEMENTTYPE> *in ) const {
                    return dynamic_cast<
                        const band_diagonal_matrix<ELEMENTTYPE> *>( in );
                }

                /**
                 * @brief Tests approximate element-wise equality against `other`.
                 * @param other Matrix to compare against.
                 * @return `true` if dimensions and all elements agree within `1.0e-12`.
                 */
                virtual bool equals( const abstract_matrix<ELEMENTTYPE>&
                                         other ) const override {
                    if (rows() != other.rows()
                        || columns() != other.columns()) {
                        return false;
                    }
                    if (!is_this_subclass( other )) {
                        return abstract_matrix<ELEMENTTYPE>::equals( other );
                    }
                    const band_diagonal_matrix<ELEMENTTYPE> *b
                        = downcast( &other );
                    const size_t lbw = this->lower_bandwidth();
                    const size_t ubw = this->upper_bandwidth();
                    if (lbw != b->lower_bandwidth()
                        || ubw != b->upper_bandwidth()) {
                        return false;
                    }
                    for (int d = -static_cast<int>( lbw );
                         d <= static_cast<int>( ubw ); ++d) {
                        const size_t dsize = this->diagonal_size( d );
                        const bool has_a   = this->has_diagonal( d );
                        const bool has_b   = b->has_diagonal( d );
                        if (!has_a && !has_b) {
                            continue;
                        }
                        int ia = 0, ib = 0;
                        const bool ok_a = has_a && this->diag2internal( d, ia );
                        const bool ok_b = has_b && b->diag2internal( d, ib );
                        for (size_t k = 0; k < dsize; ++k) {
                            const ELEMENTTYPE va
                                = ( ok_a
                                    && k < this->internal(
                                               static_cast<size_t>( ia ) )
                                               .size() )
                                    ? this->internal(
                                          static_cast<size_t>( ia ), k )
                                    : _zero;
                            const ELEMENTTYPE vb
                                = ( ok_b
                                    && k < b->internal(
                                                static_cast<size_t>( ib ) )
                                               .size() )
                                    ? b->internal( static_cast<size_t>( ib ),
                                                   k )
                                    : _zero;
                            if (!NCPA::math::within( va, vb, 1.0e-12 )) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Creates a new empty 0x0 `band_diagonal_matrix`.
                 * @return Owning pointer to the new empty matrix.
                 */
                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>>
                    fresh_clone() const override {
                    return std::make_unique<
                        band_diagonal_matrix<ELEMENTTYPE>>();
                }

                /**
                 * @brief Returns a const reference to element `(row, col)`, or zero if outside the populated band.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @return Const reference to the element value.
                 */
                virtual const ELEMENTTYPE& get( size_t row,
                                                size_t col ) const override {
                    int ind1 = 0, ind2 = 0;
                    if (this->rowcol2internal( row, col, ind1, ind2 )
                        == diagonal_index_status_t::VALID) {
                        return this->internal( static_cast<size_t>( ind1 ),
                                               static_cast<size_t>( ind2 ) );
                    }
                    return _zero;
                }

                /**
                 * @brief Extracts column `column` as a `sparse_vector`.
                 * @param column Zero-based column index.
                 * @return Owning pointer to the column vector.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_column( size_t column ) const override {
                    auto v
                        = std::make_unique<sparse_vector<ELEMENTTYPE>>(
                            this->rows() );
                    if (this->is_zero() || column >= this->columns()) {
                        return v;
                    }
                    const std::ptrdiff_t c
                        = static_cast<std::ptrdiff_t>( column );
                    const size_t rmin = static_cast<size_t>(
                        std::max<std::ptrdiff_t>(
                            0, c - static_cast<std::ptrdiff_t>( _n_upper ) ) );
                    const size_t rmax = static_cast<size_t>(
                        std::min<std::ptrdiff_t>(
                            static_cast<std::ptrdiff_t>( this->rows() ),
                            c + static_cast<std::ptrdiff_t>( _n_lower ) + 1 ) );
                    int ind1 = 0, ind2 = 0;
                    for (size_t r = rmin; r < rmax; ++r) {
                        if (this->rowcol2internal( r, column, ind1, ind2 )
                            == diagonal_index_status_t::VALID) {
                            const ELEMENTTYPE& val
                                = this->internal( static_cast<size_t>( ind1 ),
                                                  static_cast<size_t>( ind2 ) );
                            if (!NCPA::constants::is_zero( val )) {
                                v->set( r, val );
                            }
                        }
                    }
                    return v;
                }

                /**
                 * @brief Extracts diagonal `offset` as a `dense_vector`.
                 * @param offset Diagonal offset (default 0 = main diagonal).
                 * @return Owning pointer to the diagonal vector.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    get_diagonal( int offset = 0 ) const override {
                    const size_t dsize = this->diagonal_size( offset );
                    std::vector<ELEMENTTYPE> diag( dsize, _zero );
                    if (this->has_diagonal( offset )) {
                        int ind1 = 0;
                        if (this->diag2internal( offset, ind1 )) {
                            const auto& src
                                = this->internal( static_cast<size_t>( ind1 ) );
                            const size_t n = std::min( dsize, src.size() );
                            std::copy_n( src.cbegin(), n, diag.begin() );
                        }
                    }
                    return std::make_unique<dense_vector<ELEMENTTYPE>>( diag );
                }

                /**
                 * @brief Extracts row `row` as a `sparse_vector`.
                 * @param row Zero-based row index.
                 * @return Owning pointer to the row vector.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>> get_row(
                    size_t row ) const override {
                    auto v
                        = std::make_unique<sparse_vector<ELEMENTTYPE>>(
                            this->columns() );
                    if (this->is_zero() || row >= this->rows()) {
                        return v;
                    }
                    const std::ptrdiff_t r
                        = static_cast<std::ptrdiff_t>( row );
                    const size_t cmin = static_cast<size_t>(
                        std::max<std::ptrdiff_t>(
                            0, r - static_cast<std::ptrdiff_t>( _n_lower ) ) );
                    const size_t cmax = static_cast<size_t>(
                        std::min<std::ptrdiff_t>(
                            static_cast<std::ptrdiff_t>( this->columns() ),
                            r + static_cast<std::ptrdiff_t>( _n_upper ) + 1 ) );
                    int ind1 = 0, ind2 = 0;
                    for (size_t c = cmin; c < cmax; ++c) {
                        if (this->rowcol2internal( row, c, ind1, ind2 )
                            == diagonal_index_status_t::VALID) {
                            const ELEMENTTYPE& val
                                = this->internal( static_cast<size_t>( ind1 ),
                                                  static_cast<size_t>( ind2 ) );
                            if (!NCPA::constants::is_zero( val )) {
                                v->set( c, val );
                            }
                        }
                    }
                    return v;
                }

                /**
                 * @brief Checks whether diagonal `diag` is allocated and non-empty.
                 * @param diag Signed diagonal offset.
                 * @return `true` if diagonal `diag` has stored entries.
                 */
                virtual bool has_diagonal( int diag ) const {
                    int idx = 0;
                    return ( this->diag2internal( diag, idx )
                             && !_contents[ static_cast<size_t>( idx ) ]
                                     .empty() );
                }

                /**
                 * @brief Returns the backend identifier `"NCPA band-diagonal matrix"`.
                 * @return Identifier string.
                 */
                virtual std::string id() const override {
                    return "NCPA band-diagonal matrix";
                }

                /**
                 * @brief Resizes and sets the matrix to an `nrows x ncols` identity matrix.
                 * @param nrows Number of rows.
                 * @param ncols Number of columns (must equal `nrows`).
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `nrows != ncols`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& identity(
                    size_t nrows, size_t ncols ) override {
                    if (nrows != ncols) {
                        throw std::invalid_argument(
                            "Identity matrix must be square!" );
                    }
                    this->clear().resize( nrows, ncols );
                    if (nrows > 0) {
                        _contents[ 0 ].assign(
                            nrows, NCPA::math::one<ELEMENTTYPE>() );
                    }
                    return *this;
                }

                /**
                 * @brief Returns a mutable reference to internal diagonal vector `ind1`.
                 * @param ind1 Internal diagonal slot index.
                 * @return Reference to the diagonal element vector.
                 */
                virtual std::vector<ELEMENTTYPE>& internal( size_t ind1 ) {
                    return _contents.at( ind1 );
                }

                /**
                 * @brief Returns a const reference to internal diagonal vector `ind1`.
                 * @param ind1 Internal diagonal slot index.
                 * @return Const reference to the diagonal element vector.
                 */
                virtual const std::vector<ELEMENTTYPE>& internal(
                    size_t ind1 ) const {
                    return _contents.at( ind1 );
                }

                /**
                 * @brief Returns a mutable reference to internal element `(ind1, ind2)`.
                 * @param ind1 Internal diagonal slot index.
                 * @param ind2 Position along the diagonal.
                 * @return Reference to the stored element.
                 */
                virtual ELEMENTTYPE& internal( size_t ind1, size_t ind2 ) {
                    return _contents.at( ind1 )[ ind2 ];
                }

                /**
                 * @brief Returns a const reference to internal element `(ind1, ind2)`.
                 * @param ind1 Internal diagonal slot index.
                 * @param ind2 Position along the diagonal.
                 * @return Const reference to the stored element.
                 */
                virtual const ELEMENTTYPE& internal( size_t ind1,
                                                     size_t ind2 ) const {
                    return _contents.at( ind1 ).at( ind2 );
                }

                /**
                 * @brief Converts internal diagonal coordinates `(ind1, ind2)` to `(row, col)`.
                 * @param ind1 Internal diagonal slot index.
                 * @param ind2 Position along the diagonal.
                 * @param row Output row index.
                 * @param col Output column index.
                 * @return Validation status indicating whether `(ind1, ind2)` is valid and populated.
                 */
                virtual diagonal_index_status_t internal2rowcol(
                    const size_t& ind1, const size_t& ind2, int& row,
                    int& col ) const {
                    const int diag
                        = static_cast<int>( ind1 )
                        - static_cast<int>( _n_lower );
                    row = static_cast<int>( ind2 ) - std::min( diag, 0 );
                    col = static_cast<int>( ind2 ) + std::max( diag, 0 );
                    if (ind1 >= _contents.size() || row < 0 || col < 0
                        || static_cast<size_t>( row ) >= _nrows
                        || static_cast<size_t>( col ) >= _ncols) {
                        return diagonal_index_status_t::INVALID;
                    } else if (ind2 >= _contents[ ind1 ].size()) {
                        return diagonal_index_status_t::VALID_BUT_NOT_DEFINED;
                    } else {
                        return diagonal_index_status_t::VALID;
                    }
                }

                /**
                 * @brief Reports that this backend uses band-diagonal storage.
                 * @return Always `true`.
                 */
                virtual bool is_band_diagonal() const override { return true; }

                /**
                 * @brief Checks whether both lower and upper bandwidths are zero.
                 * @return `true` if diagonal.
                 */
                virtual bool is_diagonal() const override {
                    return this->lower_bandwidth() == 0
                        && this->upper_bandwidth() == 0;
                }

                /**
                 * @brief Checks whether the matrix equals the identity matrix within `1.0e-12`.
                 * @return `true` if non-empty, square, diagonal, and all main diagonal entries are ~1.
                 */
                virtual bool is_identity() const override {
                    if (this->is_empty() || !this->is_square()
                        || !this->is_diagonal()) {
                        return false;
                    }
                    if (_n_lower >= _contents.size()) {
                        return false;
                    }
                    const auto& main_diag = _contents[ _n_lower ];
                    if (main_diag.size() != this->rows()) {
                        return false;
                    }
                    const ELEMENTTYPE one = NCPA::math::one<ELEMENTTYPE>();
                    for (const auto& elem : main_diag) {
                        if (!NCPA::math::within( elem, one, 1.0e-12 )) {
                            return false;
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether the matrix has no nonzero superdiagonals.
                 * @return `true` if empty or `upper_bandwidth() == 0`.
                 */
                virtual bool is_lower_triangular() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    return this->upper_bandwidth() == 0;
                }

                /**
                 * @brief Checks whether `b` is a `band_diagonal_matrix<ELEMENTTYPE>`.
                 * @param b Matrix to test.
                 * @return `true` if `b` is a `band_diagonal_matrix<ELEMENTTYPE>`.
                 */
                virtual bool is_this_subclass(
                    const abstract_matrix<ELEMENTTYPE>& b ) const override {
                    return dynamic_cast<
                               const band_diagonal_matrix<ELEMENTTYPE> *>(
                               &b )
                        != nullptr;
                }

                /**
                 * @brief Checks whether both lower and upper bandwidths are at most 1.
                 * @return `true` if tridiagonal.
                 */
                virtual bool is_tridiagonal() const override {
                    return this->lower_bandwidth() <= 1
                        && this->upper_bandwidth() <= 1;
                }

                /**
                 * @brief Checks whether the matrix has no nonzero subdiagonals.
                 * @return `true` if empty or `lower_bandwidth() == 0`.
                 */
                virtual bool is_upper_triangular() const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    return this->lower_bandwidth() == 0;
                }

                /**
                 * @brief Checks whether all stored entries have magnitude `<= tol`.
                 * @param tol Zero tolerance (default `1.0e-12`).
                 * @return `true` if empty or all entries are within `tol` of zero.
                 */
                virtual bool is_zero( double tol = 1.0e-12 ) const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    for (const auto& diag : _contents) {
                        for (const auto& elem : diag) {
                            if (std::abs( elem ) > tol) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether element `(r, c)` has magnitude `<= tol`.
                 * @param r Zero-based row index.
                 * @param c Zero-based column index.
                 * @param tol Zero tolerance (default `1.0e-12`).
                 * @return `true` if `|A(r, c)| <= tol`.
                 */
                virtual bool is_zero( size_t r, size_t c,
                                      double tol = 1.0e-12 ) const override {
                    if (this->is_empty()) {
                        return true;
                    }
                    return std::abs( this->get( r, c ) ) <= tol;
                }

                /**
                 * @brief Computes the left vector-matrix product \f$ \mathbf{x}^T A \f$ exploiting band structure.
                 * @param x Left-hand vector of length `rows()`.
                 * @return Owning pointer to the resulting `dense_vector` of length `columns()`.
                 * @throws std::invalid_argument If `rows() != x.size()`.
                 */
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
                    auto b = std::make_unique<dense_vector<ELEMENTTYPE>>(
                        this->columns() );
                    if (this->is_empty() || this->is_zero()) {
                        return b;
                    }
                    auto *b_data = b->data();
                    if (const auto *xd
                        = dynamic_cast<const dense_vector<ELEMENTTYPE> *>(
                            &x )) {
                        const auto *x_data = xd->data();
                        for (size_t ind1 = 0; ind1 < _contents.size();
                             ++ind1) {
                            const auto& diag = _contents[ ind1 ];
                            if (diag.empty()) {
                                continue;
                            }
                            const int d
                                = static_cast<int>( ind1 )
                                - static_cast<int>( _n_lower );
                            const size_t r0
                                = ( d < 0 ) ? static_cast<size_t>( -d ) : 0;
                            const size_t c0
                                = ( d > 0 ) ? static_cast<size_t>( d ) : 0;
                            const size_t len
                                = std::min( diag.size(),
                                            this->diagonal_size( d ) );
                            for (size_t k = 0; k < len; ++k) {
                                b_data[ c0 + k ] += x_data[ r0 + k ] * diag[ k ];
                            }
                        }
                    } else {
                        for (size_t ind1 = 0; ind1 < _contents.size();
                             ++ind1) {
                            const auto& diag = _contents[ ind1 ];
                            if (diag.empty()) {
                                continue;
                            }
                            const int d
                                = static_cast<int>( ind1 )
                                - static_cast<int>( _n_lower );
                            const size_t r0
                                = ( d < 0 ) ? static_cast<size_t>( -d ) : 0;
                            const size_t c0
                                = ( d > 0 ) ? static_cast<size_t>( d ) : 0;
                            const size_t len
                                = std::min( diag.size(),
                                            this->diagonal_size( d ) );
                            for (size_t k = 0; k < len; ++k) {
                                b_data[ c0 + k ] += x.get( r0 + k ) * diag[ k ];
                            }
                        }
                    }
                    return b;
                }

                /**
                 * @brief Returns the actual lower bandwidth (furthest nonzero subdiagonal distance).
                 * @return Lower bandwidth.
                 */
                virtual size_t lower_bandwidth() const override {
                    for (size_t i = 0;
                         i < _n_lower && i < _contents.size(); ++i) {
                        for (const auto& elem : _contents[ i ]) {
                            if (!NCPA::constants::is_zero( elem )) {
                                return _n_lower - i;
                            }
                        }
                    }
                    return 0;
                }

                /**
                 * @brief Computes the matrix-matrix product `(*this) * other`, preserving band storage when both operands are band-diagonal.
                 * @param other Right-hand matrix operand.
                 * @return Owning pointer to the product matrix.
                 * @throws std::invalid_argument If `columns() != other.rows()`.
                 */
                virtual std::unique_ptr<abstract_matrix<ELEMENTTYPE>> multiply(
                    const abstract_matrix<ELEMENTTYPE>& other )
                    const override {
                    this->check_size_for_mult( other );
                    const band_diagonal_matrix<ELEMENTTYPE> *b
                        = downcast( &other );
                    if (!b) {
                        NCPA_DEBUG << "Matrix subclasses do not match, using "
                                      "generic multiplication"
                                   << std::endl;
                        return abstract_matrix<ELEMENTTYPE>::multiply( other );
                    }

                    auto product
                        = std::make_unique<band_diagonal_matrix<ELEMENTTYPE>>(
                            this->rows(), b->columns(), 0, 0 );
                    if (this->is_empty() || b->is_empty() || this->is_zero()
                        || b->is_zero()) {
                        return product;
                    }
                    if (this->is_diagonal() && b->is_diagonal()) {
                        _do_diagonal_multiply( *this, *b, *product );
                    } else {
                        _do_band_diagonal_multiply( *this, *b, *product );
                    }
                    return product;
                }

                /**
                 * @brief Resizes the matrix to `r x c`, resizing populated diagonals to their new lengths.
                 * @param r New row count.
                 * @param c New column count.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& resize(
                    size_t r, size_t c ) override {
                    if (_contents.empty()) {
                        _nrows   = r;
                        _ncols   = c;
                        _n_lower = 0;
                        _n_upper = 0;
                        _prep_diagonals();
                    } else {
                        for (size_t ind1 = 0; ind1 < _contents.size();
                             ++ind1) {
                            if (!_contents[ ind1 ].empty()) {
                                const int offset
                                    = static_cast<int>( ind1 )
                                    - static_cast<int>( _n_lower );
                                const size_t new_len
                                    = matrix_diagonal_size( r, c, offset );
                                _contents[ ind1 ].resize( new_len, _zero );
                            }
                        }
                        _nrows = r;
                        _ncols = c;
                    }
                    return *this;
                }

                /**
                 * @brief Computes the right matrix-vector product \f$ A \mathbf{x} \f$ exploiting band structure.
                 * @param x Right-hand vector of length `columns()`.
                 * @return Owning pointer to the resulting `dense_vector` of length `rows()`.
                 * @throws std::invalid_argument If `columns() != x.size()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    right_multiply( const abstract_vector<ELEMENTTYPE>& x )
                        const override {
                    if (columns() != x.size()) {
                        std::ostringstream oss;
                        oss << "Size mismatch in matrix-vector "
                               "multiplication: "
                            << columns() << " columns in matrix vs "
                            << x.size() << " elements in vector";
                        throw std::invalid_argument( oss.str() );
                    }
                    NCPA_DEBUG << "Using band_diagonal_matrix.right_multiply()"
                               << std::endl;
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
                        for (size_t ind1 = 0; ind1 < _contents.size();
                             ++ind1) {
                            const auto& diag = _contents[ ind1 ];
                            if (diag.empty()) {
                                continue;
                            }
                            const int d
                                = static_cast<int>( ind1 )
                                - static_cast<int>( _n_lower );
                            const size_t r0
                                = ( d < 0 ) ? static_cast<size_t>( -d ) : 0;
                            const size_t c0
                                = ( d > 0 ) ? static_cast<size_t>( d ) : 0;
                            const size_t len
                                = std::min( diag.size(),
                                            this->diagonal_size( d ) );
                            for (size_t k = 0; k < len; ++k) {
                                b_data[ r0 + k ] += diag[ k ] * x_data[ c0 + k ];
                            }
                        }
                    } else {
                        for (size_t ind1 = 0; ind1 < _contents.size();
                             ++ind1) {
                            const auto& diag = _contents[ ind1 ];
                            if (diag.empty()) {
                                continue;
                            }
                            const int d
                                = static_cast<int>( ind1 )
                                - static_cast<int>( _n_lower );
                            const size_t r0
                                = ( d < 0 ) ? static_cast<size_t>( -d ) : 0;
                            const size_t c0
                                = ( d > 0 ) ? static_cast<size_t>( d ) : 0;
                            const size_t len
                                = std::min( diag.size(),
                                            this->diagonal_size( d ) );
                            for (size_t k = 0; k < len; ++k) {
                                b_data[ r0 + k ] += diag[ k ] * x.get( c0 + k );
                            }
                        }
                    }
                    return b;
                }

                /**
                 * @brief Checks whether `row` is within `[0, rows())`.
                 * @param row Zero-based row index.
                 * @return `true` if `row < rows()`.
                 */
                virtual bool row_in_range( size_t row ) const {
                    return ( row < _nrows );
                }

                /**
                 * @brief Maps a `(row, col)` matrix coordinate to internal diagonal indices `(ind1, ind2)`.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @param ind1 Output internal diagonal slot index.
                 * @param ind2 Output position along the diagonal.
                 * @return Validation status indicating whether the coordinate is in band and populated.
                 */
                virtual diagonal_index_status_t rowcol2internal(
                    const size_t& row, const size_t& col, int& ind1,
                    int& ind2 ) const {
                    const int diag
                        = static_cast<int>( col ) - static_cast<int>( row );
                    ind1 = diag + static_cast<int>( _n_lower );
                    ind2 = static_cast<int>( row ) + std::min( 0, diag );
                    if (ind1 < 0
                        || static_cast<size_t>( ind1 ) >= _contents.size()
                        || row >= _nrows || col >= _ncols) {
                        return diagonal_index_status_t::INVALID;
                    } else if (ind2 < 0
                               || static_cast<size_t>( ind2 )
                                      >= _contents[ static_cast<size_t>( ind1 ) ]
                                             .size()) {
                        return diagonal_index_status_t::VALID_BUT_NOT_DEFINED;
                    } else {
                        return diagonal_index_status_t::VALID;
                    }
                }

                /**
                 * @brief Returns the number of rows.
                 * @return Row count.
                 */
                virtual size_t rows() const override { return _nrows; }

                /**
                 * @brief Scales populated entries element-wise by `b` in place.
                 * @param b Matrix of element-wise multipliers.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If matrix dimensions differ.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& scale(
                    const abstract_matrix<ELEMENTTYPE>& b ) override {
                    this->check_size( b );
                    int r = 0, c = 0;
                    for (size_t ind1 = 0; ind1 < _contents.size(); ++ind1) {
                        for (size_t ind2 = 0; ind2 < _contents[ ind1 ].size();
                             ++ind2) {
                            if (internal2rowcol( ind1, ind2, r, c )
                                == diagonal_index_status_t::VALID) {
                                _contents[ ind1 ][ ind2 ]
                                    *= b.get( static_cast<size_t>( r ),
                                              static_cast<size_t>( c ) );
                            }
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Scales all stored entries by scalar `val` in place.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    for (auto& diag : _contents) {
                        for (auto& elem : diag) {
                            elem *= val;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Directly sets internal diagonal element `(ind1, ind2)` to `val`.
                 * @param ind1 Internal diagonal slot index.
                 * @param ind2 Position along the diagonal.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 * @throws std::range_error If `ind1` is outside the allocated diagonal slots.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_internal(
                    size_t ind1, size_t ind2, ELEMENTTYPE val ) {
                    if (ind1 >= _contents.size()) {
                        std::ostringstream oss;
                        oss << "Requested internal index " << ind1
                            << " out of range for bandwidth "
                            << this->bandwidth();
                        throw std::range_error( oss.str() );
                    }
                    if (ind2 >= _contents[ ind1 ].size()) {
                        _contents[ ind1 ].resize( ind2 + 1, _zero );
                    }
                    _contents[ ind1 ][ ind2 ] = val;
                    return *this;
                }

                /**
                 * @brief Sets element `(row, col)` to `val`, expanding the band dynamically if needed.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the matrix is empty.
                 * @throws std::range_error If `(row, col)` is out of matrix bounds.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set(
                    size_t row, size_t col, ELEMENTTYPE val ) override {
                    this->check_size( row, col );
                    int ind1 = 0, ind2 = 0;
                    while (rowcol2internal( row, col, ind1, ind2 )
                           == diagonal_index_status_t::INVALID) {
                        if (ind1 < 0) {
                            this->_add_subdiagonal(
                                static_cast<size_t>( -ind1 ) );
                        } else {
                            this->_add_superdiagonal(
                                static_cast<size_t>( ind1 )
                                - _contents.size() + 1 );
                        }
                    }
                    auto& diag = _contents[ static_cast<size_t>( ind1 ) ];
                    const size_t dsize = this->diagonal_size(
                        static_cast<int>( col ) - static_cast<int>( row ) );
                    if (diag.size() < dsize) {
                        diag.resize( dsize, _zero );
                    }
                    diag[ static_cast<size_t>( ind2 ) ] = val;
                    return *this;
                }

                /**
                 * @brief Assigns `val` to every element across all currently allocated diagonals.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set(
                    ELEMENTTYPE val ) override {
                    for (size_t ind1 = 0; ind1 < _contents.size(); ++ind1) {
                        const int offset
                            = static_cast<int>( ind1 )
                            - static_cast<int>( _n_lower );
                        _contents[ ind1 ].assign(
                            this->diagonal_size( offset ), val );
                    }
                    return *this;
                }

                /**
                 * @brief Sets selected in-band rows of `column` from raw arrays.
                 * @param column Zero-based column index.
                 * @param nvals Number of entries to set.
                 * @param row_inds Array of row indices (must lie within the allocated band).
                 * @param vals Array of values.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If any `(row_inds[i], column)` is outside the band.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_column(
                    size_t column, size_t nvals, const size_t *row_inds,
                    const ELEMENTTYPE *vals ) override {
                    for (size_t i = 0; i < nvals; ++i) {
                        this->set_safe( row_inds[ i ], column, vals[ i ] );
                    }
                    return *this;
                }

                /**
                 * @brief Sets column `col` from a vector matching either its band height or full row count.
                 * @param col Zero-based column index.
                 * @param vals Values to assign.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `vals.size()` matches neither band size nor `rows()`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_column(
                    size_t col,
                    const std::vector<ELEMENTTYPE>& vals ) override {
                    const std::vector<size_t> inds
                        = this->band_row_indices( col );
                    if (vals.size() == inds.size()) {
                        return dynamic_cast<
                            band_diagonal_matrix<ELEMENTTYPE>&>(
                            this->set_column( col, inds, vals ) );
                    }
                    if (vals.size() == rows()) {
                        std::vector<size_t> all_inds( vals.size() );
                        std::iota( all_inds.begin(), all_inds.end(),
                                   size_t { 0 } );
                        return dynamic_cast<
                            band_diagonal_matrix<ELEMENTTYPE>&>(
                            this->set_column( col, all_inds, vals ) );
                    }
                    throw std::invalid_argument(
                        "Value vector size matches neither band size for "
                        "column nor number of rows" );
                }

                /**
                 * @brief Sets all in-band entries of column `col` to `val`.
                 * @param col Zero-based column index.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_column(
                    size_t col, ELEMENTTYPE val ) override {
                    const std::vector<size_t> inds
                        = this->band_row_indices( col );
                    return dynamic_cast<band_diagonal_matrix<ELEMENTTYPE>&>(
                        this->set_column(
                            col, inds,
                            std::vector<ELEMENTTYPE>( inds.size(), val ) ) );
                }

                /**
                 * @brief Sets entries along diagonal `offset` from a raw array, expanding the band if necessary.
                 * @param nvals Number of values to copy.
                 * @param vals Pointer to source array.
                 * @param offset Signed diagonal offset (default 0 = main diagonal).
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `nvals` exceeds the length of diagonal `offset`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_diagonal(
                    size_t nvals, const ELEMENTTYPE *vals,
                    int offset = 0 ) override {
                    const size_t dsize = this->diagonal_size( offset );
                    if (nvals > dsize) {
                        throw std::out_of_range(
                            "Too many values for requested diagonal" );
                    }
                    if (offset > static_cast<int>( _n_upper )) {
                        this->_add_superdiagonal(
                            static_cast<size_t>( offset ) - _n_upper );
                    }
                    if (-offset > static_cast<int>( _n_lower )) {
                        this->_add_subdiagonal(
                            static_cast<size_t>( -offset ) - _n_lower );
                    }
                    const size_t ind1 = static_cast<size_t>(
                        static_cast<int>( _n_lower ) + offset );
                    if (_contents[ ind1 ].size() < dsize) {
                        _contents[ ind1 ].resize( dsize, _zero );
                    }
                    std::copy_n( vals, nvals, _contents[ ind1 ].begin() );
                    return *this;
                }

                /**
                 * @brief Sets selected in-band columns of `row` from raw arrays.
                 * @param row Zero-based row index.
                 * @param nvals Number of entries to set.
                 * @param column_inds Array of column indices (must lie within the allocated band).
                 * @param vals Array of values.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If any `(row, column_inds[i])` is outside the band.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_row(
                    size_t row, size_t nvals, const size_t *column_inds,
                    const ELEMENTTYPE *vals ) override {
                    for (size_t i = 0; i < nvals; ++i) {
                        this->set_safe( row, column_inds[ i ], vals[ i ] );
                    }
                    return *this;
                }

                /**
                 * @brief Sets row `row` from a vector matching either its band width or full column count.
                 * @param row Zero-based row index.
                 * @param vals Values to assign.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `vals.size()` matches neither band size nor `columns()`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_row(
                    size_t row,
                    const std::vector<ELEMENTTYPE>& vals ) override {
                    const std::vector<size_t> inds
                        = this->band_column_indices( row );
                    if (vals.size() == inds.size()) {
                        return dynamic_cast<
                            band_diagonal_matrix<ELEMENTTYPE>&>(
                            this->set_row( row, inds, vals ) );
                    }
                    if (vals.size() == columns()) {
                        std::vector<size_t> all_inds( vals.size() );
                        std::iota( all_inds.begin(), all_inds.end(),
                                   size_t { 0 } );
                        return dynamic_cast<
                            band_diagonal_matrix<ELEMENTTYPE>&>(
                            this->set_row( row, all_inds, vals ) );
                    }
                    throw std::invalid_argument(
                        "Value vector size matches neither band size for row "
                        "nor number of columns" );
                }

                /**
                 * @brief Sets all in-band entries of row `row` to `val`.
                 * @param row Zero-based row index.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_row(
                    size_t row, ELEMENTTYPE val ) override {
                    const std::vector<size_t> inds
                        = this->band_column_indices( row );
                    return dynamic_cast<band_diagonal_matrix<ELEMENTTYPE>&>(
                        this->set_row(
                            row, inds,
                            std::vector<ELEMENTTYPE>( inds.size(), val ) ) );
                }

                /**
                 * @brief Sets element `(row, col)` to `val` only if it already falls within the allocated band.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `(row, col)` lies outside the allocated band.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& set_safe(
                    size_t row, size_t col, ELEMENTTYPE val ) {
                    this->check_size( row, col );
                    int ind1 = 0, ind2 = 0;
                    if (rowcol2internal( row, col, ind1, ind2 )
                        != diagonal_index_status_t::INVALID) {
                        return this->set( row, col, val );
                    }
                    std::ostringstream oss;
                    oss << "Element [" << row << ", " << col
                        << "] is out of band.";
                    throw std::out_of_range( oss.str() );
                }

                /**
                 * @brief Unsupported operation for band-diagonal matrices (always throws).
                 * @return Never returns.
                 * @throws std::logic_error Always thrown because swapping columns destroys band structure.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& swap_columns(
                    size_t, size_t ) override {
                    throw std::logic_error(
                        "Cannot swap columns of a band-diagonal matrix!" );
                }

                /**
                 * @brief Unsupported operation for band-diagonal matrices (always throws).
                 * @return Never returns.
                 * @throws std::logic_error Always thrown because swapping rows destroys band structure.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& swap_rows(
                    size_t, size_t ) override {
                    throw std::logic_error(
                        "Cannot swap rows of a band-diagonal matrix!" );
                }

                /**
                 * @brief Transposes the band-diagonal matrix in place by reversing its stored diagonals.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& transpose()
                    override {
                    std::reverse( _contents.begin(), _contents.end() );
                    std::swap( _n_lower, _n_upper );
                    std::swap( _nrows, _ncols );
                    return *this;
                }

                /**
                 * @brief Returns the actual upper bandwidth (furthest nonzero superdiagonal distance).
                 * @return Upper bandwidth.
                 */
                virtual size_t upper_bandwidth() const override {
                    for (size_t i = _n_upper; i > 0; --i) {
                        const size_t idx = _n_lower + i;
                        if (idx < _contents.size()) {
                            for (const auto& elem : _contents[ idx ]) {
                                if (!NCPA::constants::is_zero( elem )) {
                                    return i;
                                }
                            }
                        }
                    }
                    return 0;
                }

                /**
                 * @brief Zeroes all elements and collapses allocated bandwidths while preserving row and column counts.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& zero() override {
                    _n_lower = 0;
                    _n_upper = 0;
                    _contents.clear();
                    _contents.resize( 1 );
                    return *this;
                }

                /**
                 * @brief Sets element `(row, col)` to zero if it lies within a populated diagonal.
                 * @param row Zero-based row index.
                 * @param col Zero-based column index.
                 * @return Reference to `*this`.
                 */
                virtual band_diagonal_matrix<ELEMENTTYPE>& zero(
                    size_t row, size_t col ) override {
                    this->check_size( row, col );
                    int ind1 = 0, ind2 = 0;
                    if (rowcol2internal( row, col, ind1, ind2 )
                        == diagonal_index_status_t::VALID) {
                        _contents[ static_cast<size_t>( ind1 ) ]
                                 [ static_cast<size_t>( ind2 ) ]
                            = _zero;
                    }
                    return *this;
                }

            protected:
                size_t _nrows, _ncols, _n_lower, _n_upper;

                std::vector<std::vector<ELEMENTTYPE>> _contents;

                const ELEMENTTYPE _zero = NCPA::math::zero<ELEMENTTYPE>();

                void _prep_diagonals() {
                    _contents.clear();
                    _contents.resize( _n_lower + _n_upper + 1 );
                }

                void _add_subdiagonal( size_t n = 1 ) {
                    if (n == 0) {
                        return;
                    }
                    const bool was_empty = _contents.empty();
                    _contents.insert( _contents.cbegin(), n,
                                      std::vector<ELEMENTTYPE>() );
                    if (was_empty) {
                        --n;
                    }
                    _n_lower += n;
                }

                void _add_superdiagonal( size_t n = 1 ) {
                    if (n == 0) {
                        return;
                    }
                    const bool was_empty = _contents.empty();
                    _contents.insert( _contents.end(), n,
                                      std::vector<ELEMENTTYPE>() );
                    if (was_empty) {
                        --n;
                    }
                    _n_upper += n;
                }

                size_t _min_ind2( size_t ) const { return 0; }

                size_t _max_ind2( size_t ind1 ) const {
                    return this->diagonal_size(
                        static_cast<int>( ind1 )
                        - static_cast<int>( _n_lower ) );
                }

                static void _do_band_diagonal_multiply(
                    const band_diagonal_matrix<ELEMENTTYPE>& a,
                    const band_diagonal_matrix<ELEMENTTYPE>& b,
                    band_diagonal_matrix<ELEMENTTYPE>& product ) {
                    const std::ptrdiff_t prows
                        = static_cast<std::ptrdiff_t>( product.rows() );
                    const std::ptrdiff_t pcols
                        = static_cast<std::ptrdiff_t>( product.columns() );
                    const std::ptrdiff_t acols
                        = static_cast<std::ptrdiff_t>( a.columns() );
                    const std::ptrdiff_t albw
                        = static_cast<std::ptrdiff_t>( a.lower_bandwidth() );
                    const std::ptrdiff_t aubw
                        = static_cast<std::ptrdiff_t>( a.upper_bandwidth() );
                    const std::ptrdiff_t blbw
                        = static_cast<std::ptrdiff_t>( b.lower_bandwidth() );
                    const std::ptrdiff_t bubw
                        = static_cast<std::ptrdiff_t>( b.upper_bandwidth() );
                    const std::ptrdiff_t newlowbw = albw + blbw;
                    const std::ptrdiff_t newupbw  = aubw + bubw;
                    const ELEMENTTYPE z0          = NCPA::math::zero<ELEMENTTYPE>();

                    size_t counter = 0;
                    for (std::ptrdiff_t r = 0; r < prows; ++r) {
                        const std::ptrdiff_t cmin
                            = std::max<std::ptrdiff_t>( 0, r - newlowbw );
                        const std::ptrdiff_t cmax
                            = std::min<std::ptrdiff_t>( pcols - 1,
                                                         r + newupbw );
                        const std::ptrdiff_t min_k_a
                            = std::max<std::ptrdiff_t>( 0, r - albw );
                        const std::ptrdiff_t max_k_a
                            = std::min<std::ptrdiff_t>( acols - 1, r + aubw );
                        for (std::ptrdiff_t c = cmin; c <= cmax; ++c) {
                            const std::ptrdiff_t min_k_b
                                = std::max<std::ptrdiff_t>( 0, c - bubw );
                            const std::ptrdiff_t max_k_b
                                = std::min<std::ptrdiff_t>( acols - 1,
                                                             c + blbw );
                            const std::ptrdiff_t min_k
                                = std::max( min_k_a, min_k_b );
                            const std::ptrdiff_t max_k
                                = std::min( max_k_a, max_k_b );
                            ELEMENTTYPE acc = z0;
                            bool nonzero    = false;
                            for (std::ptrdiff_t k = min_k; k <= max_k; ++k) {
                                if (a.has_diagonal(
                                        static_cast<int>( k - r ) )
                                    && b.has_diagonal(
                                        static_cast<int>( c - k ) )) {
                                    acc += a.get( static_cast<size_t>( r ),
                                                  static_cast<size_t>( k ) )
                                         * b.get( static_cast<size_t>( k ),
                                                  static_cast<size_t>( c ) );
                                    nonzero = true;
                                    ++counter;
                                }
                            }
                            if (nonzero && !NCPA::constants::is_zero( acc )) {
                                product.set( static_cast<size_t>( r ),
                                             static_cast<size_t>( c ), acc );
                            }
                        }
                    }
                    NCPA_DEBUG << "Product of " << a.rows() << "x"
                               << a.columns() << " and " << b.rows() << "x"
                               << b.columns() << " matrices took " << counter
                               << " operations." << std::endl;
                }

                static void _do_diagonal_multiply(
                    const band_diagonal_matrix<ELEMENTTYPE>& a,
                    const band_diagonal_matrix<ELEMENTTYPE>& b,
                    band_diagonal_matrix<ELEMENTTYPE>& product ) {
                    product.clear().resize( a.rows(), b.columns() );
                    const size_t nd = std::min(
                        { a.rows(), a.columns(), b.columns() } );
                    for (size_t i = 0; i < nd; ++i) {
                        const ELEMENTTYPE val = a.get( i, i ) * b.get( i, i );
                        if (!NCPA::constants::is_zero( val )) {
                            product.set( i, i, val );
                        }
                    }
                }
        };

    }  // namespace linear
}  // namespace NCPA

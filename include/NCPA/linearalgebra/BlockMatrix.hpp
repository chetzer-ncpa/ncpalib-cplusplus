#pragma once

/**
 * @file BlockMatrix.hpp
 * @brief Value-semantics block-matrix wrapper deriving from `Matrix<T>` and
 *        backed by `block_matrix<T>`.
 *
 * Because `BlockMatrix<T>` inherits from `Matrix<T>` and stores a
 * `block_matrix<T>` in `Matrix<T>::_ptr`, it can be used both through the
 * block-specific API (`get_block`, `set_block`, `block_rows`,
 * `is_block_tridiagonal`, etc.) and polymorphically wherever a `Matrix<T>` is
 * accepted without slicing or null-pointer hazards.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * BlockMatrix<double> B( matrix_t::BAND_DIAGONAL );
 * B.resize( 3, 3, 4, 4 ).identity();
 * Matrix<double>& as_mat = B;
 * @endcode
 */

#include "NCPA/exceptions.hpp"
#include "NCPA/linearalgebra/block_matrix.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/functions.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace linear {

        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class BlockMatrix<ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Matrix<ELEMENTTYPE> {
            public:
                using Matrix<ELEMENTTYPE>::get;
                using Matrix<ELEMENTTYPE>::inverse;
                using Matrix<ELEMENTTYPE>::invert;
                using Matrix<ELEMENTTYPE>::is_column_matrix;
                using Matrix<ELEMENTTYPE>::is_row_matrix;
                using Matrix<ELEMENTTYPE>::lu;
                using Matrix<ELEMENTTYPE>::lu_decompose;
                using Matrix<ELEMENTTYPE>::set_row;
                using Matrix<ELEMENTTYPE>::set_column;
                using Matrix<ELEMENTTYPE>::set_diagonal;
                using Matrix<ELEMENTTYPE>::identity;
                using Matrix<ELEMENTTYPE>::resize;
                using Matrix<ELEMENTTYPE>::add;
                using Matrix<ELEMENTTYPE>::subtract;
                using Matrix<ELEMENTTYPE>::scale;
                using Matrix<ELEMENTTYPE>::zero;
                using Matrix<ELEMENTTYPE>::equals;
                using Matrix<ELEMENTTYPE>::like;

                BlockMatrix() :
                    BlockMatrix<ELEMENTTYPE>( matrix_t::INVALID ) {}

                explicit BlockMatrix( matrix_t mattype ) :
                    Matrix<ELEMENTTYPE>(
                        std::make_unique<block_matrix<ELEMENTTYPE>>(
                            mattype ) ) {}

                BlockMatrix( size_t rows_of_blocks, size_t cols_of_blocks,
                             size_t rows_per_block, size_t cols_per_block,
                             matrix_t mattype = matrix_t::DENSE ) :
                    Matrix<ELEMENTTYPE>(
                        std::make_unique<block_matrix<ELEMENTTYPE>>(
                            rows_of_blocks, cols_of_blocks, rows_per_block,
                            cols_per_block, mattype ) ) {}

                BlockMatrix( const block_matrix<ELEMENTTYPE>& mat ) :
                    Matrix<ELEMENTTYPE>( mat.clone() ) {}

                BlockMatrix( const BlockMatrix<ELEMENTTYPE>& other ) :
                    Matrix<ELEMENTTYPE>( other ) {
                    if (!this->_ptr) {
                        this->_ptr = std::make_unique<
                            block_matrix<ELEMENTTYPE>>( matrix_t::INVALID );
                    }
                }

                BlockMatrix( BlockMatrix<ELEMENTTYPE>&& source ) noexcept :
                    Matrix<ELEMENTTYPE>(
                        std::make_unique<block_matrix<ELEMENTTYPE>>(
                            matrix_t::INVALID ) ) {
                    swap( *this, source );
                }

                virtual ~BlockMatrix() = default;

                friend void swap( BlockMatrix<ELEMENTTYPE>& a,
                                  BlockMatrix<ELEMENTTYPE>& b ) noexcept {
                    swap( static_cast<Matrix<ELEMENTTYPE>&>( a ),
                          static_cast<Matrix<ELEMENTTYPE>&>( b ) );
                }

                BlockMatrix<ELEMENTTYPE>& operator=(
                    BlockMatrix<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                virtual std::unique_ptr<Matrix<ELEMENTTYPE>> clone()
                    const override {
                    return std::make_unique<BlockMatrix<ELEMENTTYPE>>( *this );
                }

                virtual explicit operator bool() const override {
                    const auto *bp = _bptr();
                    return ( bp != nullptr && bp->is_initialized() );
                }

                virtual void check() const override {
                    if (!*this) {
                        throw std::logic_error(
                            "BlockMatrix: Matrix has not been initialized!" );
                    }
                }

                virtual size_t block_rows() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->block_rows() : 0 );
                }

                virtual size_t block_columns() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->block_columns() : 0 );
                }

                virtual size_t rows_per_block() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->rows_per_block() : 0 );
                }

                virtual size_t columns_per_block() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->columns_per_block() : 0 );
                }

                virtual matrix_t block_type() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->block_type() : matrix_t::INVALID );
                }

                virtual BlockMatrix<ELEMENTTYPE>& block_type(
                    matrix_t newtype ) {
                    _ensure_bptr()->block_type( newtype );
                    this->_clear_cache();
                    return *this;
                }

                virtual Matrix<ELEMENTTYPE>& get_block( size_t row,
                                                        size_t col ) {
                    this->check();
                    this->_clear_cache();
                    return _bptr()->get_block( row, col );
                }

                virtual const Matrix<ELEMENTTYPE>& get_block(
                    size_t row, size_t col ) const {
                    this->check();
                    return _bptr()->get_block( row, col );
                }

                virtual BlockMatrix<ELEMENTTYPE>& set_block(
                    size_t block_r, size_t block_c,
                    const Matrix<ELEMENTTYPE>& m ) {
                    this->check();
                    _bptr()->set_block( block_r, block_c, m );
                    this->_clear_cache();
                    return *this;
                }

                virtual bool is_block_diagonal() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->is_block_diagonal() : true );
                }

                virtual bool is_block_tridiagonal() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->is_block_tridiagonal() : true );
                }

                virtual bool same(
                    const BlockMatrix<ELEMENTTYPE>& other ) const {
                    return ( this->block_rows() == other.block_rows()
                             && this->block_columns() == other.block_columns()
                             && this->rows_per_block()
                                    == other.rows_per_block()
                             && this->columns_per_block()
                                    == other.columns_per_block() );
                }

                virtual BlockMatrix<ELEMENTTYPE>& like(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    return this->resize( other.block_rows(),
                                         other.block_columns(),
                                         other.rows_per_block(),
                                         other.columns_per_block() );
                }

                virtual Matrix<ELEMENTTYPE> flatten() const {
                    this->check();
                    return _bptr()->flatten();
                }

                virtual BlockMatrix<ELEMENTTYPE>& resize(
                    size_t rows_of_blocks, size_t cols_of_blocks,
                    size_t rows_per_block, size_t cols_per_block ) {
                    this->check();
                    _bptr()->resize( rows_of_blocks, cols_of_blocks,
                                     rows_per_block, cols_per_block );
                    this->_clear_cache();
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& identity(
                    size_t rows_of_blocks, size_t cols_of_blocks,
                    size_t rows_per_block, size_t cols_per_block ) {
                    this->check();
                    _bptr()->identity( rows_of_blocks, cols_of_blocks,
                                       rows_per_block, cols_per_block );
                    this->_clear_cache();
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& identity() override {
                    this->check();
                    _bptr()->identity();
                    this->_clear_cache();
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& transpose() override {
                    this->check();
                    _bptr()->transpose();
                    this->_clear_cache();
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& multiply(
                    const Matrix<ELEMENTTYPE>& other ) override {
                    this->check();
                    other.check();
                    if (this->columns() != other.rows()) {
                        throw std::invalid_argument(
                            "Matrix size mismatch: cannot multiply" );
                    }
                    auto prod = _bptr()->multiply( *( other.internal() ) );
                    if (dynamic_cast<block_matrix<ELEMENTTYPE> *>(
                            prod.get() )) {
                        this->_ptr = std::move( prod );
                    } else {
                        // Non-block product: pack back into block_matrix
                        // preserving row block size and column block size if
                        // compatible.
                        const size_t cpb = this->columns_per_block();
                        if (cpb == 0 || prod->columns() % cpb != 0) {
                            throw std::invalid_argument(
                                "BlockMatrix.multiply(): result columns are "
                                "not divisible by block column size" );
                        }
                        auto bm = std::make_unique<block_matrix<ELEMENTTYPE>>(
                            this->block_rows(), prod->columns() / cpb,
                            this->rows_per_block(), cpb, this->block_type() );
                        bm->copy( *prod );
                        this->_ptr = std::move( bm );
                    }
                    this->_clear_cache();
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& add(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    Matrix<ELEMENTTYPE>::add( other );
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& subtract(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    Matrix<ELEMENTTYPE>::subtract( other );
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& scale(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    Matrix<ELEMENTTYPE>::scale( other );
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    Matrix<ELEMENTTYPE>::scale( val );
                    return *this;
                }

                virtual BlockMatrix<ELEMENTTYPE>& operator+=(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    return this->add( other );
                }

                virtual BlockMatrix<ELEMENTTYPE>& operator-=(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    return this->subtract( other );
                }

                virtual BlockMatrix<ELEMENTTYPE>& operator*=(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    return this->multiply( other );
                }

                virtual BlockMatrix<ELEMENTTYPE>& operator*=(
                    const ELEMENTTYPE& other ) override {
                    return this->scale( other );
                }

                BlockMatrix<ELEMENTTYPE> operator-() const {
                    BlockMatrix<ELEMENTTYPE> m = *this;
                    m.scale( -NCPA::math::one<ELEMENTTYPE>() );
                    return m;
                }

                friend BlockMatrix<ELEMENTTYPE> operator+(
                    const BlockMatrix<ELEMENTTYPE>& c1,
                    const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                friend BlockMatrix<ELEMENTTYPE> operator+(
                    const BlockMatrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                friend BlockMatrix<ELEMENTTYPE> operator+(
                    ELEMENTTYPE c1, const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c2 );
                    out += c1;
                    return out;
                }

                friend BlockMatrix<ELEMENTTYPE> operator-(
                    const BlockMatrix<ELEMENTTYPE>& c1,
                    const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                friend BlockMatrix<ELEMENTTYPE> operator-(
                    const BlockMatrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                friend BlockMatrix<ELEMENTTYPE> operator*(
                    const BlockMatrix<ELEMENTTYPE>& c1,
                    const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    c1.check();
                    c2.check();
                    if (c1.columns() != c2.rows()) {
                        throw std::invalid_argument(
                            "Matrix size mismatch: cannot multiply" );
                    }
                    auto prod
                        = c1._bptr()->multiply( *( c2.internal() ) );
                    if (auto *bm = dynamic_cast<block_matrix<ELEMENTTYPE> *>(
                            prod.get() )) {
                        BlockMatrix<ELEMENTTYPE> out;
                        out._ptr = std::move( prod );
                        (void)bm;
                        return out;
                    }
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out.multiply( c2 );
                    return out;
                }

                friend BlockMatrix<ELEMENTTYPE> operator*(
                    const BlockMatrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out *= c2;
                    return out;
                }

                friend BlockMatrix<ELEMENTTYPE> operator*(
                    ELEMENTTYPE c1, const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c2 );
                    out *= c1;
                    return out;
                }

                const block_matrix<ELEMENTTYPE> *block_internal() const {
                    return _bptr();
                }

            protected:
                block_matrix<ELEMENTTYPE> *_bptr() {
                    return dynamic_cast<block_matrix<ELEMENTTYPE> *>(
                        this->_ptr.get() );
                }

                const block_matrix<ELEMENTTYPE> *_bptr() const {
                    return dynamic_cast<const block_matrix<ELEMENTTYPE> *>(
                        this->_ptr.get() );
                }

                block_matrix<ELEMENTTYPE> *_ensure_bptr() {
                    auto *bp = _bptr();
                    if (!bp) {
                        this->_ptr
                            = std::make_unique<block_matrix<ELEMENTTYPE>>(
                                matrix_t::INVALID );
                        bp = static_cast<block_matrix<ELEMENTTYPE> *>(
                            this->_ptr.get() );
                    }
                    return bp;
                }
        };
    }  // namespace linear
}  // namespace NCPA

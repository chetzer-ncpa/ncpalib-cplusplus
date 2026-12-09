/**
 * @file NCPA/linearalgebra/BlockMatrix.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 8, 2026
 * @version 1.1.0
 * @brief Value-semantics block-matrix wrapper deriving from `Matrix<ELEMENTTYPE>`.
 *
 * Because `BlockMatrix<ELEMENTTYPE>` inherits from `Matrix<ELEMENTTYPE>` and
 * stores a `block_matrix<ELEMENTTYPE>` internally, it can
 * be used both through the block-specific API (`get_block`, `set_block`,
 * `block_rows`, `is_block_tridiagonal`, etc.) and polymorphically wherever a
 * `Matrix<ELEMENTTYPE>` is accepted without slicing or null-pointer hazards.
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
#pragma once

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

        /**
         * @brief Value-semantics block matrix wrapper deriving from
         *        `Matrix<ELEMENTTYPE>` and backed by
         *        `block_matrix<ELEMENTTYPE>`.
         *
         * Exposes block-grid layout queries, sub-block accessors/mutators,
         * block-aware arithmetic operators, and full `Matrix<ELEMENTTYPE>`
         * interoperability.
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the matrix elements.
         */
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class BlockMatrix<ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC>
            : public Cloneable<BlockMatrix<ELEMENTTYPE>, Matrix<ELEMENTTYPE>> {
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

                /**
                 * @brief Constructs an uninitialized `BlockMatrix` with block
                 *        type `matrix_t::INVALID`.
                 */
                BlockMatrix() :
                    BlockMatrix<ELEMENTTYPE>( matrix_t::INVALID ) {}

                /**
                 * @brief Constructs an empty `BlockMatrix` configured for a
                 *        given sub-block storage type.
                 * @param mattype Storage type for each sub-block.
                 */
                explicit BlockMatrix( matrix_t mattype ) :
                    Cloneable<BlockMatrix<ELEMENTTYPE>, Matrix<ELEMENTTYPE>>(
                        std::make_unique<block_matrix<ELEMENTTYPE>>(
                            mattype ) ) {}

                /**
                 * @brief Constructs a sized `BlockMatrix` with uniform
                 *        sub-block dimensions.
                 * @param rows_of_blocks Number of block rows.
                 * @param cols_of_blocks Number of block columns.
                 * @param rows_per_block Number of scalar rows per block.
                 * @param cols_per_block Number of scalar columns per block.
                 * @param mattype        Storage type for each sub-block
                 *                       (default `matrix_t::DENSE`).
                 */
                BlockMatrix( size_t rows_of_blocks, size_t cols_of_blocks,
                             size_t rows_per_block, size_t cols_per_block,
                             matrix_t mattype = matrix_t::DENSE ) :
                    Cloneable<BlockMatrix<ELEMENTTYPE>, Matrix<ELEMENTTYPE>>(
                        std::make_unique<block_matrix<ELEMENTTYPE>>(
                            rows_of_blocks, cols_of_blocks, rows_per_block,
                            cols_per_block, mattype ) ) {}

                /**
                 * @brief Constructs a `BlockMatrix` by cloning an existing
                 *        `block_matrix<ELEMENTTYPE>` backend.
                 * @param mat Concrete block matrix to clone.
                 */
                BlockMatrix( const block_matrix<ELEMENTTYPE>& mat ) :
                    Cloneable<BlockMatrix<ELEMENTTYPE>, Matrix<ELEMENTTYPE>>(
                        mat.clone() ) {}

                /**
                 * @brief Copy constructor performing a deep copy.
                 * @param other Block matrix to copy.
                 */
                BlockMatrix( const BlockMatrix<ELEMENTTYPE>& other ) :
                    Cloneable<BlockMatrix<ELEMENTTYPE>, Matrix<ELEMENTTYPE>>(
                        other ) {
                    if (!this->_ptr) {
                        this->_ptr = std::make_unique<
                            block_matrix<ELEMENTTYPE>>( matrix_t::INVALID );
                    }
                }

                /**
                 * @brief Move constructor.
                 * @param source Block matrix to move from.
                 */
                BlockMatrix( BlockMatrix<ELEMENTTYPE>&& source ) noexcept :
                    Cloneable<BlockMatrix<ELEMENTTYPE>, Matrix<ELEMENTTYPE>>(
                        std::make_unique<block_matrix<ELEMENTTYPE>>(
                            matrix_t::INVALID ) ) {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~BlockMatrix() = default;

                /**
                 * @brief Exchanges the contents of two `BlockMatrix` objects.
                 * @param a First block matrix.
                 * @param b Second block matrix.
                 */
                friend void swap( BlockMatrix<ELEMENTTYPE>& a,
                                  BlockMatrix<ELEMENTTYPE>& b ) noexcept {
                    swap( static_cast<Cloneable<BlockMatrix<ELEMENTTYPE>,
                                                Matrix<ELEMENTTYPE>>&>( a ),
                          static_cast<Cloneable<BlockMatrix<ELEMENTTYPE>,
                                                Matrix<ELEMENTTYPE>>&>( b ) );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Block matrix to assign from.
                 * @return Reference to `*this`.
                 */
                BlockMatrix<ELEMENTTYPE>& operator=(
                    BlockMatrix<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Checks whether this `BlockMatrix` is backed by an
                 *        initialized `block_matrix` (block type not
                 *        `matrix_t::INVALID`).
                 * @return `true` if initialized, `false` otherwise.
                 */
                virtual explicit operator bool() const override {
                    const auto *bp = _bptr();
                    return ( bp != nullptr && bp->is_initialized() );
                }

                /**
                 * @brief Verifies that the block matrix has been initialized.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual void check() const override {
                    if (!*this) {
                        throw std::logic_error(
                            "BlockMatrix: Matrix has not been initialized!" );
                    }
                }

                /**
                 * @brief Returns the number of block rows in the block grid.
                 * @return Number of block rows (0 if uninitialized).
                 */
                virtual size_t block_rows() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->block_rows() : 0 );
                }

                /**
                 * @brief Returns the number of block columns in the block grid.
                 * @return Number of block columns (0 if uninitialized).
                 */
                virtual size_t block_columns() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->block_columns() : 0 );
                }

                /**
                 * @brief Returns the number of scalar rows in each sub-block.
                 * @return Rows per block (0 if uninitialized).
                 */
                virtual size_t rows_per_block() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->rows_per_block() : 0 );
                }

                /**
                 * @brief Returns the number of scalar columns in each
                 *        sub-block.
                 * @return Columns per block (0 if uninitialized).
                 */
                virtual size_t columns_per_block() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->columns_per_block() : 0 );
                }

                /**
                 * @brief Returns the storage type used for sub-blocks.
                 * @return Sub-block `matrix_t` tag (`matrix_t::INVALID` if
                 *         uninitialized).
                 */
                virtual matrix_t block_type() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->block_type() : matrix_t::INVALID );
                }

                /**
                 * @brief Changes the storage type of all sub-blocks,
                 *        converting existing non-zero blocks in place.
                 * @param newtype Target sub-block `matrix_t`.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& block_type(
                    matrix_t newtype ) {
                    _ensure_bptr()->block_type( newtype );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Returns a mutable reference to the sub-block at
                 *        `(row, col)` and invalidates cached factorizations.
                 * @param row Zero-based block row index.
                 * @param col Zero-based block column index.
                 * @return Mutable reference to the sub-block `Matrix`.
                 * @throws std::logic_error  If uninitialized.
                 * @throws std::out_of_range If `(row, col)` is out of bounds.
                 */
                virtual Matrix<ELEMENTTYPE>& get_block( size_t row,
                                                        size_t col ) {
                    this->check();
                    this->_clear_cache();
                    return _bptr()->get_block( row, col );
                }

                /**
                 * @brief Returns a const reference to the sub-block at
                 *        `(row, col)`.
                 * @param row Zero-based block row index.
                 * @param col Zero-based block column index.
                 * @return Const reference to the sub-block `Matrix`.
                 * @throws std::logic_error  If uninitialized.
                 * @throws std::out_of_range If `(row, col)` is out of bounds.
                 */
                virtual const Matrix<ELEMENTTYPE>& get_block(
                    size_t row, size_t col ) const {
                    this->check();
                    return _bptr()->get_block( row, col );
                }

                /**
                 * @brief Replaces the sub-block at `(block_r, block_c)` with a
                 *        copy of `m`.
                 * @param block_r Zero-based block row index.
                 * @param block_c Zero-based block column index.
                 * @param m       Matrix whose dimensions match
                 *                `rows_per_block() x columns_per_block()`.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::out_of_range     If block indices are out of
                 *                               bounds.
                 * @throws std::invalid_argument If `m` dimensions do not match
                 *                               the block size.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& set_block(
                    size_t block_r, size_t block_c,
                    const Matrix<ELEMENTTYPE>& m ) {
                    this->check();
                    _bptr()->set_block( block_r, block_c, m );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Tests whether all off-diagonal blocks are zero.
                 * @return `true` if block-diagonal, `false` otherwise.
                 */
                virtual bool is_block_diagonal() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->is_block_diagonal() : true );
                }

                /**
                 * @brief Tests whether all blocks with \f$|r - c| > 1\f$ are
                 *        zero.
                 * @return `true` if block-tridiagonal, `false` otherwise.
                 */
                virtual bool is_block_tridiagonal() const {
                    const auto *bp = _bptr();
                    return ( bp ? bp->is_block_tridiagonal() : true );
                }

                /**
                 * @brief Tests whether two `BlockMatrix` objects have
                 *        identical block-grid and sub-block dimensions.
                 * @param other Block matrix to compare layout against.
                 * @return `true` if all four layout dimensions match.
                 */
                virtual bool same(
                    const BlockMatrix<ELEMENTTYPE>& other ) const {
                    return ( this->block_rows() == other.block_rows()
                             && this->block_columns() == other.block_columns()
                             && this->rows_per_block()
                                    == other.rows_per_block()
                             && this->columns_per_block()
                                    == other.columns_per_block() );
                }

                /**
                 * @brief Resizes this block matrix to match the block-grid and
                 *        sub-block dimensions of `other`.
                 * @param other Template block matrix whose layout to match.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& like(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    return this->resize( other.block_rows(),
                                         other.block_columns(),
                                         other.rows_per_block(),
                                         other.columns_per_block() );
                }

                /**
                 * @brief Flattens all sub-blocks into a single non-block
                 *        `Matrix<ELEMENTTYPE>` of the configured block storage
                 *        type.
                 * @return Flattened `Matrix<ELEMENTTYPE>`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual Matrix<ELEMENTTYPE> flatten() const {
                    this->check();
                    return _bptr()->flatten();
                }

                /**
                 * @brief Resizes the block grid and each sub-block, preserving
                 *        overlapping blocks.
                 * @param rows_of_blocks New number of block rows.
                 * @param cols_of_blocks New number of block columns.
                 * @param rows_per_block New scalar rows per block.
                 * @param cols_per_block New scalar columns per block.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& resize(
                    size_t rows_of_blocks, size_t cols_of_blocks,
                    size_t rows_per_block, size_t cols_per_block ) {
                    this->check();
                    _bptr()->resize( rows_of_blocks, cols_of_blocks,
                                     rows_per_block, cols_per_block );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Resizes to the given square block layout and sets
                 *        this matrix to the identity matrix.
                 * @param rows_of_blocks Number of block rows.
                 * @param cols_of_blocks Number of block columns.
                 * @param rows_per_block Scalar rows per block.
                 * @param cols_per_block Scalar columns per block.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If total dimensions are not
                 *                               square.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& identity(
                    size_t rows_of_blocks, size_t cols_of_blocks,
                    size_t rows_per_block, size_t cols_per_block ) {
                    this->check();
                    _bptr()->identity( rows_of_blocks, cols_of_blocks,
                                       rows_per_block, cols_per_block );
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Sets this square block matrix to the identity matrix
                 *        in place.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If uninitialized.
                 * @throws std::invalid_argument If the matrix is not square.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& identity() override {
                    this->check();
                    _bptr()->identity();
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Transposes the block grid and every sub-block in
                 *        place.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If uninitialized.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& transpose() override {
                    this->check();
                    _bptr()->transpose();
                    this->_clear_cache();
                    return *this;
                }

                /**
                 * @brief Right-multiplies this block matrix in place by
                 *        `other`, retaining `block_matrix` backing storage.
                 * @param other Matrix to multiply by on the right.
                 * @return Reference to `*this`.
                 * @throws std::logic_error      If either matrix is
                 *                               uninitialized.
                 * @throws std::invalid_argument If matrix dimensions are
                 *                               incompatible or the result
                 *                               cannot be re-packed into
                 *                               blocks.
                 */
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

                /**
                 * @brief Adds another `BlockMatrix` to this matrix in place.
                 * @param other Block matrix to add.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& add(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    Matrix<ELEMENTTYPE>::add( other );
                    return *this;
                }

                /**
                 * @brief Subtracts another `BlockMatrix` from this matrix in
                 *        place.
                 * @param other Block matrix to subtract.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& subtract(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    Matrix<ELEMENTTYPE>::subtract( other );
                    return *this;
                }

                /**
                 * @brief Element-wise multiplies this block matrix in place by
                 *        `other`.
                 * @param other Block matrix of element-wise scale factors.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& scale(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    Matrix<ELEMENTTYPE>::scale( other );
                    return *this;
                }

                /**
                 * @brief Scales every entry of this block matrix in place by
                 *        scalar `val`.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    Matrix<ELEMENTTYPE>::scale( val );
                    return *this;
                }

                /**
                 * @brief In-place block-matrix addition operator.
                 * @param other Block matrix to add.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& operator+=(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    return this->add( other );
                }

                /**
                 * @brief In-place block-matrix subtraction operator.
                 * @param other Block matrix to subtract.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& operator-=(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    return this->subtract( other );
                }

                /**
                 * @brief In-place block-matrix multiplication operator.
                 * @param other Block matrix to multiply by on the right.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& operator*=(
                    const BlockMatrix<ELEMENTTYPE>& other ) {
                    return this->multiply( other );
                }

                /**
                 * @brief In-place scalar multiplication operator.
                 * @param other Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual BlockMatrix<ELEMENTTYPE>& operator*=(
                    const ELEMENTTYPE& other ) override {
                    return this->scale( other );
                }

                /**
                 * @brief Unary negation operator returning \f$-A\f$.
                 * @return Negated copy of this block matrix.
                 */
                BlockMatrix<ELEMENTTYPE> operator-() const {
                    BlockMatrix<ELEMENTTYPE> m = *this;
                    m.scale( -NCPA::math::one<ELEMENTTYPE>() );
                    return m;
                }

                /**
                 * @brief Binary addition of two `BlockMatrix` objects.
                 * @param c1 Left operand.
                 * @param c2 Right operand.
                 * @return Sum \f$c_1 + c_2\f$.
                 */
                friend BlockMatrix<ELEMENTTYPE> operator+(
                    const BlockMatrix<ELEMENTTYPE>& c1,
                    const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                /**
                 * @brief Adds a scalar to every element of a `BlockMatrix`.
                 * @param c1 Block matrix operand.
                 * @param c2 Scalar addend.
                 * @return Resulting `BlockMatrix`.
                 */
                friend BlockMatrix<ELEMENTTYPE> operator+(
                    const BlockMatrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                /**
                 * @brief Adds a scalar to every element of a `BlockMatrix`.
                 * @param c1 Scalar addend.
                 * @param c2 Block matrix operand.
                 * @return Resulting `BlockMatrix`.
                 */
                friend BlockMatrix<ELEMENTTYPE> operator+(
                    ELEMENTTYPE c1, const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c2 );
                    out += c1;
                    return out;
                }

                /**
                 * @brief Binary subtraction of two `BlockMatrix` objects.
                 * @param c1 Left operand.
                 * @param c2 Right operand.
                 * @return Difference \f$c_1 - c_2\f$.
                 */
                friend BlockMatrix<ELEMENTTYPE> operator-(
                    const BlockMatrix<ELEMENTTYPE>& c1,
                    const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                /**
                 * @brief Subtracts a scalar from every element of a
                 *        `BlockMatrix`.
                 * @param c1 Block matrix operand.
                 * @param c2 Scalar subtrahend.
                 * @return Resulting `BlockMatrix`.
                 */
                friend BlockMatrix<ELEMENTTYPE> operator-(
                    const BlockMatrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                /**
                 * @brief Matrix product of two `BlockMatrix` objects.
                 * @param c1 Left operand.
                 * @param c2 Right operand.
                 * @return Product \f$c_1 c_2\f$.
                 * @throws std::logic_error      If either matrix is
                 *                               uninitialized.
                 * @throws std::invalid_argument If matrix dimensions are
                 *                               incompatible.
                 */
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

                /**
                 * @brief Right-multiplies a `BlockMatrix` by a scalar.
                 * @param c1 Block matrix operand.
                 * @param c2 Scalar multiplier.
                 * @return Scaled `BlockMatrix`.
                 */
                friend BlockMatrix<ELEMENTTYPE> operator*(
                    const BlockMatrix<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c1 );
                    out *= c2;
                    return out;
                }

                /**
                 * @brief Left-multiplies a `BlockMatrix` by a scalar.
                 * @param c1 Scalar multiplier.
                 * @param c2 Block matrix operand.
                 * @return Scaled `BlockMatrix`.
                 */
                friend BlockMatrix<ELEMENTTYPE> operator*(
                    ELEMENTTYPE c1, const BlockMatrix<ELEMENTTYPE>& c2 ) {
                    BlockMatrix<ELEMENTTYPE> out( c2 );
                    out *= c1;
                    return out;
                }

                /**
                 * @brief Returns a non-owning const pointer to the underlying
                 *        `block_matrix<ELEMENTTYPE>` backend.
                 * @return Pointer to the internal `block_matrix` (or `nullptr`
                 *         if not backed by a `block_matrix`).
                 */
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

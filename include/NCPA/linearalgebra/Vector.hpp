/**
 * @file NCPA/linearalgebra/Vector.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @version 1.1.0
 * @brief Value-semantics front-end wrapper for polymorphic `abstract_vector` implementations.
 *
 * `NCPA::linear::Vector<ELEMENTTYPE>` owns a `std::unique_ptr<abstract_vector<ELEMENTTYPE>>`
 * (dense, sparse, non-copying container view, or external backends) and provides
 * value semantics, named static constructors (`dense`, `sparse`, `view`, `from_type`),
 * deducing free factories (`make_dense_vector`, `make_sparse_vector`, `make_view_vector`),
 * arithmetic operators, bilinear `dot()`, `hermitian_dot()`, `norm()`, and `conjugate()`.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 *
 * using namespace NCPA::linear;
 *
 * auto v = Vector<double>::dense( { 3.0, 4.0 } );
 * double n = v.norm();          // 5.0
 * double d = v.dot( v );        // 25.0
 *
 * std::vector<double> buf { 1.0, 2.0 };
 * auto w = Vector<double>::view( buf ); // zero-copy view over buf
 * w.scale( 3.0 );                       // mutates buf -> { 3.0, 6.0 }
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/container_view_vector.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
#include "NCPA/linearalgebra/sparse_vector.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief Value-semantic wrapper owning a polymorphic `abstract_vector` backend.
         * @tparam ELEMENTTYPE Numeric element type (floating-point or complex).
         */
        template<typename ELEMENTTYPE>
        class Vector<ELEMENTTYPE,
                     std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>> {
            public:
                friend class Matrix<ELEMENTTYPE>;

                /**
                 * @brief Default constructor creating a null (unbacked) vector wrapper.
                 */
                Vector() = default;

                /**
                 * @brief Constructs a wrapper taking ownership of an `abstract_vector` backend.
                 * @param ptr Owning pointer to a concrete `abstract_vector`.
                 */
                Vector( std::unique_ptr<abstract_vector<ELEMENTTYPE>> ptr ) :
                    _ptr( std::move( ptr ) ) {}

                /**
                 * @brief Constructs a wrapper by deep-cloning a concrete `abstract_vector`.
                 * @param vec Vector backend to clone.
                 */
                Vector( const abstract_vector<ELEMENTTYPE>& vec ) :
                    _ptr( vec.clone() ) {}

                /**
                 * @brief Constructs a wrapper by moving a concrete `abstract_vector`
                 *        subclass rvalue directly into owned storage without cloning.
                 * @tparam ConcreteVec Concrete (non-abstract) subclass of
                 *         `abstract_vector<ELEMENTTYPE>`.
                 * @param vec Rvalue concrete vector backend to move from.
                 */
                template<
                    typename ConcreteVec,
                    std::enable_if_t<
                        std::is_base_of_v<abstract_vector<ELEMENTTYPE>,
                                          std::decay_t<ConcreteVec>>
                            && !std::is_lvalue_reference_v<ConcreteVec>
                            && !std::is_const_v<
                                std::remove_reference_t<ConcreteVec>>
                            && !std::is_abstract_v<std::decay_t<ConcreteVec>>,
                        int>
                    = 0>
                Vector( ConcreteVec&& vec ) :
                    _ptr( std::make_unique<std::decay_t<ConcreteVec>>(
                        std::move( vec ) ) ) {}

                /**
                 * @brief Creates a zero-initialized dense vector of length @p n.
                 * @param n Initial vector length (default 0).
                 * @return Newly constructed dense `Vector<ELEMENTTYPE>`.
                 */
                static Vector<ELEMENTTYPE> dense( size_t n = 0 ) {
                    return Vector<ELEMENTTYPE>(
                        std::make_unique<dense_vector<ELEMENTTYPE>>( n ) );
                }

                /**
                 * @brief Creates a dense vector copied from a `std::vector`.
                 * @param v Source element values.
                 * @return Newly constructed dense `Vector<ELEMENTTYPE>`.
                 */
                static Vector<ELEMENTTYPE> dense(
                    const std::vector<ELEMENTTYPE>& v ) {
                    return Vector<ELEMENTTYPE>(
                        std::make_unique<dense_vector<ELEMENTTYPE>>( v ) );
                }

                /**
                 * @brief Creates a dense vector from an initializer list.
                 * @param v Initializer list of element values.
                 * @return Newly constructed dense `Vector<ELEMENTTYPE>`.
                 */
                static Vector<ELEMENTTYPE> dense(
                    std::initializer_list<ELEMENTTYPE> v ) {
                    return Vector<ELEMENTTYPE>(
                        std::make_unique<dense_vector<ELEMENTTYPE>>( v ) );
                }

                /**
                 * @brief Creates an all-zero sparse vector of logical length @p n.
                 * @param n Logical vector length (default 0).
                 * @return Newly constructed sparse `Vector<ELEMENTTYPE>`.
                 */
                static Vector<ELEMENTTYPE> sparse( size_t n = 0 ) {
                    return Vector<ELEMENTTYPE>(
                        std::make_unique<sparse_vector<ELEMENTTYPE>>( n ) );
                }

                /**
                 * @brief Creates a sparse vector populated from a `std::vector`.
                 * @param v Source element values (only nonzeros are stored).
                 * @return Newly constructed sparse `Vector<ELEMENTTYPE>`.
                 */
                static Vector<ELEMENTTYPE> sparse(
                    const std::vector<ELEMENTTYPE>& v ) {
                    return Vector<ELEMENTTYPE>(
                        std::make_unique<sparse_vector<ELEMENTTYPE>>( v ) );
                }

                /**
                 * @brief Creates a sparse vector from an initializer list.
                 * @param v Initializer list of element values.
                 * @return Newly constructed sparse `Vector<ELEMENTTYPE>`.
                 */
                static Vector<ELEMENTTYPE> sparse(
                    std::initializer_list<ELEMENTTYPE> v ) {
                    return Vector<ELEMENTTYPE>(
                        std::make_unique<sparse_vector<ELEMENTTYPE>>( v ) );
                }

                /**
                 * @brief Creates a zero-copy vector view bound to a mutable
                 *        container lvalue.
                 *
                 * The caller must keep @p container alive for the lifetime of
                 * the returned `Vector` (copies materialize an owning
                 * `dense_vector`).
                 *
                 * @tparam Container Mutable iterable container or view whose
                 *         value type matches `ELEMENTTYPE`.
                 * @param container Container lvalue to wrap.
                 * @return Zero-copy `Vector<ELEMENTTYPE>` viewing @p container.
                 */
                template<
                    typename Container,
                    std::enable_if_t<
                        details::is_mutable_numeric_container_v<Container>
                            && std::is_same_v<
                                details::view_element_t<Container>,
                                ELEMENTTYPE>,
                        int>
                    = 0>
                static Vector<ELEMENTTYPE> view( Container& container ) {
                    return Vector<ELEMENTTYPE>(
                        std::make_unique<container_view_vector<Container>>(
                            container ) );
                }

                /**
                 * @brief Creates a zero-copy vector view from a lightweight
                 *        non-owning view prvalue (such as `SmartArray::slice()`
                 *        or `SmartVector::slice()`).
                 * @tparam View Lightweight non-owning view type whose value
                 *         type matches `ELEMENTTYPE`.
                 * @param v View instance to move into the vector backend.
                 * @return Zero-copy `Vector<ELEMENTTYPE>` viewing @p v.
                 */
                template<
                    typename View,
                    std::enable_if_t<
                        !std::is_lvalue_reference_v<View>
                            && details::is_non_owning_view_v<
                                std::decay_t<View>>
                            && details::is_mutable_numeric_container_v<
                                std::decay_t<View>>
                            && std::is_same_v<
                                details::view_element_t<std::decay_t<View>>,
                                ELEMENTTYPE>,
                        int>
                    = 0>
                static Vector<ELEMENTTYPE> view( View&& v ) {
                    using V = std::decay_t<View>;
                    return Vector<ELEMENTTYPE>(
                        std::make_unique<container_view_vector<V>>(
                            std::forward<View>( v ) ) );
                }

                /**
                 * @brief Creates a `Vector<ELEMENTTYPE>` from a runtime
                 *        `vector_t` storage tag.
                 * @param vectype Storage type (`vector_t::DENSE` or
                 *                `vector_t::SPARSE`).
                 * @param n       Initial vector length (default 0).
                 * @return Newly constructed `Vector<ELEMENTTYPE>`.
                 * @throws std::logic_error If @p vectype is unknown or
                 *                          unsupported.
                 */
                static Vector<ELEMENTTYPE> from_type( vector_t vectype,
                                                      size_t n = 0 ) {
                    switch (vectype) {
                        case vector_t::DENSE:
                            return dense( n );
                        case vector_t::SPARSE:
                            return sparse( n );
                        default:
                            throw std::logic_error(
                                "Unknown or unsupported vector type "
                                "requested" );
                    }
                }

                /**
                 * @brief Copy constructor supporting either full clone or empty backend clone.
                 * @param other Vector to copy from.
                 * @param fresh If `true`, creates a default-constructed backend of the same dynamic type instead of copying elements.
                 */
                Vector( const Vector<ELEMENTTYPE>& other,
                        bool fresh = false ) {
                    if (other._ptr) {
                        _ptr = fresh ? other._ptr->default_clone()
                                     : other._ptr->clone();
                    }
                }

                /**
                 * @brief Move constructor.
                 * @param source Vector wrapper to move from.
                 */
                Vector( Vector<ELEMENTTYPE>&& source ) noexcept :
                    _ptr( std::move( source._ptr ) ) {}

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~Vector() = default;

                /**
                 * @brief Exchanges the underlying backends of two vectors.
                 * @param a First vector.
                 * @param b Second vector.
                 */
                friend void swap( Vector<ELEMENTTYPE>& a,
                                  Vector<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( a._ptr, b._ptr );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Vector to assign from.
                 * @return Reference to `*this`.
                 */
                Vector<ELEMENTTYPE>& operator=( Vector<ELEMENTTYPE> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Converts the vector contents to a dense `std::vector`.
                 * @return Dense `std::vector` copy of all elements.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual std::vector<ELEMENTTYPE> as_std() const {
                    check_pointer();
                    return _ptr->as_std();
                }

                /**
                 * @brief Zeroes elements with magnitude smaller than `tol`.
                 * @param tol Zeroing tolerance threshold.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& clean( ELEMENTTYPE tol ) {
                    if (_ptr) {
                        _ptr->clean( tol );
                    }
                    return *this;
                }

                /**
                 * @brief Clears all elements and resets length to zero if backed.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& clear() {
                    if (_ptr) {
                        _ptr->clear();
                    }
                    return *this;
                }

                /**
                 * @brief Returns the count of nonzero elements (0 if null).
                 * @return Number of nonzero elements.
                 */
                virtual size_t count_nonzero_indices() const {
                    return _ptr ? _ptr->count_nonzero_indices() : 0;
                }

                /**
                 * @brief Returns a mutable reference to element `n`.
                 * @param n Zero-based element index.
                 * @return Reference to element `n`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual ELEMENTTYPE& get( size_t n ) {
                    check_pointer();
                    return _ptr->get( n );
                }

                /**
                 * @brief Returns a const reference to element `n`.
                 * @param n Zero-based element index.
                 * @return Const reference to element `n`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual const ELEMENTTYPE& get( size_t n ) const {
                    check_pointer();
                    return _ptr->get( n );
                }

                /**
                 * @brief Checks whether the vector is null or all elements are zero.
                 * @return `true` if unbacked or all elements are zero.
                 */
                virtual bool is_zero() const {
                    return !_ptr || _ptr->is_zero();
                }

                /**
                 * @brief Checks whether element `index` is zero.
                 * @param index Zero-based element index.
                 * @return `true` if element `index` is zero.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual bool is_zero( size_t index ) const {
                    check_pointer();
                    return _ptr->is_zero( index );
                }

                /**
                 * @brief Returns an ordered map of all nonzero `(index, value)` entries.
                 * @return Map of nonzero entries.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual std::map<size_t, ELEMENTTYPE> nonzero() const {
                    check_pointer();
                    return _ptr->nonzero();
                }

                /**
                 * @brief Returns sorted indices of all nonzero elements (empty if null).
                 * @return Vector of zero-based nonzero indices.
                 */
                virtual std::vector<size_t> nonzero_indices() const {
                    if (_ptr) {
                        return _ptr->nonzero_indices();
                    }
                    return {};
                }

                /**
                 * @brief Writes a formatted representation of the vector to an output stream.
                 * @param os Target output stream (defaults to `std::cout`).
                 */
                virtual void print( std::ostream& os = std::cout ) const {
                    os << *this << std::endl;
                }

                /**
                 * @brief Resizes the vector to `n` elements.
                 * @param n New vector length.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& resize( size_t n ) {
                    check_pointer();
                    _ptr->resize( n );
                    return *this;
                }

                /**
                 * @brief Returns the number of elements (0 if unbacked).
                 * @return Vector length.
                 */
                virtual size_t size() const {
                    return _ptr ? _ptr->size() : 0;
                }

                /**
                 * @brief Sets all elements to zero.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& zero() {
                    check_pointer();
                    _ptr->zero();
                    return *this;
                }

                /**
                 * @brief Sets element `n` to zero.
                 * @param n Zero-based element index.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& zero( size_t n ) {
                    check_pointer();
                    _ptr->zero( n );
                    return *this;
                }

                /**
                 * @brief Exports elements into a raw C array.
                 * @param n In/out array length.
                 * @param vals Pointer to destination buffer.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& as_array( size_t& n,
                                                       ELEMENTTYPE *& vals ) {
                    check_pointer();
                    _ptr->as_array( n, vals );
                    return *this;
                }

                /**
                 * @brief Exports elements into a raw C array accepting an rvalue size hint.
                 * @param n Expected array length (or 0 to allocate).
                 * @param vals Pointer to destination buffer.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& as_array( size_t&& n,
                                                       ELEMENTTYPE *& vals ) {
                    size_t tmp = n;
                    return as_array( tmp, vals );
                }

                /**
                 * @brief Assigns `val` to element `n`.
                 * @param n Zero-based index.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& set( size_t n, ELEMENTTYPE val ) {
                    check_pointer();
                    _ptr->set( n, val );
                    return *this;
                }

                /**
                 * @brief Replaces vector contents from a raw C array of length `n`.
                 * @param n Number of elements.
                 * @param val Pointer to source array.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& set( size_t n,
                                                  const ELEMENTTYPE *val ) {
                    check_pointer();
                    _ptr->set( n, val );
                    return *this;
                }

                /**
                 * @brief Replaces vector contents from a `std::vector`.
                 * @param v Source elements.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& set(
                    const std::vector<ELEMENTTYPE>& v ) {
                    check_pointer();
                    _ptr->set( v );
                    return *this;
                }

                /**
                 * @brief Assigns `val` to every element in the vector.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& set( const ELEMENTTYPE& val ) {
                    check_pointer();
                    _ptr->set( val );
                    return *this;
                }

                /**
                 * @brief Multiplies every element by scalar `val` in place.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& scale( ELEMENTTYPE val ) {
                    check_pointer();
                    _ptr->scale( val );
                    return *this;
                }

                /**
                 * @brief Multiplies this vector element-wise by `b` in place.
                 * @param b Vector of per-element multipliers.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If either vector is unbacked.
                 */
                virtual Vector<ELEMENTTYPE>& scale(
                    const Vector<ELEMENTTYPE>& b ) {
                    check_pointer();
                    b.check_pointer();
                    _ptr->scale( *( b._ptr ) );
                    return *this;
                }

                /**
                 * @brief Extracts a contiguous slice `[start, start + elements)` as a new `Vector`.
                 * @param start Zero-based start index.
                 * @param elements Number of elements to extract.
                 * @return New `Vector` containing the slice.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE> subvector(
                    size_t start, size_t elements ) const {
                    check_pointer();
                    return Vector<ELEMENTTYPE>(
                        _ptr->subvector( start, elements ) );
                }

                /**
                 * @brief Copies `elements` entries from `v` into `*this` starting at `start`.
                 * @param v Source vector.
                 * @param start Destination start index.
                 * @param elements Number of elements to copy.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If either vector is unbacked.
                 */
                virtual Vector<ELEMENTTYPE>& splice(
                    const Vector<ELEMENTTYPE>& v, size_t start,
                    size_t elements ) {
                    check_pointer();
                    v.check_pointer();
                    _ptr->splice( *v.internal(), start, elements );
                    return *this;
                }

                /**
                 * @brief Copies all elements of `v` into `*this` starting at `start`.
                 * @param v Source vector.
                 * @param start Destination start index.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If either vector is unbacked.
                 */
                virtual Vector<ELEMENTTYPE>& splice(
                    const Vector<ELEMENTTYPE>& v, size_t start ) {
                    check_pointer();
                    v.check_pointer();
                    _ptr->splice( *v.internal(), start );
                    return *this;
                }

                /**
                 * @brief Adds `modifier * b` to this vector in place.
                 * @param b Vector to add.
                 * @param modifier Scalar multiplier applied to `b` (default 1).
                 * @return Reference to `*this`.
                 * @throws std::logic_error If either vector is unbacked.
                 */
                virtual Vector<ELEMENTTYPE>& add(
                    const Vector<ELEMENTTYPE>& b,
                    ELEMENTTYPE modifier = NCPA::constants::one<ELEMENTTYPE>() ) {
                    check_pointer();
                    b.check_pointer();
                    _ptr->add( *( b._ptr ), modifier );
                    return *this;
                }

                /**
                 * @brief Adds scalar `b` to every element in place.
                 * @param b Scalar offset.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& add( ELEMENTTYPE b ) {
                    check_pointer();
                    _ptr->add( b );
                    return *this;
                }

                /**
                 * @brief Computes the unconjugated dot product with `b`.
                 * @param b Right-hand vector operand.
                 * @return Bilinear dot product \f$ \sum_i a_i b_i \f$.
                 * @throws std::logic_error If either vector is unbacked.
                 */
                virtual ELEMENTTYPE dot( const Vector<ELEMENTTYPE>& b ) const {
                    check_pointer();
                    b.check_pointer();
                    return _ptr->dot( *( b._ptr ) );
                }

                /**
                 * @brief Computes the Hermitian inner product \f$ \sum_i \overline{a_i} b_i \f$.
                 * @param b Right-hand vector operand.
                 * @return Scalar Hermitian inner product.
                 * @throws std::logic_error If either vector is unbacked.
                 */
                virtual ELEMENTTYPE hermitian_dot(
                    const Vector<ELEMENTTYPE>& b ) const {
                    check_pointer();
                    b.check_pointer();
                    return _ptr->hermitian_dot( *( b._ptr ) );
                }

                /**
                 * @brief Computes the Euclidean (L2) norm of the vector.
                 * @return Non-negative Euclidean norm.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual double norm() const {
                    check_pointer();
                    return _ptr->norm();
                }

                /**
                 * @brief Replaces every element with its complex conjugate in place.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE>& conjugate() {
                    check_pointer();
                    _ptr->conjugate();
                    return *this;
                }

                /**
                 * @brief Finalizes backend assembly if backed.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& finalize() {
                    if (_ptr) {
                        _ptr->finalize();
                    }
                    return *this;
                }

                /**
                 * @brief Checks whether the vector backend is finalized.
                 * @return `true` if unbacked or finalized.
                 */
                virtual bool is_finalized() const {
                    return !_ptr || _ptr->is_finalized();
                }

                /**
                 * @brief Tests exact element-wise equality with another vector.
                 * @param other Vector to compare against.
                 * @return `true` if both are null or have equal elements.
                 */
                virtual bool equals( const Vector<ELEMENTTYPE>& other ) const {
                    if (!_ptr && !other._ptr) {
                        return true;
                    }
                    if (!_ptr || !other._ptr) {
                        return false;
                    }
                    return _ptr->equals( *( other._ptr ) );
                }

                /**
                 * @brief Unary negation operator returning a negated copy.
                 * @return Negated `Vector`.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual Vector<ELEMENTTYPE> operator-() const {
                    check_pointer();
                    Vector<ELEMENTTYPE> out( *this );
                    out.scale( -NCPA::constants::one<ELEMENTTYPE>() );
                    return out;
                }

                /**
                 * @brief In-place vector addition operator.
                 * @param other Vector to add.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& operator+=(
                    const Vector<ELEMENTTYPE>& other ) {
                    return this->add( other );
                }

                /**
                 * @brief In-place scalar addition operator.
                 * @param other Scalar to add.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& operator+=(
                    const ELEMENTTYPE& other ) {
                    return this->add( other );
                }

                /**
                 * @brief In-place vector subtraction operator.
                 * @param other Vector to subtract.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& operator-=(
                    const Vector<ELEMENTTYPE>& other ) {
                    return this->add(
                        other, -NCPA::constants::one<ELEMENTTYPE>() );
                }

                /**
                 * @brief In-place scalar subtraction operator.
                 * @param other Scalar to subtract.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& operator-=(
                    const ELEMENTTYPE& other ) {
                    return this->add( -other );
                }

                /**
                 * @brief In-place element-wise vector multiplication operator.
                 * @param other Vector of multipliers.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& operator*=(
                    const Vector<ELEMENTTYPE>& other ) {
                    return this->scale( other );
                }

                /**
                 * @brief In-place scalar multiplication operator.
                 * @param other Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& operator*=(
                    const ELEMENTTYPE& other ) {
                    return this->scale( other );
                }

                /**
                 * @brief In-place scalar division operator.
                 * @param other Scalar divisor.
                 * @return Reference to `*this`.
                 */
                virtual Vector<ELEMENTTYPE>& operator/=(
                    const ELEMENTTYPE& other ) {
                    return this->scale(
                        NCPA::constants::one<ELEMENTTYPE>() / other );
                }

                /**
                 * @brief Mutable element subscript operator.
                 * @param i Zero-based element index.
                 * @return Reference to element `i`.
                 */
                virtual ELEMENTTYPE& operator[]( size_t i ) {
                    return get( i );
                }

                /**
                 * @brief Const element subscript operator.
                 * @param i Zero-based element index.
                 * @return Const reference to element `i`.
                 */
                virtual const ELEMENTTYPE& operator[]( size_t i ) const {
                    return get( i );
                }

                /**
                 * @brief Equality comparison operator.
                 * @param a Left-hand vector.
                 * @param b Right-hand vector.
                 * @return `true` if `a.equals(b)`.
                 */
                friend bool operator==( const Vector<ELEMENTTYPE>& a,
                                        const Vector<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                /**
                 * @brief Inequality comparison operator.
                 * @param a Left-hand vector.
                 * @param b Right-hand vector.
                 * @return `true` if `!a.equals(b)`.
                 */
                friend bool operator!=( const Vector<ELEMENTTYPE>& a,
                                        const Vector<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                /**
                 * @brief Stream insertion operator formatting the vector as `[ v0, v1, ... ]`.
                 * @param os Target output stream.
                 * @param vec Vector to format.
                 * @return Reference to `os`.
                 */
                friend std::ostream& operator<<(
                    std::ostream& os, const Vector<ELEMENTTYPE>& vec ) {
                    os << "[ ";
                    for (size_t r = 0; r < vec.size(); ++r) {
                        if (r > 0) {
                            os << ", ";
                        }
                        os << vec[ r ];
                    }
                    os << " ]";
                    return os;
                }

                /**
                 * @brief Binary vector addition operator (`c1 + c2`).
                 * @param c1 Left-hand vector.
                 * @param c2 Right-hand vector.
                 * @return Element-wise sum.
                 */
                friend Vector<ELEMENTTYPE> operator+(
                    const Vector<ELEMENTTYPE>& c1,
                    const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                /**
                 * @brief Vector-plus-scalar addition operator (`c1 + c2`).
                 * @param c1 Vector operand.
                 * @param c2 Scalar operand.
                 * @return Resulting vector.
                 */
                friend Vector<ELEMENTTYPE> operator+(
                    const Vector<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                /**
                 * @brief Scalar-plus-vector addition operator (`c1 + c2`).
                 * @param c1 Scalar operand.
                 * @param c2 Vector operand.
                 * @return Resulting vector.
                 */
                friend Vector<ELEMENTTYPE> operator+(
                    ELEMENTTYPE c1, const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c2 );
                    out += c1;
                    return out;
                }

                /**
                 * @brief Binary vector subtraction operator (`c1 - c2`).
                 * @param c1 Left-hand vector.
                 * @param c2 Right-hand vector.
                 * @return Element-wise difference.
                 */
                friend Vector<ELEMENTTYPE> operator-(
                    const Vector<ELEMENTTYPE>& c1,
                    const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                /**
                 * @brief Vector-minus-scalar subtraction operator (`c1 - c2`).
                 * @param c1 Vector operand.
                 * @param c2 Scalar operand.
                 * @return Resulting vector.
                 */
                friend Vector<ELEMENTTYPE> operator-(
                    const Vector<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                /**
                 * @brief Element-wise vector multiplication operator (`c1 * c2`).
                 * @param c1 Left-hand vector.
                 * @param c2 Right-hand vector.
                 * @return Element-wise product.
                 */
                friend Vector<ELEMENTTYPE> operator*(
                    const Vector<ELEMENTTYPE>& c1,
                    const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out *= c2;
                    return out;
                }

                /**
                 * @brief Vector-times-scalar multiplication operator (`c1 * c2`).
                 * @param c1 Vector operand.
                 * @param c2 Scalar multiplier.
                 * @return Scaled vector.
                 */
                friend Vector<ELEMENTTYPE> operator*(
                    const Vector<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out *= c2;
                    return out;
                }

                /**
                 * @brief Scalar-times-vector multiplication operator (`c1 * c2`).
                 * @param c1 Scalar multiplier.
                 * @param c2 Vector operand.
                 * @return Scaled vector.
                 */
                friend Vector<ELEMENTTYPE> operator*(
                    ELEMENTTYPE c1, const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c2 );
                    out *= c1;
                    return out;
                }

                /**
                 * @brief Returns a non-owning raw pointer to the underlying `abstract_vector`.
                 * @return Pointer to the internal backend (or `nullptr` if unbacked).
                 */
                virtual abstract_vector<ELEMENTTYPE> *internal() const {
                    return _ptr.get();
                }

                /**
                 * @brief Verifies that an underlying backend pointer has been set.
                 * @throws std::logic_error If the internal pointer is null.
                 */
                virtual void check_pointer() const {
                    if (_ptr == nullptr) {
                        throw std::logic_error(
                            "Vector: Internal pointer has not been set!" );
                    }
                }

                /**
                 * @brief Checks whether this wrapper owns a non-null backend.
                 * @return `true` if backed, `false` otherwise.
                 */
                explicit operator bool() const noexcept {
                    return static_cast<bool>( _ptr );
                }

                /**
                 * @brief Prints the vector size followed by each nonzero index and value.
                 * @param os Target output stream.
                 * @param sep Delimiter string between fields (default single space).
                 * @throws std::logic_error If the internal pointer is null.
                 */
                void print_nonzero( std::ostream& os,
                                    const std::string& sep = " " ) const {
                    check_pointer();
                    os << this->size() << '\n';
                    const auto nzinds = _ptr->nonzero_indices();
                    for (size_t idx : nzinds) {
                        const ELEMENTTYPE element = this->get( idx );
                        if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                            os << idx << sep << element.real() << sep
                               << element.imag() << '\n';
                        } else {
                            os << idx << sep << element << '\n';
                        }
                    }
                }

            protected:
                void _check_same_size(
                    const Vector<ELEMENTTYPE>& other ) const {
                    if (size() != other.size()) {
                        throw std::invalid_argument(
                            "Vectors are not the same size!" );
                    }
                }

            private:
                std::unique_ptr<abstract_vector<ELEMENTTYPE>> _ptr;
        };

        /**
         * @brief Creates a dense `Vector` from a `std::vector`, deducing the
         *        element type.
         * @tparam ELEMENTTYPE Numeric scalar type.
         * @param v Source element values.
         * @return Newly constructed dense `Vector<ELEMENTTYPE>`.
         */
        template<
            typename ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>, int> = 0>
        inline Vector<ELEMENTTYPE> make_dense_vector(
            const std::vector<ELEMENTTYPE>& v ) {
            return Vector<ELEMENTTYPE>::dense( v );
        }

        /**
         * @brief Creates a dense `Vector` from an initializer list, deducing
         *        the element type.
         * @tparam ELEMENTTYPE Numeric scalar type.
         * @param v Initializer list of element values.
         * @return Newly constructed dense `Vector<ELEMENTTYPE>`.
         */
        template<
            typename ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>, int> = 0>
        inline Vector<ELEMENTTYPE> make_dense_vector(
            std::initializer_list<ELEMENTTYPE> v ) {
            return Vector<ELEMENTTYPE>::dense( v );
        }

        /**
         * @brief Creates a sparse `Vector` from a `std::vector`, deducing the
         *        element type.
         * @tparam ELEMENTTYPE Numeric scalar type.
         * @param v Source element values (only nonzeros are stored).
         * @return Newly constructed sparse `Vector<ELEMENTTYPE>`.
         */
        template<
            typename ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>, int> = 0>
        inline Vector<ELEMENTTYPE> make_sparse_vector(
            const std::vector<ELEMENTTYPE>& v ) {
            return Vector<ELEMENTTYPE>::sparse( v );
        }

        /**
         * @brief Creates a sparse `Vector` from an initializer list, deducing
         *        the element type.
         * @tparam ELEMENTTYPE Numeric scalar type.
         * @param v Initializer list of element values.
         * @return Newly constructed sparse `Vector<ELEMENTTYPE>`.
         */
        template<
            typename ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>, int> = 0>
        inline Vector<ELEMENTTYPE> make_sparse_vector(
            std::initializer_list<ELEMENTTYPE> v ) {
            return Vector<ELEMENTTYPE>::sparse( v );
        }

        /**
         * @brief Wraps a mutable container lvalue in a zero-copy
         *        `Vector<element_type>` backed by `container_view_vector`,
         *        deducing the element type.
         *
         * The caller must keep @p container alive for the lifetime of the
         * returned `Vector` (copies materialize an independent `dense_vector`).
         *
         * @tparam Container Mutable iterable container or view type.
         * @param container Container lvalue to wrap.
         * @return `Vector<element_type>` viewing @p container with zero copies.
         */
        template<typename Container,
                 std::enable_if_t<
                     details::is_mutable_numeric_container_v<Container>, int>
                 = 0>
        inline Vector<details::view_element_t<Container>> make_view_vector(
            Container& container ) {
            return Vector<details::view_element_t<Container>>::view(
                container );
        }

        /**
         * @brief Wraps a lightweight view prvalue (such as
         *        `SmartArray::slice(...)` or `SmartVector::slice(...)`) in a
         *        zero-copy `Vector<element_type>` backed by
         *        `container_view_vector`, deducing the element type.
         * @tparam View Lightweight non-owning view type (`SmartArrayView` or
         *         `SmartVectorView`).
         * @param view View instance to move into the vector backend.
         * @return `Vector<element_type>` viewing @p view with zero element
         *         copies.
         */
        template<
            typename View,
            std::enable_if_t<
                !std::is_lvalue_reference_v<View>
                    && details::is_non_owning_view_v<std::decay_t<View>>
                    && details::is_mutable_numeric_container_v<
                        std::decay_t<View>>,
                int>
            = 0>
        inline Vector<details::view_element_t<std::decay_t<View>>>
        make_view_vector( View&& view ) {
            using V = std::decay_t<View>;
            return Vector<details::view_element_t<V>>::view(
                std::forward<View>( view ) );
        }

    }  // namespace linear
}  // namespace NCPA

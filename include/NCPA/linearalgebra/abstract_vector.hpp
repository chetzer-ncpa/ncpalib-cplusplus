/**
 * @file NCPA/linearalgebra/abstract_vector.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Polymorphic abstract base class for `NCPA::linear` vector storage backends.
 *
 * Defines `NCPA::linear::abstract_vector`, the virtual interface implemented by
 * concrete vector storage backends such as `dense_vector` and `sparse_vector`,
 * as well as default implementations for norms, Hermitian inner products,
 * conjugation, comparisons, and compound arithmetic operators.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/dense_vector.hpp"
 * #include <memory>
 *
 * std::unique_ptr<NCPA::linear::abstract_vector<double>> v
 *     = std::make_unique<NCPA::linear::dense_vector<double>>(
 *         std::vector<double>{ 3.0, 4.0 } );
 * double n = v->norm(); // 5.0
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <initializer_list>
#include <iterator>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief Abstract polymorphic base class for numerical vector backends.
         * @tparam ELEMENTTYPE Numeric element type stored in the vector.
         */
        template<typename ELEMENTTYPE>
        class abstract_vector
            : public virtual CloneBase<abstract_vector<ELEMENTTYPE>> {
            public:
                /**
                 * @brief Virtual destructor.
                 */
                virtual ~abstract_vector() = default;

                /**
                 * @brief No-op base swap hook for derived vector classes.
                 */
                friend void swap( abstract_vector<ELEMENTTYPE>& /*a*/,
                                  abstract_vector<ELEMENTTYPE>& /*b*/ ) noexcept {
                }

                /**
                 * @brief Adds a scaled vector in place: `this += modifier * b`.
                 * @param b Vector to add.
                 * @param modifier Scalar multiplier applied to `b` (default 1.0).
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& add(
                    const abstract_vector<ELEMENTTYPE>& b,
                    ELEMENTTYPE modifier = 1.0 )                           = 0;

                /**
                 * @brief Adds a scalar constant to every element in place.
                 * @param b Scalar value to add.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& add( ELEMENTTYPE b ) = 0;

                /**
                 * @brief Exports vector contents into a dynamically allocated C array.
                 * @param n Output size of the exported array.
                 * @param vals Output pointer to the array (allocated if null).
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& as_array(
                    size_t& n, ELEMENTTYPE *& vals )            = 0;

                /**
                 * @brief Converts the vector to a `std::vector<ELEMENTTYPE>`.
                 * @return Dense `std::vector` copy of all elements.
                 */
                virtual std::vector<ELEMENTTYPE> as_std() const = 0;

                /**
                 * @brief Sets elements with magnitude smaller than `tol` to zero.
                 * @param tol Zeroing tolerance threshold.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& clean( ELEMENTTYPE tol )
                    = 0;

                /**
                 * @brief Removes all elements and resets vector size to zero.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& clear() = 0;

                /**
                 * @brief Returns the number of nonzero elements in the vector.
                 * @return Count of nonzero entries.
                 */
                virtual size_t count_nonzero_indices() const  = 0;

                /**
                 * @brief Computes the unconjugated dot product with another vector.
                 * @param b Right-hand vector operand.
                 * @return Scalar dot product \f$ \sum_i a_i b_i \f$.
                 */
                virtual ELEMENTTYPE dot(
                    const abstract_vector<ELEMENTTYPE>& b ) const        = 0;

                /**
                 * @brief Returns a mutable reference to element `n`.
                 * @param n Zero-based element index.
                 * @return Reference to the element at index `n`.
                 */
                virtual ELEMENTTYPE& get( size_t n )                     = 0;

                /**
                 * @brief Returns a const reference to element `n`.
                 * @param n Zero-based element index.
                 * @return Const reference to the element at index `n`.
                 */
                virtual const ELEMENTTYPE& get( size_t n ) const         = 0;

                /**
                 * @brief Checks whether every element of the vector is zero.
                 * @return `true` if all elements are zero, `false` otherwise.
                 */
                virtual bool is_zero() const                             = 0;

                /**
                 * @brief Checks whether the element at `index` is zero.
                 * @param index Zero-based element index.
                 * @return `true` if element `index` is zero, `false` otherwise.
                 */
                virtual bool is_zero( size_t index ) const               = 0;

                /**
                 * @brief Returns a map of all nonzero `(index, value)` pairs.
                 * @return Ordered map from element index to nonzero value.
                 */
                virtual std::map<size_t, ELEMENTTYPE> nonzero() const    = 0;

                /**
                 * @brief Returns the sorted indices of all nonzero elements.
                 * @return Vector of zero-based nonzero element indices.
                 */
                virtual std::vector<size_t> nonzero_indices() const      = 0;

                /**
                 * @brief Performs backend-specific quality control or internal consistency checks.
                 */
                virtual void qc()                                        = 0;

                /**
                 * @brief Resizes the vector to contain `n` elements.
                 * @param n New vector length.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& resize( size_t n ) = 0;

                /**
                 * @brief Multiplies every element by a scalar value in place.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& scale( ELEMENTTYPE val )
                    = 0;

                /**
                 * @brief Multiplies this vector element-wise by another vector in place.
                 * @param b Vector of per-element multipliers.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& scale(
                    const abstract_vector<ELEMENTTYPE>& b ) = 0;

                /**
                 * @brief Sets the element at index `n` to `val`.
                 * @param n Zero-based element index.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& set( size_t n,
                                                           ELEMENTTYPE val )
                    = 0;

                /**
                 * @brief Replaces vector contents from a raw C array of length `n`.
                 * @param n Number of elements in `val`.
                 * @param val Pointer to source elements.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& set(
                    size_t n, const ELEMENTTYPE *val ) = 0;

                /**
                 * @brief Replaces vector contents from a `std::vector`.
                 * @param v Source vector of elements.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& set(
                    const std::vector<ELEMENTTYPE>& v ) = 0;

                /**
                 * @brief Assigns `val` to every element in the vector.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& set( ELEMENTTYPE val )
                    = 0;

                /**
                 * @brief Returns the number of elements in the vector.
                 * @return Vector length.
                 */
                virtual size_t size() const = 0;

                /**
                 * @brief Copies `elements` entries from `v` into `*this` starting at index `start`.
                 * @param v Source vector.
                 * @param start Starting destination index in `*this`.
                 * @param elements Number of elements to copy.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& splice(
                    const abstract_vector<ELEMENTTYPE>& v, size_t start,
                    size_t elements ) = 0;

                /**
                 * @brief Extracts a contiguous slice of the vector as a new `abstract_vector`.
                 * @param start Starting index of the slice.
                 * @param elements Number of elements to extract.
                 * @return Owning pointer to the newly allocated subvector.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    subvector( size_t start, size_t elements ) const   = 0;

                /**
                 * @brief Sets all elements in the vector to zero.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& zero()           = 0;

                /**
                 * @brief Sets element `n` to zero.
                 * @param n Zero-based element index.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& zero( size_t n ) = 0;

                /**
                 * @brief Sets all elements at the specified indices to zero.
                 * @param n Vector of zero-based indices to zero.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& zero(
                    const std::vector<size_t>& n ) = 0;

                /**
                 * @brief Sets all elements at the specified indices to zero.
                 * @param n Initializer list of zero-based indices to zero.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& zero(
                    std::initializer_list<size_t> n ) = 0;

                // Optional backend assembly/finalization lifecycle (e.g. PETSc)
                /**
                 * @brief Finalizes backend assembly if required by the storage implementation.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& finalize() {
                    return *this;
                }

                /**
                 * @brief Queries whether the vector backend is finalized and ready for read operations.
                 * @return `true` if finalized (always `true` for default in-memory backends).
                 */
                virtual bool is_finalized() const { return true; }

                // Hermitian inner product, Euclidean 2-norm, and in-place
                // complex conjugation (default implementations; derived
                // classes may override for speed)
                /**
                 * @brief Computes the Hermitian inner product \f$ \sum_i \overline{a_i} b_i \f$.
                 *
                 * Equivalent to `dot(b)` for real element types.
                 *
                 * @param b Right-hand vector operand.
                 * @return Scalar Hermitian inner product.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                virtual ELEMENTTYPE hermitian_dot(
                    const abstract_vector<ELEMENTTYPE>& b ) const {
                    if (b.size() != this->size()) {
                        throw std::invalid_argument(
                            "hermitian_dot requires vectors of equal size" );
                    }
                    ELEMENTTYPE sum = NCPA::constants::zero<ELEMENTTYPE>();
                    for (size_t i = 0; i < this->size(); ++i) {
                        if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                            sum += std::conj( this->get( i ) ) * b.get( i );
                        } else {
                            sum += this->get( i ) * b.get( i );
                        }
                    }
                    return sum;
                }

                /**
                 * @brief Computes the Euclidean (L2) norm of the vector.
                 * @return Non-negative Euclidean norm \f$ \|\mathbf{v}\|_2 \f$.
                 */
                virtual double norm() const {
                    double sum_sq = 0.0;
                    for (size_t i = 0; i < this->size(); ++i) {
                        if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                            sum_sq += static_cast<double>(
                                std::norm( this->get( i ) ) );
                        } else {
                            double v = static_cast<double>( this->get( i ) );
                            sum_sq  += v * v;
                        }
                    }
                    return std::sqrt( sum_sq );
                }

                /**
                 * @brief Replaces every element with its complex conjugate in place.
                 *
                 * No-op for real element types.
                 *
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& conjugate() {
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (size_t i = 0; i < this->size(); ++i) {
                            this->set( i, std::conj( this->get( i ) ) );
                        }
                    }
                    return *this;
                }

                // Concrete shared methods
                /**
                 * @brief Compares this vector against a vector of a different element type.
                 * @tparam OTHERTYPE Element type of the other vector.
                 * @return Always `false` for mismatched element types.
                 */
                template<typename OTHERTYPE>
                bool equals( const abstract_vector<OTHERTYPE>& /*other*/ )
                    const {
                    return false;
                }

                /**
                 * @brief Tests exact element-wise equality with another vector of the same type.
                 * @param other Vector to compare against.
                 * @return `true` if sizes and all corresponding elements match.
                 */
                virtual bool equals(
                    const abstract_vector<ELEMENTTYPE>& other ) const {
                    if (size() != other.size()) {
                        return false;
                    }
                    for (size_t i = 0; i < size(); ++i) {
                        if (get( i ) != other.get( i )) {
                            return false;
                        }
                    }
                    return true;
                }

                /**
                 * @brief Copies all elements of `v` into `*this` starting at index `start`.
                 * @param v Source vector.
                 * @param start Starting destination index in `*this`.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& splice(
                    const abstract_vector<ELEMENTTYPE>& v, size_t start ) {
                    return this->splice( v, start, v.size() );
                }

                /**
                 * @brief Adds another vector in place (`*this += other`).
                 * @param other Vector to add.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& operator+=(
                    const abstract_vector<ELEMENTTYPE>& other ) {
                    this->add( other );
                    return *this;
                }

                /**
                 * @brief Adds a scalar constant to every element in place.
                 * @param other Scalar value to add.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& operator+=(
                    const ELEMENTTYPE& other ) {
                    this->add( other );
                    return *this;
                }

                /**
                 * @brief Subtracts another vector in place (`*this -= other`).
                 * @param other Vector to subtract.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& operator-=(
                    const abstract_vector<ELEMENTTYPE>& other ) {
                    this->add( other, -NCPA::constants::one<ELEMENTTYPE>() );
                    return *this;
                }

                /**
                 * @brief Subtracts a scalar constant from every element in place.
                 * @param other Scalar value to subtract.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& operator-=(
                    const ELEMENTTYPE& other ) {
                    this->add( -other );
                    return *this;
                }

                /**
                 * @brief Multiplies element-wise by another vector in place.
                 * @param other Vector of element-wise multipliers.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& operator*=(
                    const abstract_vector<ELEMENTTYPE>& other ) {
                    this->scale( other );
                    return *this;
                }

                /**
                 * @brief Multiplies every element by a scalar in place.
                 * @param other Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& operator*=(
                    const ELEMENTTYPE& other ) {
                    this->scale( other );
                    return *this;
                }

                /**
                 * @brief Divides every element by a scalar in place.
                 * @param other Scalar divisor.
                 * @return Reference to `*this`.
                 */
                virtual abstract_vector<ELEMENTTYPE>& operator/=(
                    const ELEMENTTYPE& other ) {
                    this->scale( NCPA::constants::one<ELEMENTTYPE>() / other );
                    return *this;
                }

                /**
                 * @brief Mutable element access operator.
                 * @param i Zero-based element index.
                 * @return Reference to element `i`.
                 */
                virtual ELEMENTTYPE& operator[]( size_t i ) {
                    return get( i );
                }

                /**
                 * @brief Const element access operator.
                 * @param i Zero-based element index.
                 * @return Const reference to element `i`.
                 */
                virtual const ELEMENTTYPE& operator[]( size_t i ) const {
                    return get( i );
                }

                /**
                 * @brief Equality comparison operator between two `abstract_vector` instances.
                 * @param a Left-hand vector.
                 * @param b Right-hand vector.
                 * @return `true` if `a.equals(b)`.
                 */
                friend bool operator==(
                    const abstract_vector<ELEMENTTYPE>& a,
                    const abstract_vector<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                /**
                 * @brief Inequality comparison operator between two `abstract_vector` instances.
                 * @param a Left-hand vector.
                 * @param b Right-hand vector.
                 * @return `true` if `!a.equals(b)`.
                 */
                friend bool operator!=(
                    const abstract_vector<ELEMENTTYPE>& a,
                    const abstract_vector<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                /**
                 * @brief Returns the sorted union of nonzero indices of `*this` and `b`.
                 * @param b Second vector.
                 * @return Sorted vector of indices that are nonzero in either vector.
                 */
                virtual std::vector<size_t> nonzero_index_union(
                    const abstract_vector<ELEMENTTYPE>& b ) const {
                    auto nz_a = nonzero_indices();
                    auto nz_b = b.nonzero_indices();
                    std::vector<size_t> keep;
                    std::set_union( nz_a.cbegin(), nz_a.cend(), nz_b.cbegin(),
                                    nz_b.cend(), std::back_inserter( keep ) );
                    return keep;
                }

                /**
                 * @brief Returns the sorted intersection of nonzero indices of `*this` and `b`.
                 * @param b Second vector.
                 * @return Sorted vector of indices that are nonzero in both vectors.
                 */
                virtual std::vector<size_t> nonzero_index_intersection(
                    const abstract_vector<ELEMENTTYPE>& b ) const {
                    auto nz_a = nonzero_indices();
                    auto nz_b = b.nonzero_indices();
                    std::vector<size_t> keep;
                    std::set_intersection( nz_a.cbegin(), nz_a.cend(),
                                           nz_b.cbegin(), nz_b.cend(),
                                           std::back_inserter( keep ) );
                    return keep;
                }
        };

    }  // namespace linear
}  // namespace NCPA

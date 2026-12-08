/**
 * @file NCPA/linearalgebra/dense_vector.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Contiguous dense vector implementation of `abstract_vector`.
 *
 * Implements `NCPA::linear::dense_vector`, backed by a contiguous
 * `std::vector<ELEMENTTYPE>`, providing fast element access, vector arithmetic,
 * norms, inner products, slicing, and raw-pointer access.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/dense_vector.hpp"
 *
 * NCPA::linear::dense_vector<double> v( { 1.0, 2.0, 3.0 } );
 * v.scale( 2.0 );
 * double n = v.norm();
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <initializer_list>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace NCPA {
    namespace linear {

        /**
         * @brief Contiguous dense vector backend implementing `abstract_vector`.
         * @tparam ELEMENTTYPE Numeric element type (floating-point or complex).
         */
        template<typename ELEMENTTYPE>
        class dense_vector<
            ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>>
            : public Cloneable<dense_vector<ELEMENTTYPE>,
                               abstract_vector<ELEMENTTYPE>> {
            public:
                using abstract_vector<ELEMENTTYPE>::splice;

                /**
                 * @brief Default constructor creating an empty dense vector.
                 */
                dense_vector() = default;

                /**
                 * @brief Constructs a dense vector copied from a `std::vector`.
                 * @param v Source elements.
                 */
                dense_vector( const std::vector<ELEMENTTYPE>& v ) :
                    _elements( v ) {}

                /**
                 * @brief Constructs a zero-initialized dense vector of length `n`.
                 * @param n Number of elements.
                 */
                explicit dense_vector( size_t n ) :
                    _elements( n, NCPA::constants::zero<ELEMENTTYPE>() ) {}

                /**
                 * @brief Constructs a dense vector copied from a raw C array.
                 * @param n Number of elements.
                 * @param vals Pointer to source array of length `n`.
                 */
                dense_vector( size_t n, const ELEMENTTYPE *vals ) {
                    set( n, vals );
                }

                /**
                 * @brief Constructs a dense vector from an initializer list.
                 * @param v Initializer list of element values.
                 */
                dense_vector( const std::initializer_list<ELEMENTTYPE>& v ) :
                    _elements( v ) {}

                /**
                 * @brief Copy constructor.
                 * @param other Dense vector to copy.
                 */
                dense_vector( const dense_vector<ELEMENTTYPE>& other ) :
                    _elements( other._elements ) {}

                /**
                 * @brief Move constructor.
                 * @param source Dense vector to move from.
                 */
                dense_vector( dense_vector<ELEMENTTYPE>&& source ) noexcept :
                    _elements( std::move( source._elements ) ) {}

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~dense_vector() = default;

                /**
                 * @brief Exchanges the contents of two dense vectors.
                 * @param a First vector.
                 * @param b Second vector.
                 */
                friend void swap( dense_vector<ELEMENTTYPE>& a,
                                  dense_vector<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<abstract_vector<ELEMENTTYPE>&>( a ),
                          static_cast<abstract_vector<ELEMENTTYPE>&>( b ) );
                    swap( a._elements, b._elements );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Value to assign from.
                 * @return Reference to `*this`.
                 */
                dense_vector<ELEMENTTYPE>& operator=(
                    dense_vector<ELEMENTTYPE> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Returns a mutable pointer to the underlying contiguous buffer.
                 * @return Pointer to the first element (or nullptr if empty).
                 */
                ELEMENTTYPE *data() noexcept { return _elements.data(); }

                /**
                 * @brief Returns a const pointer to the underlying contiguous buffer.
                 * @return Const pointer to the first element (or nullptr if empty).
                 */
                const ELEMENTTYPE *data() const noexcept {
                    return _elements.data();
                }

                /**
                 * @brief Replaces contents from a raw array of length `n`.
                 * @param n Number of elements.
                 * @param val Pointer to source elements.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& set(
                    size_t n, const ELEMENTTYPE *val ) override {
                    _elements.assign( val, val + n );
                    return *this;
                }

                /**
                 * @brief Replaces contents from a `std::vector`.
                 * @param v Source vector.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& set(
                    const std::vector<ELEMENTTYPE>& v ) override {
                    _elements = v;
                    return *this;
                }

                /**
                 * @brief Assigns `val` to every element in the vector.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& set(
                    ELEMENTTYPE val ) override {
                    std::fill( _elements.begin(), _elements.end(), val );
                    return *this;
                }

                /**
                 * @brief Quality-control hook (no-op for dense storage).
                 */
                virtual void qc() override {}

                /**
                 * @brief Returns the number of elements in the vector.
                 * @return Vector length.
                 */
                virtual size_t size() const override {
                    return _elements.size();
                }

                /**
                 * @brief Sets all elements to zero.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& zero() override {
                    return set( _zero );
                }

                /**
                 * @brief Sets element `n` to zero.
                 * @param n Zero-based index.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                virtual dense_vector<ELEMENTTYPE>& zero( size_t n ) override {
                    return set( n, _zero );
                }

                /**
                 * @brief Sets all elements at the given indices to zero.
                 * @param n Vector of zero-based indices.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If any index is out of bounds.
                 */
                virtual dense_vector<ELEMENTTYPE>& zero(
                    const std::vector<size_t>& n ) override {
                    for (size_t idx : n) {
                        _elements.at( idx ) = _zero;
                    }
                    return *this;
                }

                /**
                 * @brief Sets all elements at the given indices to zero.
                 * @param n Initializer list of zero-based indices.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If any index is out of bounds.
                 */
                virtual dense_vector<ELEMENTTYPE>& zero(
                    std::initializer_list<size_t> n ) override {
                    for (size_t idx : n) {
                        _elements.at( idx ) = _zero;
                    }
                    return *this;
                }

                /**
                 * @brief Checks whether every element is zero.
                 * @return `true` if all elements are zero, `false` otherwise.
                 */
                virtual bool is_zero() const override {
                    for (const auto& v : _elements) {
                        if (!NCPA::constants::is_zero( v )) {
                            return false;
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether element `ind` is zero.
                 * @param ind Zero-based element index.
                 * @return `true` if element `ind` is zero.
                 * @throws std::out_of_range If `ind >= size()`.
                 */
                virtual bool is_zero( size_t ind ) const override {
                    return NCPA::constants::is_zero( _elements.at( ind ) );
                }

                /**
                 * @brief Returns a map of all nonzero `(index, value)` pairs.
                 * @return Ordered map of nonzero entries.
                 */
                virtual std::map<size_t, ELEMENTTYPE> nonzero()
                    const override {
                    std::map<size_t, ELEMENTTYPE> nz;
                    for (size_t i = 0; i < _elements.size(); ++i) {
                        if (!NCPA::constants::is_zero( _elements[ i ] )) {
                            nz.emplace_hint( nz.end(), i, _elements[ i ] );
                        }
                    }
                    return nz;
                }

                /**
                 * @brief Returns sorted indices of all nonzero elements.
                 * @return Vector of zero-based nonzero indices.
                 */
                virtual std::vector<size_t> nonzero_indices() const override {
                    std::vector<size_t> nz;
                    for (size_t i = 0; i < _elements.size(); ++i) {
                        if (!NCPA::constants::is_zero( _elements[ i ] )) {
                            nz.push_back( i );
                        }
                    }
                    return nz;
                }

                /**
                 * @brief Zeroes elements with magnitude strictly less than `std::abs(tol)`.
                 * @param tol Tolerance threshold.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& clean(
                    ELEMENTTYPE tol ) override {
                    const auto atol = std::abs( tol );
                    for (auto& v : _elements) {
                        if (std::abs( v ) < atol) {
                            v = _zero;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Counts the number of nonzero entries in the vector.
                 * @return Number of nonzero elements.
                 */
                virtual size_t count_nonzero_indices() const override {
                    size_t count = 0;
                    for (const auto& v : _elements) {
                        if (!NCPA::constants::is_zero( v )) {
                            ++count;
                        }
                    }
                    return count;
                }

                /**
                 * @brief Returns a const reference to element `n` with bounds checking.
                 * @param n Zero-based element index.
                 * @return Const reference to element `n`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                virtual const ELEMENTTYPE& get( size_t n ) const override {
                    return _elements.at( n );
                }

                /**
                 * @brief Returns a mutable reference to element `n` with bounds checking.
                 * @param n Zero-based element index.
                 * @return Reference to element `n`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                virtual ELEMENTTYPE& get( size_t n ) override {
                    return _elements.at( n );
                }

                /**
                 * @brief Returns a copy of the internal `std::vector`.
                 * @return Dense `std::vector` of elements.
                 */
                virtual std::vector<ELEMENTTYPE> as_std() const override {
                    return _elements;
                }

                /**
                 * @brief Clears all elements, setting size to zero.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& clear() override {
                    _elements.clear();
                    return *this;
                }

                /**
                 * @brief Resizes the vector to `n` elements, zero-filling any new entries.
                 * @param n New vector length.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& resize(
                    size_t n ) override {
                    _elements.resize( n, _zero );
                    return *this;
                }

                /**
                 * @brief Copies vector contents into a raw array, allocating if `n == 0`.
                 * @param n In/out array length (if 0, set to `size()` and `vals` is reallocated).
                 * @param vals Pointer to destination buffer.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `n != 0 && n != size()`.
                 */
                virtual dense_vector<ELEMENTTYPE>& as_array(
                    size_t& n, ELEMENTTYPE *& vals ) override {
                    if (n == 0) {
                        n = size();
                        delete[] vals;
                        vals = new ELEMENTTYPE[ n ];
                    } else if (n != size()) {
                        throw std::invalid_argument(
                            "Size mismatch between vector and target array" );
                    }
                    std::copy( _elements.cbegin(), _elements.cend(), vals );
                    return *this;
                }

                /**
                 * @brief Assigns `val` to element `n` with bounds checking.
                 * @param n Zero-based index.
                 * @param val Value to store.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                virtual dense_vector<ELEMENTTYPE>& set(
                    size_t n, ELEMENTTYPE val ) override {
                    if (n >= _elements.size()) {
                        std::ostringstream oss;
                        oss << "Element " << n
                            << " out of range for vector of size "
                            << _elements.size();
                        throw std::out_of_range( oss.str() );
                    }
                    _elements[ n ] = val;
                    return *this;
                }

                /**
                 * @brief Scales every element by `val` in place.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    if (NCPA::constants::is_zero( val )) {
                        std::fill( _elements.begin(), _elements.end(), _zero );
                    } else {
                        for (auto& v : _elements) {
                            v *= val;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Scales this vector element-wise by `b` in place.
                 * @param b Vector of element-wise multipliers.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                virtual dense_vector<ELEMENTTYPE>& scale(
                    const abstract_vector<ELEMENTTYPE>& b ) override {
                    _check_same_size( b );
                    if (const auto *db
                        = dynamic_cast<const dense_vector<ELEMENTTYPE> *>(
                            &b )) {
                        for (size_t i = 0; i < _elements.size(); ++i) {
                            _elements[ i ] *= db->_elements[ i ];
                        }
                    } else {
                        for (size_t i = 0; i < _elements.size(); ++i) {
                            _elements[ i ] *= b.get( i );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Computes the unconjugated dot product with `b`.
                 * @param b Right-hand vector operand.
                 * @return Bilinear dot product \f$ \sum_i a_i b_i \f$.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                virtual ELEMENTTYPE dot(
                    const abstract_vector<ELEMENTTYPE>& b ) const override {
                    _check_same_size( b );
                    ELEMENTTYPE product = _zero;
                    if (const auto *db
                        = dynamic_cast<const dense_vector<ELEMENTTYPE> *>(
                            &b )) {
                        for (size_t i = 0; i < _elements.size(); ++i) {
                            product += _elements[ i ] * db->_elements[ i ];
                        }
                    } else {
                        for (size_t i = 0; i < _elements.size(); ++i) {
                            product += _elements[ i ] * b.get( i );
                        }
                    }
                    return product;
                }

                /**
                 * @brief Computes the Hermitian inner product \f$ \sum_i \overline{a_i} b_i \f$.
                 * @param b Right-hand vector operand.
                 * @return Scalar Hermitian inner product.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                virtual ELEMENTTYPE hermitian_dot(
                    const abstract_vector<ELEMENTTYPE>& b ) const override {
                    _check_same_size( b );
                    ELEMENTTYPE product = _zero;
                    if (const auto *db
                        = dynamic_cast<const dense_vector<ELEMENTTYPE> *>(
                            &b )) {
                        for (size_t i = 0; i < _elements.size(); ++i) {
                            if constexpr (NCPA::types::is_complex_v<
                                              ELEMENTTYPE>) {
                                product += std::conj( _elements[ i ] )
                                         * db->_elements[ i ];
                            } else {
                                product += _elements[ i ] * db->_elements[ i ];
                            }
                        }
                    } else {
                        for (size_t i = 0; i < _elements.size(); ++i) {
                            if constexpr (NCPA::types::is_complex_v<
                                              ELEMENTTYPE>) {
                                product += std::conj( _elements[ i ] )
                                         * b.get( i );
                            } else {
                                product += _elements[ i ] * b.get( i );
                            }
                        }
                    }
                    return product;
                }

                /**
                 * @brief Computes the Euclidean (L2) norm of the vector.
                 * @return Non-negative Euclidean norm.
                 */
                virtual double norm() const override {
                    double sum_sq = 0.0;
                    for (const auto& elem : _elements) {
                        if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                            sum_sq += static_cast<double>( std::norm( elem ) );
                        } else {
                            double v = static_cast<double>( elem );
                            sum_sq  += v * v;
                        }
                    }
                    return std::sqrt( sum_sq );
                }

                /**
                 * @brief Conjugates all elements in place (no-op for real types).
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& conjugate() override {
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (auto& elem : _elements) {
                            elem = std::conj( elem );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Adds `modifier * b` to this vector in place.
                 * @param b Vector to add.
                 * @param modifier Scalar multiplier for `b` (default 1.0).
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                virtual dense_vector<ELEMENTTYPE>& add(
                    const abstract_vector<ELEMENTTYPE>& b,
                    ELEMENTTYPE modifier = 1.0 ) override {
                    _check_same_size( b );
                    if (const auto *db
                        = dynamic_cast<const dense_vector<ELEMENTTYPE> *>(
                            &b )) {
                        for (size_t i = 0; i < _elements.size(); ++i) {
                            _elements[ i ] += db->_elements[ i ] * modifier;
                        }
                    } else {
                        for (size_t i = 0; i < _elements.size(); ++i) {
                            _elements[ i ] += b.get( i ) * modifier;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Adds scalar `b` to every element in place.
                 * @param b Scalar offset.
                 * @return Reference to `*this`.
                 */
                virtual dense_vector<ELEMENTTYPE>& add(
                    ELEMENTTYPE b ) override {
                    for (auto& v : _elements) {
                        v += b;
                    }
                    return *this;
                }

                /**
                 * @brief Returns a mutable iterator to the beginning of the vector.
                 * @return Mutable begin iterator.
                 */
                typename std::vector<ELEMENTTYPE>::iterator begin() noexcept {
                    return _elements.begin();
                }

                /**
                 * @brief Returns a mutable iterator past the end of the vector.
                 * @return Mutable end iterator.
                 */
                typename std::vector<ELEMENTTYPE>::iterator end() noexcept {
                    return _elements.end();
                }

                /**
                 * @brief Returns a const iterator to the beginning of the vector.
                 * @return Const begin iterator.
                 */
                typename std::vector<ELEMENTTYPE>::const_iterator cbegin()
                    const noexcept {
                    return _elements.cbegin();
                }

                /**
                 * @brief Returns a const iterator past the end of the vector.
                 * @return Const end iterator.
                 */
                typename std::vector<ELEMENTTYPE>::const_iterator cend()
                    const noexcept {
                    return _elements.cend();
                }

                /**
                 * @brief Equality comparison operator between two dense vectors.
                 * @param a Left-hand vector.
                 * @param b Right-hand vector.
                 * @return `true` if equal.
                 */
                friend bool operator==( const dense_vector<ELEMENTTYPE>& a,
                                        const dense_vector<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                /**
                 * @brief Inequality comparison operator between two dense vectors.
                 * @param a Left-hand vector.
                 * @param b Right-hand vector.
                 * @return `true` if not equal.
                 */
                friend bool operator!=( const dense_vector<ELEMENTTYPE>& a,
                                        const dense_vector<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                friend class dense_matrix<ELEMENTTYPE>;

                /**
                 * @brief Extracts a contiguous slice `[start, start + elements)` as a new dense vector.
                 * @param start Zero-based start index.
                 * @param elements Number of elements to extract.
                 * @return Owning pointer to the extracted `dense_vector`.
                 * @throws std::range_error If the requested slice exceeds `size()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    subvector( size_t start, size_t elements ) const override {
                    if (start > this->size()
                        || elements > this->size() - start) {
                        throw std::range_error(
                            "Requested segment extends past end of vector" );
                    }
                    return std::make_unique<dense_vector<ELEMENTTYPE>>(
                        elements, _elements.data() + start );
                }

                /**
                 * @brief Copies `elements` entries from `v` into `*this` starting at `start`, resizing if needed.
                 * @param v Source vector.
                 * @param start Destination start index.
                 * @param elements Number of elements to copy.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `elements > v.size()`.
                 */
                virtual dense_vector<ELEMENTTYPE>& splice(
                    const abstract_vector<ELEMENTTYPE>& v, size_t start,
                    size_t elements ) override {
                    if (elements > v.size()) {
                        throw std::out_of_range(
                            "splice: requested elements exceed source vector "
                            "size" );
                    }
                    const size_t last = start + elements;
                    if (last > this->size()) {
                        this->resize( last );
                    }
                    for (size_t i = 0; i < elements; ++i) {
                        _elements[ start + i ] = v.get( i );
                    }
                    return *this;
                }

            protected:
                void _check_same_size(
                    const abstract_vector<ELEMENTTYPE>& b ) const {
                    if (b.size() != size()) {
                        throw std::invalid_argument(
                            "Operation requires vectors to be the same size" );
                    }
                }

                std::vector<ELEMENTTYPE> _elements;
                const ELEMENTTYPE _zero = NCPA::constants::zero<ELEMENTTYPE>();
        };

    }  // namespace linear
}  // namespace NCPA

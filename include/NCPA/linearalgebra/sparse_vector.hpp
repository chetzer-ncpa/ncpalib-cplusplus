/**
 * @file NCPA/linearalgebra/sparse_vector.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Ordered-map sparse vector implementation of `abstract_vector`.
 *
 * Implements `NCPA::linear::sparse_vector`, storing only nonzero entries in a
 * `std::map<size_t, ELEMENTTYPE>` alongside a logical capacity, enabling memory-
 * and compute-efficient sparse vector operations.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/sparse_vector.hpp"
 *
 * NCPA::linear::sparse_vector<double> sv( 100 );
 * sv.set( 10, 3.5 ).set( 42, -1.25 );
 * size_t nnz = sv.count_nonzero_indices(); // 2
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
         * @brief Ordered-map sparse vector backend implementing `abstract_vector`.
         * @tparam ELEMENTTYPE Numeric element type (floating-point or complex).
         */
        template<typename ELEMENTTYPE>
        class sparse_vector<
            ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>>
            : public Cloneable<sparse_vector<ELEMENTTYPE>,
                               abstract_vector<ELEMENTTYPE>> {
            public:
                using abstract_vector<ELEMENTTYPE>::splice;

                /**
                 * @brief Default constructor creating an empty sparse vector.
                 */
                sparse_vector() = default;

                /**
                 * @brief Constructs a sparse vector from a dense `std::vector`, storing only nonzeros.
                 * @param v Source elements.
                 */
                sparse_vector( const std::vector<ELEMENTTYPE>& v ) { set( v ); }

                /**
                 * @brief Constructs an all-zero sparse vector of logical length `n`.
                 * @param n Logical vector size.
                 */
                explicit sparse_vector( size_t n ) : _capacity( n ) {}

                /**
                 * @brief Constructs a sparse vector from an initializer list.
                 * @param v Initializer list of element values.
                 */
                sparse_vector( const std::initializer_list<ELEMENTTYPE>& v ) :
                    sparse_vector( std::vector<ELEMENTTYPE>( v ) ) {}

                /**
                 * @brief Copy constructor.
                 * @param other Sparse vector to copy.
                 */
                sparse_vector( const sparse_vector<ELEMENTTYPE>& other ) :
                    _capacity( other._capacity ),
                    _elements( other._elements ) {}

                /**
                 * @brief Move constructor.
                 * @param source Sparse vector to move from.
                 */
                sparse_vector( sparse_vector<ELEMENTTYPE>&& source ) noexcept :
                    _capacity( source._capacity ),
                    _elements( std::move( source._elements ) ) {
                    source._capacity = 0;
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~sparse_vector() = default;

                /**
                 * @brief Exchanges the contents of two sparse vectors.
                 * @param a First vector.
                 * @param b Second vector.
                 */
                friend void swap( sparse_vector<ELEMENTTYPE>& a,
                                  sparse_vector<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<abstract_vector<ELEMENTTYPE>&>( a ),
                          static_cast<abstract_vector<ELEMENTTYPE>&>( b ) );
                    swap( a._elements, b._elements );
                    swap( a._capacity, b._capacity );
                }

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Value to assign from.
                 * @return Reference to `*this`.
                 */
                sparse_vector<ELEMENTTYPE>& operator=(
                    sparse_vector<ELEMENTTYPE> other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Replaces contents from a raw array of length `n`, storing only nonzeros.
                 * @param n Number of elements.
                 * @param val Pointer to source array.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& set(
                    size_t n, const ELEMENTTYPE *val ) override {
                    clear();
                    for (size_t i = 0; i < n; ++i) {
                        if (!NCPA::constants::is_zero( val[ i ] )) {
                            _elements.emplace_hint( _elements.end(), i,
                                                    val[ i ] );
                        }
                    }
                    _capacity = n;
                    return *this;
                }

                /**
                 * @brief Replaces contents from a `std::vector`, storing only nonzeros.
                 * @param v Source elements.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& set(
                    const std::vector<ELEMENTTYPE>& v ) override {
                    return set( v.size(), v.data() );
                }

                /**
                 * @brief Assigns `val` to every logical position in the vector.
                 * @param val Fill value (clears the internal map if zero).
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& set(
                    ELEMENTTYPE val ) override {
                    if (NCPA::constants::is_zero( val )) {
                        _elements.clear();
                    } else {
                        _elements.clear();
                        for (size_t i = 0; i < _capacity; ++i) {
                            _elements.emplace_hint( _elements.end(), i, val );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Returns the logical length of the vector.
                 * @return Logical vector size.
                 */
                virtual size_t size() const override { return _capacity; }

                /**
                 * @brief Returns a const reference to element `n` (returning zero if not stored).
                 * @param n Zero-based element index.
                 * @return Const reference to element `n`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                virtual const ELEMENTTYPE& get( size_t n ) const override {
                    _check_out_of_range( n );
                    auto it = _elements.find( n );
                    return ( it != _elements.cend() ) ? it->second : _zero;
                }

                /**
                 * @brief Returns a mutable reference to element `n`, inserting a zero entry if absent.
                 * @param n Zero-based element index.
                 * @return Mutable reference to element `n`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                virtual ELEMENTTYPE& get( size_t n ) override {
                    _check_out_of_range( n );
                    auto [ it, inserted ] = _elements.emplace( n, _zero );
                    return it->second;
                }

                /**
                 * @brief Materializes the sparse vector as a dense `std::vector`.
                 * @return Dense `std::vector` of length `size()`.
                 */
                virtual std::vector<ELEMENTTYPE> as_std() const override {
                    std::vector<ELEMENTTYPE> v( _capacity, _zero );
                    for (const auto& kv : _elements) {
                        v[ kv.first ] = kv.second;
                    }
                    return v;
                }

                /**
                 * @brief Removes all stored entries and resets logical size to zero.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& clear() override {
                    _elements.clear();
                    _capacity = 0;
                    return *this;
                }

                /**
                 * @brief Resizes the logical length to `n`, erasing entries with index `>= n`.
                 * @param n New logical length.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& resize(
                    size_t n ) override {
                    if (n == 0) {
                        _elements.clear();
                    } else if (n < _capacity) {
                        _elements.erase( _elements.lower_bound( n ),
                                         _elements.end() );
                    }
                    _capacity = n;
                    return *this;
                }

                /**
                 * @brief Exports vector contents to a dense C array, allocating if `n == 0`.
                 * @param n In/out array length.
                 * @param vals Pointer to destination buffer.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `n != 0 && n != size()`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& as_array(
                    size_t& n, ELEMENTTYPE *& vals ) override {
                    if (n == 0) {
                        n = size();
                        delete[] vals;
                        vals = new ELEMENTTYPE[ n ];
                    } else if (n != size()) {
                        throw std::invalid_argument(
                            "Size mismatch between vector and target array" );
                    }
                    std::fill( vals, vals + n, _zero );
                    for (const auto& kv : _elements) {
                        vals[ kv.first ] = kv.second;
                    }
                    return *this;
                }

                /**
                 * @brief Sets element `n` to `val`, erasing it from the map if zero.
                 * @param n Zero-based index.
                 * @param val Value to assign.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& set(
                    size_t n, ELEMENTTYPE val ) override {
                    _check_out_of_range( n );
                    if (NCPA::constants::is_zero( val )) {
                        _elements.erase( n );
                    } else {
                        _elements[ n ] = val;
                    }
                    return *this;
                }

                /**
                 * @brief Scales all nonzero entries by `val` in place.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& scale(
                    ELEMENTTYPE val ) override {
                    if (NCPA::constants::is_zero( val )) {
                        _elements.clear();
                    } else {
                        for (auto& kv : _elements) {
                            kv.second *= val;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Multiplies stored entries element-wise by `b`, pruning resulting zeros.
                 * @param b Vector of element-wise multipliers.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& scale(
                    const abstract_vector<ELEMENTTYPE>& b ) override {
                    _check_same_size( b );
                    for (auto it = _elements.begin(); it != _elements.end();) {
                        it->second *= b.get( it->first );
                        if (NCPA::constants::is_zero( it->second )) {
                            it = _elements.erase( it );
                        } else {
                            ++it;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Computes the unconjugated dot product with `b`.
                 * @param b Right-hand vector operand.
                 * @return Scalar dot product \f$ \sum_i a_i b_i \f$.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                virtual ELEMENTTYPE dot(
                    const abstract_vector<ELEMENTTYPE>& b ) const override {
                    if (const auto *derived
                        = dynamic_cast<const sparse_vector<ELEMENTTYPE> *>(
                            &b )) {
                        return _sparse_dot( *derived );
                    }
                    _check_same_size( b );
                    ELEMENTTYPE product = _zero;
                    for (const auto& kv : _elements) {
                        product += kv.second * b.get( kv.first );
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
                    if (const auto *sb
                        = dynamic_cast<const sparse_vector<ELEMENTTYPE> *>(
                            &b )) {
                        auto a_it = _elements.cbegin();
                        auto b_it = sb->_elements.cbegin();
                        while (a_it != _elements.cend()
                               && b_it != sb->_elements.cend()) {
                            if (a_it->first == b_it->first) {
                                if constexpr (NCPA::types::is_complex_v<
                                                  ELEMENTTYPE>) {
                                    product += std::conj( a_it->second )
                                             * b_it->second;
                                } else {
                                    product += a_it->second * b_it->second;
                                }
                                ++a_it;
                                ++b_it;
                            } else if (a_it->first < b_it->first) {
                                ++a_it;
                            } else {
                                ++b_it;
                            }
                        }
                    } else {
                        for (const auto& kv : _elements) {
                            if constexpr (NCPA::types::is_complex_v<
                                              ELEMENTTYPE>) {
                                product
                                    += std::conj( kv.second ) * b.get( kv.first );
                            } else {
                                product += kv.second * b.get( kv.first );
                            }
                        }
                    }
                    return product;
                }

                /**
                 * @brief Computes the Euclidean (L2) norm over stored nonzero elements.
                 * @return Non-negative Euclidean norm.
                 */
                virtual double norm() const override {
                    double sum_sq = 0.0;
                    for (const auto& kv : _elements) {
                        if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                            sum_sq
                                += static_cast<double>( std::norm( kv.second ) );
                        } else {
                            double v = static_cast<double>( kv.second );
                            sum_sq  += v * v;
                        }
                    }
                    return std::sqrt( sum_sq );
                }

                /**
                 * @brief Conjugates all stored elements in place (no-op for real types).
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& conjugate() override {
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (auto& kv : _elements) {
                            kv.second = std::conj( kv.second );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Computes the unconjugated dot product with another `sparse_vector` using merge iteration.
                 * @param b Right-hand sparse vector operand.
                 * @return Scalar dot product.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                ELEMENTTYPE _sparse_dot(
                    const sparse_vector<ELEMENTTYPE>& b ) const {
                    _check_same_size( b );
                    ELEMENTTYPE product = _zero;
                    auto a_it           = _elements.cbegin();
                    auto b_it           = b._elements.cbegin();
                    while (a_it != _elements.cend()
                           && b_it != b._elements.cend()) {
                        if (a_it->first == b_it->first) {
                            product += a_it->second * b_it->second;
                            ++a_it;
                            ++b_it;
                        } else if (a_it->first < b_it->first) {
                            ++a_it;
                        } else {
                            ++b_it;
                        }
                    }
                    return product;
                }

                /**
                 * @brief Returns an ordered map of all nonzero `(index, value)` entries.
                 * @return Map of nonzero entries.
                 */
                virtual std::map<size_t, ELEMENTTYPE> nonzero()
                    const override {
                    std::map<size_t, ELEMENTTYPE> nz;
                    for (const auto& kv : _elements) {
                        if (!NCPA::constants::is_zero( kv.second )) {
                            nz.emplace_hint( nz.end(), kv.first, kv.second );
                        }
                    }
                    return nz;
                }

                /**
                 * @brief Returns sorted indices of all nonzero entries.
                 * @return Vector of zero-based nonzero indices.
                 */
                virtual std::vector<size_t> nonzero_indices() const override {
                    std::vector<size_t> nz;
                    nz.reserve( _elements.size() );
                    for (const auto& kv : _elements) {
                        if (!NCPA::constants::is_zero( kv.second )) {
                            nz.push_back( kv.first );
                        }
                    }
                    return nz;
                }

                /**
                 * @brief Counts the number of nonzero entries in the vector.
                 * @return Count of nonzero entries.
                 */
                virtual size_t count_nonzero_indices() const override {
                    size_t count = 0;
                    for (const auto& kv : _elements) {
                        if (!NCPA::constants::is_zero( kv.second )) {
                            ++count;
                        }
                    }
                    return count;
                }

                /**
                 * @brief Prunes any explicitly stored zero entries from the internal map.
                 */
                virtual void qc() override { _verify_nonzero(); }

                /**
                 * @brief Checks whether every element of the vector is zero.
                 * @return `true` if all elements are zero.
                 */
                virtual bool is_zero() const override {
                    for (const auto& kv : _elements) {
                        if (!NCPA::constants::is_zero( kv.second )) {
                            return false;
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether element `index` is zero.
                 * @param index Zero-based element index.
                 * @return `true` if absent or zero.
                 */
                virtual bool is_zero( size_t index ) const override {
                    auto it = _elements.find( index );
                    return ( it == _elements.cend()
                             || NCPA::constants::is_zero( it->second ) );
                }

                /**
                 * @brief Sets all elements to zero without changing logical size.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& zero() override {
                    _elements.clear();
                    return *this;
                }

                /**
                 * @brief Sets element `n` to zero by erasing it from the map.
                 * @param n Zero-based index.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& zero( size_t n ) override {
                    _erase( n );
                    return *this;
                }

                /**
                 * @brief Sets all elements at the given indices to zero.
                 * @param n Vector of zero-based indices.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& zero(
                    const std::vector<size_t>& n ) override {
                    for (size_t idx : n) {
                        _erase( idx );
                    }
                    return *this;
                }

                /**
                 * @brief Sets all elements at the given indices to zero.
                 * @param n Initializer list of zero-based indices.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& zero(
                    std::initializer_list<size_t> n ) override {
                    for (size_t idx : n) {
                        _erase( idx );
                    }
                    return *this;
                }

                /**
                 * @brief Erases entries with magnitude strictly less than `std::abs(tol)`.
                 * @param tol Tolerance threshold.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& clean(
                    ELEMENTTYPE tol ) override {
                    const auto atol = std::abs( tol );
                    for (auto it = _elements.begin(); it != _elements.end();) {
                        if (std::abs( it->second ) < atol) {
                            it = _elements.erase( it );
                        } else {
                            ++it;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Adds `modifier * b` to this vector in place.
                 * @param b Vector to add.
                 * @param modifier Scalar multiplier applied to `b` (default 1.0).
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& add(
                    const abstract_vector<ELEMENTTYPE>& b,
                    ELEMENTTYPE modifier = 1.0 ) override {
                    _check_same_size( b );
                    if (NCPA::constants::is_zero( modifier )) {
                        return *this;
                    }
                    if (&b == this) {
                        return this->scale(
                            NCPA::constants::one<ELEMENTTYPE>() + modifier );
                    }
                    if (const auto *sb
                        = dynamic_cast<const sparse_vector<ELEMENTTYPE> *>(
                            &b )) {
                        for (const auto& kv : sb->_elements) {
                            const ELEMENTTYPE cur
                                = static_cast<const sparse_vector&>( *this )
                                      .get( kv.first );
                            set( kv.first, cur + kv.second * modifier );
                        }
                    } else {
                        for (const auto& kv : b.nonzero()) {
                            const ELEMENTTYPE cur
                                = static_cast<const sparse_vector&>( *this )
                                      .get( kv.first );
                            set( kv.first, cur + kv.second * modifier );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Adds scalar `b` to every logical element in place.
                 * @param b Scalar value to add.
                 * @return Reference to `*this`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& add(
                    ELEMENTTYPE b ) override {
                    if (NCPA::constants::is_zero( b )) {
                        return *this;
                    }
                    for (size_t i = 0; i < _capacity; ++i) {
                        const ELEMENTTYPE cur
                            = static_cast<const sparse_vector&>( *this )
                                  .get( i );
                        set( i, cur + b );
                    }
                    return *this;
                }

                /**
                 * @brief Returns a mutable iterator to the first stored `(index, value)` entry.
                 * @return Mutable map begin iterator.
                 */
                typename std::map<size_t, ELEMENTTYPE>::iterator
                    begin() noexcept {
                    return _elements.begin();
                }

                /**
                 * @brief Returns a mutable iterator past the last stored entry.
                 * @return Mutable map end iterator.
                 */
                typename std::map<size_t, ELEMENTTYPE>::iterator
                    end() noexcept {
                    return _elements.end();
                }

                /**
                 * @brief Returns a const iterator to the first stored `(index, value)` entry.
                 * @return Const map begin iterator.
                 */
                typename std::map<size_t, ELEMENTTYPE>::const_iterator cbegin()
                    const noexcept {
                    return _elements.cbegin();
                }

                /**
                 * @brief Returns a const iterator past the last stored entry.
                 * @return Const map end iterator.
                 */
                typename std::map<size_t, ELEMENTTYPE>::const_iterator cend()
                    const noexcept {
                    return _elements.cend();
                }

                /**
                 * @brief Equality comparison operator between two sparse vectors.
                 * @param a Left-hand vector.
                 * @param b Right-hand vector.
                 * @return `true` if equal.
                 */
                friend bool operator==( const sparse_vector<ELEMENTTYPE>& a,
                                        const sparse_vector<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                /**
                 * @brief Inequality comparison operator between two sparse vectors.
                 * @param a Left-hand vector.
                 * @param b Right-hand vector.
                 * @return `true` if not equal.
                 */
                friend bool operator!=( const sparse_vector<ELEMENTTYPE>& a,
                                        const sparse_vector<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                friend class band_diagonal_matrix<ELEMENTTYPE>;

                /**
                 * @brief Extracts a contiguous slice `[start, start + elements)` as a new sparse vector.
                 * @param start Zero-based start index.
                 * @param elements Number of elements to extract.
                 * @return Owning pointer to the extracted `sparse_vector`.
                 * @throws std::range_error If the requested slice exceeds `size()`.
                 */
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    subvector( size_t start, size_t elements ) const override {
                    if (start > this->size()
                        || elements > this->size() - start) {
                        throw std::range_error(
                            "Requested segment extends past end of vector" );
                    }
                    const size_t last_element = start + elements;
                    auto newPtr
                        = std::make_unique<sparse_vector<ELEMENTTYPE>>(
                            elements );
                    for (auto it = _elements.lower_bound( start );
                         it != _elements.cend() && it->first < last_element;
                         ++it) {
                        if (!NCPA::constants::is_zero( it->second )) {
                            newPtr->set( it->first - start, it->second );
                        }
                    }
                    return newPtr;
                }

                /**
                 * @brief Copies `elements` entries from `v` into `*this` starting at `start`, resizing if needed.
                 * @param v Source vector.
                 * @param start Destination start index.
                 * @param elements Number of elements to copy.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `elements > v.size()`.
                 */
                virtual sparse_vector<ELEMENTTYPE>& splice(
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
                        this->set( start + i, v.get( i ) );
                    }
                    return *this;
                }

            protected:
                void _verify_nonzero() {
                    for (auto it = _elements.begin(); it != _elements.end();) {
                        if (NCPA::constants::is_zero( it->second )) {
                            it = _elements.erase( it );
                        } else {
                            ++it;
                        }
                    }
                }

                void _erase( size_t n ) { _elements.erase( n ); }

                void _check_same_size(
                    const abstract_vector<ELEMENTTYPE>& b ) const {
                    if (b.size() != size()) {
                        throw std::invalid_argument(
                            "Operation requires vectors to be the same size" );
                    }
                }

                void _check_out_of_range( size_t n ) const {
                    if (n >= _capacity) {
                        std::ostringstream oss;
                        oss << "Index " << n
                            << " exceeds range for vector of size "
                            << _capacity;
                        throw std::out_of_range( oss.str() );
                    }
                }

            private:
                size_t _capacity = 0;
                std::map<size_t, ELEMENTTYPE> _elements;
                const ELEMENTTYPE _zero = NCPA::constants::zero<ELEMENTTYPE>();
        };

    }  // namespace linear
}  // namespace NCPA

/**
 * @file sparse_vector.hpp
 * @brief Ordered-map sparse vector implementation of `abstract_vector`.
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

        template<typename ELEMENTTYPE>
        class sparse_vector<
            ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>>
            : public Cloneable<sparse_vector<ELEMENTTYPE>,
                               abstract_vector<ELEMENTTYPE>> {
            public:
                using abstract_vector<ELEMENTTYPE>::splice;

                sparse_vector() = default;

                sparse_vector( const std::vector<ELEMENTTYPE>& v ) { set( v ); }

                explicit sparse_vector( size_t n ) : _capacity( n ) {}

                sparse_vector( const std::initializer_list<ELEMENTTYPE>& v ) :
                    sparse_vector( std::vector<ELEMENTTYPE>( v ) ) {}

                sparse_vector( const sparse_vector<ELEMENTTYPE>& other ) :
                    _capacity( other._capacity ),
                    _elements( other._elements ) {}

                sparse_vector( sparse_vector<ELEMENTTYPE>&& source ) noexcept :
                    _capacity( source._capacity ),
                    _elements( std::move( source._elements ) ) {
                    source._capacity = 0;
                }

                virtual ~sparse_vector() = default;

                friend void swap( sparse_vector<ELEMENTTYPE>& a,
                                  sparse_vector<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<abstract_vector<ELEMENTTYPE>&>( a ),
                          static_cast<abstract_vector<ELEMENTTYPE>&>( b ) );
                    swap( a._elements, b._elements );
                    swap( a._capacity, b._capacity );
                }

                sparse_vector<ELEMENTTYPE>& operator=(
                    sparse_vector<ELEMENTTYPE> other ) {
                    swap( *this, other );
                    return *this;
                }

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

                virtual sparse_vector<ELEMENTTYPE>& set(
                    const std::vector<ELEMENTTYPE>& v ) override {
                    return set( v.size(), v.data() );
                }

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

                virtual size_t size() const override { return _capacity; }

                virtual const ELEMENTTYPE& get( size_t n ) const override {
                    _check_out_of_range( n );
                    auto it = _elements.find( n );
                    return ( it != _elements.cend() ) ? it->second : _zero;
                }

                virtual ELEMENTTYPE& get( size_t n ) override {
                    _check_out_of_range( n );
                    auto [ it, inserted ] = _elements.emplace( n, _zero );
                    return it->second;
                }

                virtual std::vector<ELEMENTTYPE> as_std() const override {
                    std::vector<ELEMENTTYPE> v( _capacity, _zero );
                    for (const auto& kv : _elements) {
                        v[ kv.first ] = kv.second;
                    }
                    return v;
                }

                virtual sparse_vector<ELEMENTTYPE>& clear() override {
                    _elements.clear();
                    _capacity = 0;
                    return *this;
                }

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

                virtual sparse_vector<ELEMENTTYPE>& conjugate() override {
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (auto& kv : _elements) {
                            kv.second = std::conj( kv.second );
                        }
                    }
                    return *this;
                }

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

                virtual size_t count_nonzero_indices() const override {
                    size_t count = 0;
                    for (const auto& kv : _elements) {
                        if (!NCPA::constants::is_zero( kv.second )) {
                            ++count;
                        }
                    }
                    return count;
                }

                virtual void qc() override { _verify_nonzero(); }

                virtual bool is_zero() const override {
                    for (const auto& kv : _elements) {
                        if (!NCPA::constants::is_zero( kv.second )) {
                            return false;
                        }
                    }
                    return true;
                }

                virtual bool is_zero( size_t index ) const override {
                    auto it = _elements.find( index );
                    return ( it == _elements.cend()
                             || NCPA::constants::is_zero( it->second ) );
                }

                virtual sparse_vector<ELEMENTTYPE>& zero() override {
                    _elements.clear();
                    return *this;
                }

                virtual sparse_vector<ELEMENTTYPE>& zero( size_t n ) override {
                    _erase( n );
                    return *this;
                }

                virtual sparse_vector<ELEMENTTYPE>& zero(
                    const std::vector<size_t>& n ) override {
                    for (size_t idx : n) {
                        _erase( idx );
                    }
                    return *this;
                }

                virtual sparse_vector<ELEMENTTYPE>& zero(
                    std::initializer_list<size_t> n ) override {
                    for (size_t idx : n) {
                        _erase( idx );
                    }
                    return *this;
                }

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

                typename std::map<size_t, ELEMENTTYPE>::iterator
                    begin() noexcept {
                    return _elements.begin();
                }

                typename std::map<size_t, ELEMENTTYPE>::iterator
                    end() noexcept {
                    return _elements.end();
                }

                typename std::map<size_t, ELEMENTTYPE>::const_iterator cbegin()
                    const noexcept {
                    return _elements.cbegin();
                }

                typename std::map<size_t, ELEMENTTYPE>::const_iterator cend()
                    const noexcept {
                    return _elements.cend();
                }

                friend bool operator==( const sparse_vector<ELEMENTTYPE>& a,
                                        const sparse_vector<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                friend bool operator!=( const sparse_vector<ELEMENTTYPE>& a,
                                        const sparse_vector<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                friend class band_diagonal_matrix<ELEMENTTYPE>;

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

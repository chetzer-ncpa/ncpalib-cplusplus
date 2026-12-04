/**
 * @file dense_vector.hpp
 * @brief Contiguous dense vector implementation of `abstract_vector`.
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
        class dense_vector<
            ELEMENTTYPE,
            std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>>
            : public Cloneable<dense_vector<ELEMENTTYPE>,
                               abstract_vector<ELEMENTTYPE>> {
            public:
                using abstract_vector<ELEMENTTYPE>::splice;

                dense_vector() = default;

                dense_vector( const std::vector<ELEMENTTYPE>& v ) :
                    _elements( v ) {}

                explicit dense_vector( size_t n ) :
                    _elements( n, NCPA::constants::zero<ELEMENTTYPE>() ) {}

                dense_vector( size_t n, const ELEMENTTYPE *vals ) {
                    set( n, vals );
                }

                dense_vector( const std::initializer_list<ELEMENTTYPE>& v ) :
                    _elements( v ) {}

                dense_vector( const dense_vector<ELEMENTTYPE>& other ) :
                    _elements( other._elements ) {}

                dense_vector( dense_vector<ELEMENTTYPE>&& source ) noexcept :
                    _elements( std::move( source._elements ) ) {}

                virtual ~dense_vector() = default;

                friend void swap( dense_vector<ELEMENTTYPE>& a,
                                  dense_vector<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( static_cast<abstract_vector<ELEMENTTYPE>&>( a ),
                          static_cast<abstract_vector<ELEMENTTYPE>&>( b ) );
                    swap( a._elements, b._elements );
                }

                dense_vector<ELEMENTTYPE>& operator=(
                    dense_vector<ELEMENTTYPE> other ) {
                    swap( *this, other );
                    return *this;
                }

                ELEMENTTYPE *data() noexcept { return _elements.data(); }

                const ELEMENTTYPE *data() const noexcept {
                    return _elements.data();
                }

                virtual dense_vector<ELEMENTTYPE>& set(
                    size_t n, const ELEMENTTYPE *val ) override {
                    _elements.assign( val, val + n );
                    return *this;
                }

                virtual dense_vector<ELEMENTTYPE>& set(
                    const std::vector<ELEMENTTYPE>& v ) override {
                    _elements = v;
                    return *this;
                }

                virtual dense_vector<ELEMENTTYPE>& set(
                    ELEMENTTYPE val ) override {
                    std::fill( _elements.begin(), _elements.end(), val );
                    return *this;
                }

                virtual void qc() override {}

                virtual size_t size() const override {
                    return _elements.size();
                }

                virtual dense_vector<ELEMENTTYPE>& zero() override {
                    return set( _zero );
                }

                virtual dense_vector<ELEMENTTYPE>& zero( size_t n ) override {
                    return set( n, _zero );
                }

                virtual dense_vector<ELEMENTTYPE>& zero(
                    const std::vector<size_t>& n ) override {
                    for (size_t idx : n) {
                        _elements.at( idx ) = _zero;
                    }
                    return *this;
                }

                virtual dense_vector<ELEMENTTYPE>& zero(
                    std::initializer_list<size_t> n ) override {
                    for (size_t idx : n) {
                        _elements.at( idx ) = _zero;
                    }
                    return *this;
                }

                virtual bool is_zero() const override {
                    for (const auto& v : _elements) {
                        if (!NCPA::constants::is_zero( v )) {
                            return false;
                        }
                    }
                    return true;
                }

                virtual bool is_zero( size_t ind ) const override {
                    return NCPA::constants::is_zero( _elements.at( ind ) );
                }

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

                virtual std::vector<size_t> nonzero_indices() const override {
                    std::vector<size_t> nz;
                    for (size_t i = 0; i < _elements.size(); ++i) {
                        if (!NCPA::constants::is_zero( _elements[ i ] )) {
                            nz.push_back( i );
                        }
                    }
                    return nz;
                }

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

                virtual size_t count_nonzero_indices() const override {
                    size_t count = 0;
                    for (const auto& v : _elements) {
                        if (!NCPA::constants::is_zero( v )) {
                            ++count;
                        }
                    }
                    return count;
                }

                virtual const ELEMENTTYPE& get( size_t n ) const override {
                    return _elements.at( n );
                }

                virtual ELEMENTTYPE& get( size_t n ) override {
                    return _elements.at( n );
                }

                virtual std::vector<ELEMENTTYPE> as_std() const override {
                    return _elements;
                }

                virtual dense_vector<ELEMENTTYPE>& clear() override {
                    _elements.clear();
                    return *this;
                }

                virtual dense_vector<ELEMENTTYPE>& resize(
                    size_t n ) override {
                    _elements.resize( n, _zero );
                    return *this;
                }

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

                virtual dense_vector<ELEMENTTYPE>& conjugate() override {
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (auto& elem : _elements) {
                            elem = std::conj( elem );
                        }
                    }
                    return *this;
                }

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

                virtual dense_vector<ELEMENTTYPE>& add(
                    ELEMENTTYPE b ) override {
                    for (auto& v : _elements) {
                        v += b;
                    }
                    return *this;
                }

                typename std::vector<ELEMENTTYPE>::iterator begin() noexcept {
                    return _elements.begin();
                }

                typename std::vector<ELEMENTTYPE>::iterator end() noexcept {
                    return _elements.end();
                }

                typename std::vector<ELEMENTTYPE>::const_iterator cbegin()
                    const noexcept {
                    return _elements.cbegin();
                }

                typename std::vector<ELEMENTTYPE>::const_iterator cend()
                    const noexcept {
                    return _elements.cend();
                }

                friend bool operator==( const dense_vector<ELEMENTTYPE>& a,
                                        const dense_vector<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                friend bool operator!=( const dense_vector<ELEMENTTYPE>& a,
                                        const dense_vector<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                friend class dense_matrix<ELEMENTTYPE>;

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

/**
 * @file Vector.hpp
 * @brief Value-semantics front-end wrapper for polymorphic `abstract_vector`
 *        implementations.
 *
 * `NCPA::linear::Vector<T>` owns a `std::unique_ptr<abstract_vector<T>>`
 * (dense, sparse, or future external backends) and provides value semantics,
 * arithmetic operators, bilinear `dot()`, `hermitian_dot()`, `norm()`, and
 * `conjugate()`.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 *
 * using namespace NCPA::linear;
 *
 * auto v = VectorFactory<double>::build( vector_t::DENSE );
 * v.set( { 3.0, 4.0 } );
 * double n = v.norm();          // 5.0
 * double d = v.dot( v );        // 25.0
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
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
#include <vector>

namespace NCPA {
    namespace linear {

        template<typename ELEMENTTYPE>
        class Vector<ELEMENTTYPE,
                     std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>> {
            public:
                friend class Matrix<ELEMENTTYPE>;

                Vector() = default;

                Vector( std::unique_ptr<abstract_vector<ELEMENTTYPE>> ptr ) :
                    _ptr( std::move( ptr ) ) {}

                Vector( const abstract_vector<ELEMENTTYPE>& vec ) :
                    _ptr( vec.clone() ) {}

                Vector( const Vector<ELEMENTTYPE>& other,
                        bool fresh = false ) {
                    if (other._ptr) {
                        _ptr = fresh ? other._ptr->default_clone()
                                     : other._ptr->clone();
                    }
                }

                Vector( Vector<ELEMENTTYPE>&& source ) noexcept :
                    _ptr( std::move( source._ptr ) ) {}

                virtual ~Vector() = default;

                friend void swap( Vector<ELEMENTTYPE>& a,
                                  Vector<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( a._ptr, b._ptr );
                }

                Vector<ELEMENTTYPE>& operator=( Vector<ELEMENTTYPE> other ) {
                    swap( *this, other );
                    return *this;
                }

                virtual std::vector<ELEMENTTYPE> as_std() const {
                    check_pointer();
                    return _ptr->as_std();
                }

                virtual Vector<ELEMENTTYPE>& clean( ELEMENTTYPE tol ) {
                    if (_ptr) {
                        _ptr->clean( tol );
                    }
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& clear() {
                    if (_ptr) {
                        _ptr->clear();
                    }
                    return *this;
                }

                virtual size_t count_nonzero_indices() const {
                    return _ptr ? _ptr->count_nonzero_indices() : 0;
                }

                virtual ELEMENTTYPE& get( size_t n ) {
                    check_pointer();
                    return _ptr->get( n );
                }

                virtual const ELEMENTTYPE& get( size_t n ) const {
                    check_pointer();
                    return _ptr->get( n );
                }

                virtual bool is_zero() const {
                    return !_ptr || _ptr->is_zero();
                }

                virtual bool is_zero( size_t index ) const {
                    check_pointer();
                    return _ptr->is_zero( index );
                }

                virtual std::map<size_t, ELEMENTTYPE> nonzero() const {
                    check_pointer();
                    return _ptr->nonzero();
                }

                virtual std::vector<size_t> nonzero_indices() const {
                    if (_ptr) {
                        return _ptr->nonzero_indices();
                    }
                    return {};
                }

                virtual void print( std::ostream& os = std::cout ) const {
                    os << *this << std::endl;
                }

                virtual Vector<ELEMENTTYPE>& resize( size_t n ) {
                    check_pointer();
                    _ptr->resize( n );
                    return *this;
                }

                virtual size_t size() const {
                    return _ptr ? _ptr->size() : 0;
                }

                virtual Vector<ELEMENTTYPE>& zero() {
                    check_pointer();
                    _ptr->zero();
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& zero( size_t n ) {
                    check_pointer();
                    _ptr->zero( n );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& as_array( size_t& n,
                                                       ELEMENTTYPE *& vals ) {
                    check_pointer();
                    _ptr->as_array( n, vals );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& as_array( size_t&& n,
                                                       ELEMENTTYPE *& vals ) {
                    size_t tmp = n;
                    return as_array( tmp, vals );
                }

                virtual Vector<ELEMENTTYPE>& set( size_t n, ELEMENTTYPE val ) {
                    check_pointer();
                    _ptr->set( n, val );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& set( size_t n,
                                                  const ELEMENTTYPE *val ) {
                    check_pointer();
                    _ptr->set( n, val );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& set(
                    const std::vector<ELEMENTTYPE>& v ) {
                    check_pointer();
                    _ptr->set( v );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& set( const ELEMENTTYPE& val ) {
                    check_pointer();
                    _ptr->set( val );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& scale( ELEMENTTYPE val ) {
                    check_pointer();
                    _ptr->scale( val );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& scale(
                    const Vector<ELEMENTTYPE>& b ) {
                    check_pointer();
                    b.check_pointer();
                    _ptr->scale( *( b._ptr ) );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE> subvector(
                    size_t start, size_t elements ) const {
                    check_pointer();
                    return Vector<ELEMENTTYPE>(
                        _ptr->subvector( start, elements ) );
                }

                virtual Vector<ELEMENTTYPE>& splice(
                    const Vector<ELEMENTTYPE>& v, size_t start,
                    size_t elements ) {
                    check_pointer();
                    v.check_pointer();
                    _ptr->splice( *v.internal(), start, elements );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& splice(
                    const Vector<ELEMENTTYPE>& v, size_t start ) {
                    check_pointer();
                    v.check_pointer();
                    _ptr->splice( *v.internal(), start );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& add(
                    const Vector<ELEMENTTYPE>& b,
                    ELEMENTTYPE modifier = NCPA::constants::one<ELEMENTTYPE>() ) {
                    check_pointer();
                    b.check_pointer();
                    _ptr->add( *( b._ptr ), modifier );
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& add( ELEMENTTYPE b ) {
                    check_pointer();
                    _ptr->add( b );
                    return *this;
                }

                virtual ELEMENTTYPE dot( const Vector<ELEMENTTYPE>& b ) const {
                    check_pointer();
                    b.check_pointer();
                    return _ptr->dot( *( b._ptr ) );
                }

                virtual ELEMENTTYPE hermitian_dot(
                    const Vector<ELEMENTTYPE>& b ) const {
                    check_pointer();
                    b.check_pointer();
                    return _ptr->hermitian_dot( *( b._ptr ) );
                }

                virtual double norm() const {
                    check_pointer();
                    return _ptr->norm();
                }

                virtual Vector<ELEMENTTYPE>& conjugate() {
                    check_pointer();
                    _ptr->conjugate();
                    return *this;
                }

                virtual Vector<ELEMENTTYPE>& finalize() {
                    if (_ptr) {
                        _ptr->finalize();
                    }
                    return *this;
                }

                virtual bool is_finalized() const {
                    return !_ptr || _ptr->is_finalized();
                }

                virtual bool equals( const Vector<ELEMENTTYPE>& other ) const {
                    if (!_ptr && !other._ptr) {
                        return true;
                    }
                    if (!_ptr || !other._ptr) {
                        return false;
                    }
                    return _ptr->equals( *( other._ptr ) );
                }

                virtual Vector<ELEMENTTYPE> operator-() const {
                    check_pointer();
                    Vector<ELEMENTTYPE> out( *this );
                    out.scale( -NCPA::constants::one<ELEMENTTYPE>() );
                    return out;
                }

                virtual Vector<ELEMENTTYPE>& operator+=(
                    const Vector<ELEMENTTYPE>& other ) {
                    return this->add( other );
                }

                virtual Vector<ELEMENTTYPE>& operator+=(
                    const ELEMENTTYPE& other ) {
                    return this->add( other );
                }

                virtual Vector<ELEMENTTYPE>& operator-=(
                    const Vector<ELEMENTTYPE>& other ) {
                    return this->add(
                        other, -NCPA::constants::one<ELEMENTTYPE>() );
                }

                virtual Vector<ELEMENTTYPE>& operator-=(
                    const ELEMENTTYPE& other ) {
                    return this->add( -other );
                }

                virtual Vector<ELEMENTTYPE>& operator*=(
                    const Vector<ELEMENTTYPE>& other ) {
                    return this->scale( other );
                }

                virtual Vector<ELEMENTTYPE>& operator*=(
                    const ELEMENTTYPE& other ) {
                    return this->scale( other );
                }

                virtual Vector<ELEMENTTYPE>& operator/=(
                    const ELEMENTTYPE& other ) {
                    return this->scale(
                        NCPA::constants::one<ELEMENTTYPE>() / other );
                }

                virtual ELEMENTTYPE& operator[]( size_t i ) {
                    return get( i );
                }

                virtual const ELEMENTTYPE& operator[]( size_t i ) const {
                    return get( i );
                }

                friend bool operator==( const Vector<ELEMENTTYPE>& a,
                                        const Vector<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                friend bool operator!=( const Vector<ELEMENTTYPE>& a,
                                        const Vector<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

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

                friend Vector<ELEMENTTYPE> operator+(
                    const Vector<ELEMENTTYPE>& c1,
                    const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                friend Vector<ELEMENTTYPE> operator+(
                    const Vector<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out += c2;
                    return out;
                }

                friend Vector<ELEMENTTYPE> operator+(
                    ELEMENTTYPE c1, const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c2 );
                    out += c1;
                    return out;
                }

                friend Vector<ELEMENTTYPE> operator-(
                    const Vector<ELEMENTTYPE>& c1,
                    const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                friend Vector<ELEMENTTYPE> operator-(
                    const Vector<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out -= c2;
                    return out;
                }

                friend Vector<ELEMENTTYPE> operator*(
                    const Vector<ELEMENTTYPE>& c1,
                    const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out *= c2;
                    return out;
                }

                friend Vector<ELEMENTTYPE> operator*(
                    const Vector<ELEMENTTYPE>& c1, ELEMENTTYPE c2 ) {
                    Vector<ELEMENTTYPE> out( c1 );
                    out *= c2;
                    return out;
                }

                friend Vector<ELEMENTTYPE> operator*(
                    ELEMENTTYPE c1, const Vector<ELEMENTTYPE>& c2 ) {
                    Vector<ELEMENTTYPE> out( c2 );
                    out *= c1;
                    return out;
                }

                virtual abstract_vector<ELEMENTTYPE> *internal() const {
                    return _ptr.get();
                }

                virtual void check_pointer() const {
                    if (_ptr == nullptr) {
                        throw std::logic_error(
                            "Vector: Internal pointer has not been set!" );
                    }
                }

                explicit operator bool() const noexcept {
                    return static_cast<bool>( _ptr );
                }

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

    }  // namespace linear
}  // namespace NCPA

/**
 * @file abstract_vector.hpp
 * @brief Polymorphic abstract base class for `NCPA::linear` vector storage
 *        backends (dense, sparse, or future PETSc/LAPACK wrappers).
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

        template<typename ELEMENTTYPE>
        class abstract_vector
            : public virtual CloneBase<abstract_vector<ELEMENTTYPE>> {
            public:
                virtual ~abstract_vector() = default;

                friend void swap( abstract_vector<ELEMENTTYPE>& /*a*/,
                                  abstract_vector<ELEMENTTYPE>& /*b*/ ) noexcept {
                }

                virtual abstract_vector<ELEMENTTYPE>& add(
                    const abstract_vector<ELEMENTTYPE>& b,
                    ELEMENTTYPE modifier = 1.0 )                           = 0;
                virtual abstract_vector<ELEMENTTYPE>& add( ELEMENTTYPE b ) = 0;
                virtual abstract_vector<ELEMENTTYPE>& as_array(
                    size_t& n, ELEMENTTYPE *& vals )            = 0;
                virtual std::vector<ELEMENTTYPE> as_std() const = 0;
                virtual abstract_vector<ELEMENTTYPE>& clean( ELEMENTTYPE tol )
                    = 0;
                virtual abstract_vector<ELEMENTTYPE>& clear() = 0;
                virtual size_t count_nonzero_indices() const  = 0;
                virtual ELEMENTTYPE dot(
                    const abstract_vector<ELEMENTTYPE>& b ) const        = 0;
                virtual ELEMENTTYPE& get( size_t n )                     = 0;
                virtual const ELEMENTTYPE& get( size_t n ) const         = 0;
                virtual bool is_zero() const                             = 0;
                virtual bool is_zero( size_t index ) const               = 0;
                virtual std::map<size_t, ELEMENTTYPE> nonzero() const    = 0;
                virtual std::vector<size_t> nonzero_indices() const      = 0;
                virtual void qc()                                        = 0;
                virtual abstract_vector<ELEMENTTYPE>& resize( size_t n ) = 0;
                virtual abstract_vector<ELEMENTTYPE>& scale( ELEMENTTYPE val )
                    = 0;
                virtual abstract_vector<ELEMENTTYPE>& scale(
                    const abstract_vector<ELEMENTTYPE>& b ) = 0;
                virtual abstract_vector<ELEMENTTYPE>& set( size_t n,
                                                           ELEMENTTYPE val )
                    = 0;
                virtual abstract_vector<ELEMENTTYPE>& set(
                    size_t n, const ELEMENTTYPE *val ) = 0;
                virtual abstract_vector<ELEMENTTYPE>& set(
                    const std::vector<ELEMENTTYPE>& v ) = 0;
                virtual abstract_vector<ELEMENTTYPE>& set( ELEMENTTYPE val )
                    = 0;
                virtual size_t size() const = 0;
                virtual abstract_vector<ELEMENTTYPE>& splice(
                    const abstract_vector<ELEMENTTYPE>& v, size_t start,
                    size_t elements ) = 0;
                virtual std::unique_ptr<abstract_vector<ELEMENTTYPE>>
                    subvector( size_t start, size_t elements ) const   = 0;
                virtual abstract_vector<ELEMENTTYPE>& zero()           = 0;
                virtual abstract_vector<ELEMENTTYPE>& zero( size_t n ) = 0;
                virtual abstract_vector<ELEMENTTYPE>& zero(
                    const std::vector<size_t>& n ) = 0;
                virtual abstract_vector<ELEMENTTYPE>& zero(
                    std::initializer_list<size_t> n ) = 0;

                // Optional backend assembly/finalization lifecycle (e.g. PETSc)
                virtual abstract_vector<ELEMENTTYPE>& finalize() {
                    return *this;
                }

                virtual bool is_finalized() const { return true; }

                // Hermitian inner product, Euclidean 2-norm, and in-place
                // complex conjugation (default implementations; derived
                // classes may override for speed)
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

                virtual abstract_vector<ELEMENTTYPE>& conjugate() {
                    if constexpr (NCPA::types::is_complex_v<ELEMENTTYPE>) {
                        for (size_t i = 0; i < this->size(); ++i) {
                            this->set( i, std::conj( this->get( i ) ) );
                        }
                    }
                    return *this;
                }

                // Concrete shared methods
                template<typename OTHERTYPE>
                bool equals( const abstract_vector<OTHERTYPE>& /*other*/ )
                    const {
                    return false;
                }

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

                virtual abstract_vector<ELEMENTTYPE>& splice(
                    const abstract_vector<ELEMENTTYPE>& v, size_t start ) {
                    return this->splice( v, start, v.size() );
                }

                virtual abstract_vector<ELEMENTTYPE>& operator+=(
                    const abstract_vector<ELEMENTTYPE>& other ) {
                    this->add( other );
                    return *this;
                }

                virtual abstract_vector<ELEMENTTYPE>& operator+=(
                    const ELEMENTTYPE& other ) {
                    this->add( other );
                    return *this;
                }

                virtual abstract_vector<ELEMENTTYPE>& operator-=(
                    const abstract_vector<ELEMENTTYPE>& other ) {
                    this->add( other, -NCPA::constants::one<ELEMENTTYPE>() );
                    return *this;
                }

                virtual abstract_vector<ELEMENTTYPE>& operator-=(
                    const ELEMENTTYPE& other ) {
                    this->add( -other );
                    return *this;
                }

                virtual abstract_vector<ELEMENTTYPE>& operator*=(
                    const abstract_vector<ELEMENTTYPE>& other ) {
                    this->scale( other );
                    return *this;
                }

                virtual abstract_vector<ELEMENTTYPE>& operator*=(
                    const ELEMENTTYPE& other ) {
                    this->scale( other );
                    return *this;
                }

                virtual abstract_vector<ELEMENTTYPE>& operator/=(
                    const ELEMENTTYPE& other ) {
                    this->scale( NCPA::constants::one<ELEMENTTYPE>() / other );
                    return *this;
                }

                virtual ELEMENTTYPE& operator[]( size_t i ) {
                    return get( i );
                }

                virtual const ELEMENTTYPE& operator[]( size_t i ) const {
                    return get( i );
                }

                friend bool operator==(
                    const abstract_vector<ELEMENTTYPE>& a,
                    const abstract_vector<ELEMENTTYPE>& b ) {
                    return a.equals( b );
                }

                friend bool operator!=(
                    const abstract_vector<ELEMENTTYPE>& a,
                    const abstract_vector<ELEMENTTYPE>& b ) {
                    return !( a.equals( b ) );
                }

                virtual std::vector<size_t> nonzero_index_union(
                    const abstract_vector<ELEMENTTYPE>& b ) const {
                    auto nz_a = nonzero_indices();
                    auto nz_b = b.nonzero_indices();
                    std::vector<size_t> keep;
                    std::set_union( nz_a.cbegin(), nz_a.cend(), nz_b.cbegin(),
                                    nz_b.cend(), std::back_inserter( keep ) );
                    return keep;
                }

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

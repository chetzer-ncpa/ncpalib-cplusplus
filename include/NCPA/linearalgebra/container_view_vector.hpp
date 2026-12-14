/**
 * @file NCPA/linearalgebra/container_view_vector.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @version 1.0.1
 * @brief Non-copying `abstract_vector` adapter operating directly on an
 *        underlying iterable container or view (e.g. `SmartArrayView<1, T>`).
 *
 * Defines `NCPA::linear::container_view_vector<Container>` so existing numeric
 * containers and lightweight views (`SmartArrayView`, `SmartVectorView`,
 * `std::vector`, `std::array`, `SmartArray`, `SmartVector`, `std::list`, etc.)
 * can participate directly in `NCPA::linear` vector, matrix, and solver
 * operations without copying element data.
 *
 * Lightweight non-owning view types (`SmartArrayView`, `SmartVectorView`) are
 * stored by value (zero element copies, safe with prvalue slices such as
 * `arr.slice(0, ir)`). Owning containers (`std::vector`, `std::array`, etc.)
 * are bound by non-owning lvalue reference to avoid element copies while
 * preventing dangling rvalue bindings at compile time.
 *
 * `clone()` and `default_clone()` materialize independent owning
 * `dense_vector` instances so value-returning `Vector` expressions (such as
 * `v1 + v2`, `-v1`, or `Vector copy = v1`) never silently alias or corrupt
 * the viewed storage.
 *
 * For convenience, `Vector::view()` and `make_view_vector()` in
 * `NCPA/linearalgebra/Vector.hpp` wrap `container_view_vector` in a
 * `Vector` handle.
 *
 * @code{.cpp}
 * #include "NCPA/arrays.hpp"
 * #include "NCPA/linearalgebra.hpp"
 *
 * using namespace NCPA::arrays;
 * using namespace NCPA::linear;
 *
 * SmartArray<2, double> grid( 4, 3 );
 * grid.at( 1, 0 ) = 3.0;
 * grid.at( 1, 1 ) = 4.0;
 * grid.at( 1, 2 ) = 0.0;
 *
 * // Zero-copy Vector backed directly by row 1 of `grid`
 * Vector<double> row = Vector<double>::view( grid.slice( 0, 1 ) );
 * double n = row.norm();   // 5.0
 * row.scale( 2.0 );        // scales grid(1, :) in place -> {6.0, 8.0, 0.0}
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/linearalgebra/abstract_vector.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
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
#include <utility>
#include <vector>

namespace NCPA {
    namespace linear {

        namespace details {

            template<typename C>
            struct is_non_owning_view : std::false_type {};

            template<size_t N, typename T>
            struct is_non_owning_view<NCPA::arrays::SmartArrayView<N, T>>
                : std::true_type {};

            template<typename T>
            struct is_non_owning_view<NCPA::arrays::SmartVectorView<T>>
                : std::true_type {};

            template<typename C>
            inline constexpr bool is_non_owning_view_v
                = is_non_owning_view<std::decay_t<C>>::value;

            template<typename C, typename = void>
            struct has_1d_resize : std::false_type {};

            template<typename C>
            struct has_1d_resize<
                C, std::void_t<decltype( std::declval<C&>().resize(
                       std::declval<size_t>() ) )>> : std::true_type {};

            template<typename C>
            inline constexpr bool has_1d_resize_v = has_1d_resize<C>::value;

            template<typename C, typename = void>
            struct has_clear : std::false_type {};

            template<typename C>
            struct has_clear<C,
                             std::void_t<decltype( std::declval<C&>().clear() )>>
                : std::true_type {};

            template<typename C>
            inline constexpr bool has_clear_v = has_clear<C>::value;

            template<typename C, typename = void>
            struct has_size_method : std::false_type {};

            template<typename C>
            struct has_size_method<
                C, std::void_t<decltype( std::declval<const C&>().size() )>>
                : std::true_type {};

            template<typename C>
            inline constexpr bool has_size_method_v
                = has_size_method<C>::value;

            template<typename C>
            using iter_reference_t
                = decltype( *std::begin( std::declval<C&>() ) );

            template<typename C>
            using view_element_t = std::decay_t<iter_reference_t<C>>;

            template<typename C>
            inline constexpr bool is_mutable_numeric_container_v
                = NCPA::types::is_iterable_v<C>
               && !std::is_const_v<C>
               && std::is_lvalue_reference_v<iter_reference_t<C>>
               && !std::is_const_v<
                      std::remove_reference_t<iter_reference_t<C>>>
               && NCPA::types::is_numeric_v<view_element_t<C>>;

        }  // namespace details

        /**
         * @brief Zero-copy `abstract_vector` backend viewing an underlying
         *        mutable iterable container or view.
         *
         * All read and in-place mutating operations (`get`, `set`, `add`,
         * `scale`, `zero`, `clean`, `conjugate`, `splice`, `dot`,
         * `hermitian_dot`, `norm`) operate directly on the underlying
         * container elements without copying.
         *
         * For lightweight non-owning view types (`SmartArrayView`,
         * `SmartVectorView`), the view handle is stored by value so prvalue
         * slices such as `arr.slice(0, i)` stay valid. For owning containers
         * (`std::vector`, `std::array`, `SmartArray`, `SmartVector`,
         * `std::list`, etc.), a non-owning pointer to the caller's container
         * is stored and rvalue construction is disallowed.
         *
         * Polymorphic `clone()`, `default_clone()`, and `subvector()` return
         * independent owning `dense_vector` instances so copy-based value
         * expressions never silently mutate the viewed container.
         *
         * @tparam Container Mutable iterable container or view type whose
         *         elements satisfy `NCPA::types::is_numeric_v`.
         */
        template<typename Container>
        class container_view_vector
            : public abstract_vector<details::view_element_t<Container>> {
                static_assert(
                    details::is_mutable_numeric_container_v<Container>,
                    "container_view_vector requires a mutable iterable "
                    "container or view of numeric elements" );

            public:
                /// @brief Numeric element type exposed by the viewed container.
                using element_type   = details::view_element_t<Container>;
                /// @brief Underlying container or view type.
                using container_type = Container;
                /// @brief Whether `Container` is a lightweight view stored by value.
                static constexpr bool stores_by_value
                    = details::is_non_owning_view_v<Container>;
                /// @brief Whether `resize(size_t)` and `clear()` can change length.
                static constexpr bool is_resizable
                    = !stores_by_value && details::has_1d_resize_v<Container>;

                using abstract_vector<element_type>::splice;

                /**
                 * @brief Constructs a view vector from a lightweight view
                 *        object (e.g. `SmartArrayView<1, T>` or
                 *        `SmartVectorView<T>`).
                 * @tparam C SFINAE helper matching `Container` (enabled when
                 *         `stores_by_value` is `true`).
                 * @param view Lightweight view stored by value with zero
                 *        element copying.
                 */
                template<typename C = Container,
                         std::enable_if_t<details::is_non_owning_view_v<C>, int>
                         = 0>
                explicit container_view_vector( Container view ) noexcept(
                    std::is_nothrow_move_constructible_v<Container> ) :
                    _storage( std::move( view ) ) {}

                /**
                 * @brief Constructs a non-owning view vector bound to an
                 *        existing mutable container lvalue.
                 *
                 * The referenced container must outlive this
                 * `container_view_vector` (and any `Vector` owning it).
                 *
                 * @tparam C SFINAE helper matching `Container` (enabled when
                 *         `stores_by_value` is `false`).
                 * @param container Mutable container lvalue to view.
                 */
                template<
                    typename C = Container,
                    std::enable_if_t<!details::is_non_owning_view_v<C>, int>
                    = 0>
                explicit container_view_vector( Container& container ) noexcept
                    : _storage( &container ) {}

                /**
                 * @brief Deleted rvalue constructor for owning containers to
                 *        prevent dangling references.
                 */
                template<
                    typename C = Container,
                    std::enable_if_t<!details::is_non_owning_view_v<C>, int>
                    = 0>
                container_view_vector( Container&& ) = delete;

                /// @brief Copy constructor (copies the view handle or pointer).
                container_view_vector( const container_view_vector& ) = default;

                /// @brief Move constructor.
                container_view_vector( container_view_vector&& ) noexcept
                    = default;

                /// @brief Copy assignment operator.
                container_view_vector& operator=(
                    const container_view_vector& ) = default;

                /// @brief Move assignment operator.
                container_view_vector& operator=(
                    container_view_vector&& ) noexcept = default;

                /// @brief Virtual destructor.
                virtual ~container_view_vector() = default;

                /**
                 * @brief Returns a mutable reference to the underlying
                 *        container or view.
                 * @return Reference to the viewed `Container`.
                 */
                Container& container() noexcept { return _ref(); }

                /**
                 * @brief Returns a const reference to the underlying container
                 *        or view.
                 * @return Const reference to the viewed `Container`.
                 */
                const Container& container() const noexcept { return _cref(); }

                /**
                 * @brief Creates an independent deep owning copy as a
                 *        `dense_vector<element_type>`.
                 * @return Owning pointer to a new `dense_vector` containing a
                 *         copy of all viewed elements.
                 */
                std::unique_ptr<abstract_vector<element_type>> clone()
                    const override {
                    return std::make_unique<dense_vector<element_type>>(
                        this->as_std() );
                }

                /**
                 * @brief Creates a fresh empty owning
                 *        `dense_vector<element_type>`.
                 * @return Owning pointer to an empty `dense_vector`.
                 */
                std::unique_ptr<abstract_vector<element_type>> default_clone()
                    const override {
                    return std::make_unique<dense_vector<element_type>>();
                }

                /**
                 * @brief Adds a scaled vector in place: `*this += modifier * b`.
                 * @param b Source vector of identical length.
                 * @param modifier Scalar multiplier applied to @p b (default
                 *        `1.0`).
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                container_view_vector& add(
                    const abstract_vector<element_type>& b,
                    element_type modifier = 1.0 ) override {
                    _check_same_size( b );
                    if (NCPA::constants::is_zero( modifier )) {
                        return *this;
                    }
                    auto it = std::begin( _ref() );
                    const size_t n = this->size();
                    if (modifier == NCPA::constants::one<element_type>()) {
                        for (size_t i = 0; i < n; ++i, ++it) {
                            *it += b.get( i );
                        }
                    } else {
                        for (size_t i = 0; i < n; ++i, ++it) {
                            *it += modifier * b.get( i );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Adds a scalar constant to every element in place.
                 * @param b Scalar value to add.
                 * @return Reference to `*this`.
                 */
                container_view_vector& add( element_type b ) override {
                    if (!NCPA::constants::is_zero( b )) {
                        for (auto& v : _ref()) {
                            v += b;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Exports viewed elements into a C array, allocating if
                 *        `n == 0`.
                 * @param n In/out array length (allocated if `0`).
                 * @param vals Destination buffer pointer.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `n != 0 && n != size()`.
                 */
                container_view_vector& as_array(
                    size_t& n, element_type *& vals ) override {
                    const size_t sz = this->size();
                    if (n == 0) {
                        n = sz;
                        delete[] vals;
                        vals = new element_type[ n ];
                    } else if (n != sz) {
                        throw std::invalid_argument(
                            "Size mismatch between vector and target array" );
                    }
                    std::copy( std::begin( _cref() ), std::end( _cref() ),
                               vals );
                    return *this;
                }

                /**
                 * @brief Copies all viewed elements into a new
                 *        `std::vector<element_type>`.
                 * @return Dense `std::vector` copy of the elements.
                 */
                std::vector<element_type> as_std() const override {
                    return std::vector<element_type>( std::begin( _cref() ),
                                                      std::end( _cref() ) );
                }

                /**
                 * @brief Zeroes elements whose magnitude is strictly less than
                 *        `std::abs(tol)` in place.
                 * @param tol Tolerance threshold.
                 * @return Reference to `*this`.
                 */
                container_view_vector& clean( element_type tol ) override {
                    const auto atol = std::abs( tol );
                    for (auto& v : _ref()) {
                        if (std::abs( v ) < atol) {
                            v = _zero();
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Clears all elements on resizable owning containers.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the underlying view or container
                 *         has a fixed size and cannot be cleared.
                 */
                container_view_vector& clear() override {
                    if constexpr (is_resizable
                                  && details::has_clear_v<Container>) {
                        _ref().clear();
                        return *this;
                    } else {
                        throw std::logic_error(
                            "container_view_vector::clear(): cannot clear a "
                            "fixed-size view or container" );
                    }
                }

                /**
                 * @brief Counts the number of nonzero elements.
                 * @return Count of nonzero entries.
                 */
                size_t count_nonzero_indices() const override {
                    size_t count = 0;
                    for (const auto& v : _cref()) {
                        if (!NCPA::constants::is_zero( v )) {
                            ++count;
                        }
                    }
                    return count;
                }

                /**
                 * @brief Computes the unconjugated dot product with @p b.
                 * @param b Right-hand vector operand.
                 * @return Scalar dot product \f$ \sum_i a_i b_i \f$.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                element_type dot(
                    const abstract_vector<element_type>& b ) const override {
                    _check_same_size( b );
                    element_type sum = _zero();
                    auto it          = std::begin( _cref() );
                    const size_t n   = this->size();
                    for (size_t i = 0; i < n; ++i, ++it) {
                        sum += ( *it ) * b.get( i );
                    }
                    return sum;
                }

                /**
                 * @brief Computes the Hermitian inner product
                 *        \f$ \sum_i \overline{a_i} b_i \f$.
                 * @param b Right-hand vector operand.
                 * @return Scalar Hermitian inner product.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                element_type hermitian_dot(
                    const abstract_vector<element_type>& b ) const override {
                    _check_same_size( b );
                    element_type sum = _zero();
                    auto it          = std::begin( _cref() );
                    const size_t n   = this->size();
                    for (size_t i = 0; i < n; ++i, ++it) {
                        if constexpr (NCPA::types::is_complex_v<element_type>) {
                            sum += std::conj( *it ) * b.get( i );
                        } else {
                            sum += ( *it ) * b.get( i );
                        }
                    }
                    return sum;
                }

                /**
                 * @brief Computes the Euclidean (L2) norm of the viewed
                 *        elements.
                 * @return Non-negative L2 norm.
                 */
                double norm() const override {
                    double sum_sq = 0.0;
                    for (const auto& v : _cref()) {
                        if constexpr (NCPA::types::is_complex_v<element_type>) {
                            sum_sq += static_cast<double>( std::norm( v ) );
                        } else {
                            const double dv = static_cast<double>( v );
                            sum_sq         += dv * dv;
                        }
                    }
                    return std::sqrt( sum_sq );
                }

                /**
                 * @brief Conjugates every viewed element in place (no-op for
                 *        real element types).
                 * @return Reference to `*this`.
                 */
                container_view_vector& conjugate() override {
                    if constexpr (NCPA::types::is_complex_v<element_type>) {
                        for (auto& v : _ref()) {
                            v = std::conj( v );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Returns a mutable reference to element @p n with
                 *        bounds checking.
                 * @param n Zero-based element index.
                 * @return Mutable reference to element @p n.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                element_type& get( size_t n ) override {
                    return _element_at( n );
                }

                /**
                 * @brief Returns a const reference to element @p n with bounds
                 *        checking.
                 * @param n Zero-based element index.
                 * @return Const reference to element @p n.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                const element_type& get( size_t n ) const override {
                    return _element_at( n );
                }

                /**
                 * @brief Checks whether every viewed element is zero.
                 * @return `true` if all elements are zero, `false` otherwise.
                 */
                bool is_zero() const override {
                    for (const auto& v : _cref()) {
                        if (!NCPA::constants::is_zero( v )) {
                            return false;
                        }
                    }
                    return true;
                }

                /**
                 * @brief Checks whether element @p index is zero.
                 * @param index Zero-based element index.
                 * @return `true` if element @p index is zero.
                 * @throws std::out_of_range If `index >= size()`.
                 */
                bool is_zero( size_t index ) const override {
                    return NCPA::constants::is_zero( _element_at( index ) );
                }

                /**
                 * @brief Returns an ordered map of all nonzero
                 *        `(index, value)` entries.
                 * @return Map from element index to nonzero value.
                 */
                std::map<size_t, element_type> nonzero() const override {
                    std::map<size_t, element_type> nz;
                    size_t i = 0;
                    for (const auto& v : _cref()) {
                        if (!NCPA::constants::is_zero( v )) {
                            nz.emplace_hint( nz.end(), i, v );
                        }
                        ++i;
                    }
                    return nz;
                }

                /**
                 * @brief Returns sorted zero-based indices of all nonzero
                 *        elements.
                 * @return Vector of nonzero indices.
                 */
                std::vector<size_t> nonzero_indices() const override {
                    std::vector<size_t> nz;
                    size_t i = 0;
                    for (const auto& v : _cref()) {
                        if (!NCPA::constants::is_zero( v )) {
                            nz.push_back( i );
                        }
                        ++i;
                    }
                    return nz;
                }

                /**
                 * @brief Quality-control hook (no-op for container views).
                 */
                void qc() override {}

                /**
                 * @brief Resizes the underlying container when resizable, or
                 *        verifies `n == size()` for fixed-size views.
                 * @param n Desired vector length.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If the underlying view or container
                 *         is fixed-size and `n != size()`.
                 */
                container_view_vector& resize( size_t n ) override {
                    if constexpr (is_resizable) {
                        _ref().resize( n );
                        return *this;
                    } else {
                        if (n == this->size()) {
                            return *this;
                        }
                        std::ostringstream oss;
                        oss << "container_view_vector::resize(): cannot "
                               "resize fixed-size view from "
                            << this->size() << " to " << n;
                        throw std::logic_error( oss.str() );
                    }
                }

                /**
                 * @brief Multiplies every viewed element by @p val in place.
                 * @param val Scalar multiplier.
                 * @return Reference to `*this`.
                 */
                container_view_vector& scale( element_type val ) override {
                    if (NCPA::constants::is_zero( val )) {
                        std::fill( std::begin( _ref() ), std::end( _ref() ),
                                   _zero() );
                    } else {
                        for (auto& v : _ref()) {
                            v *= val;
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Multiplies viewed elements element-wise by @p b in
                 *        place.
                 * @param b Vector of element-wise multipliers.
                 * @return Reference to `*this`.
                 * @throws std::invalid_argument If `b.size() != size()`.
                 */
                container_view_vector& scale(
                    const abstract_vector<element_type>& b ) override {
                    _check_same_size( b );
                    auto it        = std::begin( _ref() );
                    const size_t n = this->size();
                    for (size_t i = 0; i < n; ++i, ++it) {
                        *it *= b.get( i );
                    }
                    return *this;
                }

                /**
                 * @brief Assigns @p val to element @p n with bounds checking.
                 * @param n Zero-based index.
                 * @param val Value to write.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                container_view_vector& set( size_t n,
                                            element_type val ) override {
                    _element_at( n ) = val;
                    return *this;
                }

                /**
                 * @brief Replaces viewed elements from a raw array of length
                 *        @p n.
                 *
                 * Resizes the underlying container if resizable; throws
                 * `std::logic_error` on fixed-size views when `n != size()`.
                 *
                 * @param n Number of source elements.
                 * @param val Pointer to source elements.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If fixed-size and `n != size()`.
                 */
                container_view_vector& set(
                    size_t n, const element_type *val ) override {
                    if (n != this->size()) {
                        this->resize( n );
                    }
                    std::copy( val, val + n, std::begin( _ref() ) );
                    return *this;
                }

                /**
                 * @brief Replaces viewed elements from a `std::vector`.
                 *
                 * Resizes the underlying container if resizable; throws
                 * `std::logic_error` on fixed-size views when
                 * `v.size() != size()`.
                 *
                 * @param v Source vector.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If fixed-size and
                 *         `v.size() != size()`.
                 */
                container_view_vector& set(
                    const std::vector<element_type>& v ) override {
                    if (v.size() != this->size()) {
                        this->resize( v.size() );
                    }
                    std::copy( v.begin(), v.end(), std::begin( _ref() ) );
                    return *this;
                }

                /**
                 * @brief Assigns @p val to every viewed element in place.
                 * @param val Fill value.
                 * @return Reference to `*this`.
                 */
                container_view_vector& set( element_type val ) override {
                    std::fill( std::begin( _ref() ), std::end( _ref() ), val );
                    return *this;
                }

                /**
                 * @brief Returns the number of elements in the viewed
                 *        container.
                 * @return Element count.
                 */
                size_t size() const override {
                    if constexpr (details::has_size_method_v<Container>) {
                        return _cref().size();
                    } else {
                        return static_cast<size_t>( std::distance(
                            std::begin( _cref() ), std::end( _cref() ) ) );
                    }
                }

                /**
                 * @brief Copies @p elements entries from @p v into the viewed
                 *        container starting at index @p start.
                 *
                 * Resizes the underlying container if `start + elements > size()`
                 * and resizable; throws `std::logic_error` on fixed-size views
                 * if the splice would exceed `size()`.
                 *
                 * @param v Source vector.
                 * @param start Starting destination index.
                 * @param elements Number of elements to copy.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `elements > v.size()`.
                 * @throws std::logic_error If fixed-size and
                 *         `start + elements > size()`.
                 */
                container_view_vector& splice(
                    const abstract_vector<element_type>& v, size_t start,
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
                    auto it = std::begin( _ref() );
                    std::advance( it, static_cast<std::ptrdiff_t>( start ) );
                    for (size_t i = 0; i < elements; ++i, ++it) {
                        *it = v.get( i );
                    }
                    return *this;
                }

                /**
                 * @brief Extracts a contiguous slice `[start, start + elements)`
                 *        as an independent owning `dense_vector`.
                 * @param start Zero-based start index.
                 * @param elements Number of elements to extract.
                 * @return Owning pointer to the extracted `dense_vector`.
                 * @throws std::range_error If the slice extends past `size()`.
                 */
                std::unique_ptr<abstract_vector<element_type>> subvector(
                    size_t start, size_t elements ) const override {
                    const size_t sz = this->size();
                    if (start > sz || elements > sz - start) {
                        throw std::range_error(
                            "Requested segment extends past end of vector" );
                    }
                    std::vector<element_type> out;
                    out.reserve( elements );
                    auto it = std::begin( _cref() );
                    std::advance( it, static_cast<std::ptrdiff_t>( start ) );
                    for (size_t i = 0; i < elements; ++i, ++it) {
                        out.push_back( *it );
                    }
                    return std::make_unique<dense_vector<element_type>>(
                        std::move( out ) );
                }

                /**
                 * @brief Sets every viewed element to zero in place.
                 * @return Reference to `*this`.
                 */
                container_view_vector& zero() override {
                    return set( _zero() );
                }

                /**
                 * @brief Sets element @p n to zero in place.
                 * @param n Zero-based index.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If `n >= size()`.
                 */
                container_view_vector& zero( size_t n ) override {
                    return set( n, _zero() );
                }

                /**
                 * @brief Sets all elements at the given indices to zero.
                 * @param n Vector of zero-based indices.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If any index is out of bounds.
                 */
                container_view_vector& zero(
                    const std::vector<size_t>& n ) override {
                    for (size_t idx : n) {
                        _element_at( idx ) = _zero();
                    }
                    return *this;
                }

                /**
                 * @brief Sets all elements at the given indices to zero.
                 * @param n Initializer list of zero-based indices.
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If any index is out of bounds.
                 */
                container_view_vector& zero(
                    std::initializer_list<size_t> n ) override {
                    for (size_t idx : n) {
                        _element_at( idx ) = _zero();
                    }
                    return *this;
                }

            private:
                using storage_type = std::conditional_t<stores_by_value,
                                                        Container, Container *>;

                Container& _ref() noexcept {
                    if constexpr (stores_by_value) {
                        return _storage;
                    } else {
                        return *_storage;
                    }
                }

                const Container& _cref() const noexcept {
                    if constexpr (stores_by_value) {
                        return _storage;
                    } else {
                        return *_storage;
                    }
                }

                element_type& _element_at( size_t n ) {
                    const size_t sz = this->size();
                    if (n >= sz) {
                        std::ostringstream oss;
                        oss << "Element " << n
                            << " out of range for vector of size " << sz;
                        throw std::out_of_range( oss.str() );
                    }
                    auto it = std::begin( _ref() );
                    std::advance( it, static_cast<std::ptrdiff_t>( n ) );
                    return *it;
                }

                const element_type& _element_at( size_t n ) const {
                    const size_t sz = this->size();
                    if (n >= sz) {
                        std::ostringstream oss;
                        oss << "Element " << n
                            << " out of range for vector of size " << sz;
                        throw std::out_of_range( oss.str() );
                    }
                    auto it = std::begin( _cref() );
                    std::advance( it, static_cast<std::ptrdiff_t>( n ) );
                    return *it;
                }

                void _check_same_size(
                    const abstract_vector<element_type>& b ) const {
                    if (b.size() != this->size()) {
                        throw std::invalid_argument(
                            "Operation requires vectors to be the same size" );
                    }
                }

                static constexpr element_type _zero() noexcept {
                    return NCPA::constants::zero<element_type>();
                }

                storage_type _storage;
        };

        /// @brief Deduction guide for lvalue containers and views.
        template<typename Container>
        container_view_vector( Container& )
            -> container_view_vector<Container>;

        /// @brief Deduction guide for prvalue lightweight views (e.g. `SmartArrayView`).
        template<
            typename Container,
            std::enable_if_t<details::is_non_owning_view_v<Container>, int> = 0>
        container_view_vector( Container&& )
            -> container_view_vector<std::decay_t<Container>>;

    }  // namespace linear
}  // namespace NCPA

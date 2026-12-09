/**
 * @file NCPA/arrays/Odometer.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Multi-dimensional mixed-radix index counter (`Odometer`).
 *
 * Defines `NCPA::arrays::Odometer`, which iterates lexicographically (row-major,
 * rightmost index fastest) over all valid multi-dimensional index tuples for a
 * given set of dimension extents.
 *
 * @code{.cpp}
 * #include "NCPA/arrays/Odometer.hpp"
 * #include <iostream>
 *
 * NCPA::arrays::Odometer odo( { 2, 3 } );
 * while (odo) {
 *     auto idx = odo.tap();
 *     std::cout << "(" << idx[ 0 ] << ", " << idx[ 1 ] << ")\n";
 * }
 * @endcode
 */
#pragma once

#include "NCPA/arrays/declarations.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <initializer_list>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace arrays {
        namespace details {
            template<typename T>
            struct is_odometer_shape : std::false_type {};

            template<>
            struct is_odometer_shape<std::vector<size_t>> : std::true_type {};

            template<size_t N>
            struct is_odometer_shape<std::array<size_t, N>> : std::true_type {
            };
        }  // namespace details

        /**
         * @brief Mixed-radix multi-dimensional index counter.
         *
         * Generates every index tuple `(i_0, i_1, ..., i_{k-1})` with
         * `0 <= i_d < limits[d]` in row-major (lexicographical) order.
         *
         * @tparam shape_type Container type for extents and index tuples
         *         (`std::vector<size_t>` or `std::array<size_t, N>`).
         */
        template<typename shape_type = std::vector<size_t>>
        class Odometer {
                static_assert(
                    details::is_odometer_shape<shape_type>::value,
                    "Odometer shape_type must be std::vector<size_t> or "
                    "std::array<size_t, N>" );

            public:
                /**
                 * @brief Default-constructs an empty, exhausted `Odometer` with no dimension limits.
                 */
                Odometer() = default;

                /**
                 * @brief Constructs an `Odometer` with the specified per-dimension upper bounds.
                 * @param limits Exclusive upper bound (extent) for each dimension.
                 */
                explicit Odometer( shape_type limits ) {
                    set_limits( std::move( limits ) );
                }

                /**
                 * @brief Constructs a dynamic-rank `Odometer` from a braced list of dimension upper bounds.
                 * @tparam U Shape container type (enabled only for `std::vector<size_t>`).
                 * @param limits Exclusive upper bound (extent) for each dimension.
                 */
                template<typename U = shape_type,
                         typename = std::enable_if_t<
                             std::is_same_v<U, std::vector<size_t>>>>
                Odometer( std::initializer_list<size_t> limits ) {
                    set_limits( std::vector<size_t>( limits ) );
                }

                /**
                 * @brief Sets new dimension limits and resets the counter to all zeros.
                 * @param newlimits Exclusive upper bound (extent) for each dimension.
                 */
                void set_limits( shape_type newlimits ) {
                    _limits = std::move( newlimits );
                    reset();
                }

                /**
                 * @brief Returns the current multi-dimensional index tuple.
                 * @return Const reference to the current index vector.
                 */
                const shape_type& current() const noexcept {
                    return _current;
                }

                /**
                 * @brief Advances the counter by one step in row-major order.
                 * @return `true` if the counter is still at a valid reading after advancing; `false` if it wrapped around and is now done.
                 */
                bool advance() {
                    if (_done) {
                        return false;
                    }

                    bool carry = true;
                    for (size_t i = _limits.size(); carry && i-- > 0;) {
                        ++_current[ i ];
                        carry = ( _current[ i ] >= _limits[ i ] );
                        if (carry) {
                            _current[ i ] = 0;
                        }
                    }

                    if (carry) {
                        _done = true;
                    }
                    return !_done;
                }

                /**
                 * @brief Returns the current reading and advances the counter to the next tuple.
                 *
                 * If the counter is already exhausted (`done() == true`), returns
                 * `max_reading()` without modifying state.
                 *
                 * @return The index tuple prior to advancing, or `max_reading()` if already done.
                 */
                shape_type tap() {
                    if (_done) {
                        return max_reading();
                    }

                    shape_type result = _current;
                    advance();
                    return result;
                }

                /**
                 * @brief Returns the maximum valid index tuple (`limits[i] - 1` for each dimension).
                 * @return Vector of maximum indices, or an empty vector if `!ready()`.
                 */
                shape_type max_reading() const {
                    if (!ready()) {
                        return {};
                    }
                    shape_type v = _limits;
                    for (auto& val : v) {
                        --val;
                    }
                    return v;
                }

                /**
                 * @brief Checks whether the counter has reached the end of its range.
                 * @return `true` if all tuples have been visited or limits are not ready.
                 */
                bool done() const noexcept { return _done; }

                /**
                 * @brief Checks whether the odometer has non-empty, strictly positive dimension limits.
                 * @return `true` if `limits` is non-empty and every dimension extent is greater than zero.
                 */
                bool ready() const noexcept {
                    return !_limits.empty()
                        && std::all_of( _limits.begin(), _limits.end(),
                                        []( size_t n ) { return n > 0; } );
                }

                /**
                 * @brief Contextual boolean conversion indicating whether more readings remain.
                 * @return `true` if `ready() && !done()`.
                 */
                explicit operator bool() const noexcept {
                    return ready() && !_done;
                }

                /**
                 * @brief Resets the current reading to all zeros and clears the done flag if `ready()`.
                 */
                void reset() {
                    if constexpr (std::is_same_v<shape_type,
                                                 std::vector<size_t>>) {
                        _current.assign( _limits.size(), 0 );
                    } else {
                        _current.fill( 0 );
                    }
                    _done = !ready();
                }

            private:
                shape_type _limits {};
                shape_type _current {};
                bool _done = true;
        };

        /**
         * @brief Deduction guide deducing `Odometer<std::vector<size_t>>` from a braced initializer list.
         */
        Odometer( std::initializer_list<size_t> )
            -> Odometer<std::vector<size_t>>;
    }  // namespace arrays
}  // namespace NCPA

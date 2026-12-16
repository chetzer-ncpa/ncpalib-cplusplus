/**
 * @file NCPA/propagation/FieldGrid.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 10, 2026
 * @brief Unit-aware N-dimensional structured field grid, axis slicing, and
 *        complex-to-scalar conversion helpers for `NCPA::propagation`.
 *
 * Defines `NCPA::propagation::AxisValue`, `NCPA::propagation::FieldGrid<N, T>`,
 * `NCPA::propagation::FieldSliceResult<T>`, and free helper functions
 * (`to_db()`, `magnitude()`, `phase()`) for working with 1-D through 3-D
 * structured propagation fields (such as complex pressure or transmission loss
 * over `(r, z)` or `(x, y, z)`).
 *
 * @code{.cpp}
 * #include "NCPA/propagation/FieldGrid.hpp"
 * #include <complex>
 *
 * using namespace NCPA::propagation;
 *
 * FieldGrid<2, std::complex<double>> grid;
 * grid.axis_labels = { "r", "z" };
 * grid.axes[ 0 ]   = { { 10.0, 20.0, 30.0 }, "km" };
 * grid.axes[ 1 ]   = { { 0.0, 500.0 }, "m" };
 * grid.values.get().resize( 3, 2 );
 *
 * // Slice at z = 0.5 km (automatically converted to meters)
 * auto slice = grid.slice( { AxisValue( "z", 0.5, "km" ) } );
 * const auto& tl_1d = std::get<FieldGrid<1, std::complex<double>>>( slice );
 * auto tl_db = to_db( tl_1d );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/propagation/declarations.hpp"
#include "NCPA/units.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace NCPA {
    namespace propagation {

        /**
         * @brief Names a single coordinate axis and a unit-aware scalar value
         *        at which to slice a `FieldGrid`.
         *
         * If `value` carries physical units, slicing converts it automatically
         * to the target axis's units; if `value` is unitless (`nullptr`), it
         * is interpreted in the target axis's native units.
         */
        struct AxisValue {
                /// @brief Label of the axis to fix (e.g. `"r"`, `"z"`, `"az"`).
                std::string axis;
                /// @brief Coordinate value (with optional physical units).
                NCPA::units::WithUnits<double> value;

                /// @brief Default constructor.
                AxisValue() = default;

                /**
                 * @brief Constructs an `AxisValue` from an axis label and a
                 *        `WithUnits<double>` coordinate.
                 * @param axis_name Target axis label.
                 * @param val Coordinate value with optional units.
                 */
                AxisValue( std::string axis_name,
                           NCPA::units::WithUnits<double> val ) :
                    axis( std::move( axis_name ) ), value( std::move( val ) ) {}

                /**
                 * @brief Constructs an `AxisValue` from a raw numeric value
                 *        and optional unit pointer.
                 * @param axis_name Target axis label.
                 * @param val Numeric coordinate value.
                 * @param u Optional pointer to physical units (defaults to
                 *        `nullptr`).
                 */
                AxisValue( std::string axis_name, double val,
                           const NCPA::units::Unit *u = nullptr ) :
                    axis( std::move( axis_name ) ), value( val, u ) {}

                /**
                 * @brief Constructs an `AxisValue` from a raw numeric value
                 *        and physical unit reference.
                 * @param axis_name Target axis label.
                 * @param val Numeric coordinate value.
                 * @param u Reference to physical units.
                 */
                AxisValue( std::string axis_name, double val,
                           const NCPA::units::Unit& u ) :
                    axis( std::move( axis_name ) ), value( val, u ) {}

                /**
                 * @brief Constructs an `AxisValue` from a raw numeric value
                 *        and unit string.
                 * @param axis_name Target axis label.
                 * @param val Numeric coordinate value.
                 * @param u Unit name or alias recognized by
                 *        `NCPA::units::Units::from_string()`.
                 */
                AxisValue( std::string axis_name, double val,
                           std::string_view u ) :
                    axis( std::move( axis_name ) ), value( val, u ) {}
        };

        /**
         * @brief Variant type returned by `FieldGrid::slice()` and
         *        `FieldPropagationModel::tloss(constant_axes)`.
         *
         * Holds a 0-D scalar (`WithUnits<T>`) when all axes are fixed, or a
         * reduced `FieldGrid<1, T>`, `FieldGrid<2, T>`, or `FieldGrid<3, T>`
         * matching the remaining unfixed dimensions.
         *
         * @tparam T Field element type (defaults to `std::complex<double>`).
         */
        template<typename T = std::complex<double>>
        using FieldSliceResult = std::variant<NCPA::units::WithUnits<T>,
                                              FieldGrid<1, T>, FieldGrid<2, T>,
                                              FieldGrid<3, T>>;

        /**
         * @brief Structured `N`-dimensional field defined on rectilinear
         *        unit-tagged coordinate axes.
         *
         * Stores `N` named coordinate axes (`axes[i]`) and an `N`-D
         * `SmartArray<N, T>` of field values (`values`), each tagged with
         * independent physical units via `NCPA::units::WithUnits`.
         *
         * @tparam N Number of spatial dimensions (1, 2, or 3).
         * @tparam T Field element type (e.g. `std::complex<double>` or
         *         `double`).
         */
        template<size_t N, typename T>
        struct FieldGrid {
                static_assert( N >= 1 && N <= 3,
                               "FieldGrid dimensionality N must be 1, 2, or 3" );

                /// @brief Element value type stored in `values`.
                using value_type                 = T;
                /// @brief Compile-time dimensionality of this grid.
                static constexpr size_t rank     = N;
                /// @brief Coordinate axis vector type with units.
                using axis_type = NCPA::units::WithUnits<std::vector<double>>;
                /// @brief Backing `N`-D value array type with units.
                using grid_type
                    = NCPA::units::WithUnits<NCPA::arrays::SmartArray<N, T>>;

                /// @brief Axis labels in storage order (e.g. `{"r", "z"}`).
                std::array<std::string, N> axis_labels;
                /// @brief Coordinate vectors for each axis, with units.
                std::array<axis_type, N> axes;
                /// @brief `N`-D field values with units; shape matches `axes`.
                grid_type values;

                /**
                 * @brief Resizes `values` to match the lengths of `axes`.
                 */
                void resize_to_axes() {
                    std::array<size_t, N> shape {};
                    for (size_t i = 0; i < N; ++i) {
                        shape[ i ] = axes[ i ].get().size();
                    }
                    values.get().resize( shape );
                }

                /**
                 * @brief Returns a const reference to coordinate axis @p i.
                 * @param i Zero-based axis index (`0 <= i < N`).
                 * @return Const reference to `axes[i]`.
                 * @throws std::out_of_range If `i >= N`.
                 */
                const axis_type& axis( size_t i ) const {
                    if (i >= N) {
                        throw std::out_of_range(
                            "FieldGrid::axis(): axis index out of range" );
                    }
                    return axes[ i ];
                }

                /**
                 * @brief Returns a const reference to the coordinate axis
                 *        named @p label.
                 * @param label Axis label to look up.
                 * @return Const reference to the requested axis.
                 * @throws std::out_of_range If @p label is not found.
                 */
                const axis_type& axis( std::string_view label ) const {
                    return axis( axis_index( label ) );
                }

                /**
                 * @brief Clears stored field values and coordinate axes.
                 */
                void clear() {
                    values.get().clear();
                    for (size_t i = 0; i < N; ++i) {
                        axes[ i ].get().clear();
                    }
                }

                /**
                 * @brief Returns the number of grid points along axis @p i.
                 * @param i Zero-based axis index (`0 <= i < N`).
                 * @return Extent along axis @p i.
                 * @throws std::out_of_range If `i >= N`.
                 */
                size_t dim( size_t i ) const {
                    if (i >= N) {
                        throw std::out_of_range(
                            "FieldGrid::dim(): axis index out of range" );
                    }
                    return values.get().dim( i );
                }

                /**
                 * @brief Returns the number of grid points along the axis
                 *        named @p label.
                 * @param label Axis label to look up.
                 * @return Extent along axis @p label.
                 * @throws std::out_of_range If @p label is not found.
                 */
                size_t dim( std::string_view label ) const {
                    return dim( axis_index( label ) );
                }

                /**
                 * @brief Checks whether this grid defines an axis named
                 *        @p label.
                 * @param label Axis label to search for.
                 * @return `true` if found, `false` otherwise.
                 */
                bool has_axis( std::string_view label ) const noexcept {
                    for (size_t i = 0; i < N; ++i) {
                        if (axis_labels[ i ] == label) {
                            return true;
                        }
                    }
                    return false;
                }

                /**
                 * @brief Resolves an axis label to its zero-based dimension
                 *        index.
                 * @param label Axis label to look up.
                 * @return Zero-based axis index in `[0, N)`.
                 * @throws std::out_of_range If no axis matches @p label.
                 */
                size_t axis_index( std::string_view label ) const {
                    for (size_t i = 0; i < N; ++i) {
                        if (axis_labels[ i ] == label) {
                            return i;
                        }
                    }
                    std::ostringstream oss;
                    oss << "FieldGrid::axis_index(): unknown axis label '"
                        << label << "'";
                    throw std::out_of_range( oss.str() );
                }

                /**
                 * @brief Checks whether all axes are non-empty and match the
                 *        shape of `values`.
                 * @return `true` if consistent and non-empty, `false`
                 *         otherwise.
                 */
                bool validate() const noexcept {
                    for (size_t i = 0; i < N; ++i) {
                        const size_t n = axes[ i ].get().size();
                        if (n == 0 || n != values.get().dim( i )) {
                            return false;
                        }
                    }
                    return true;
                }

                /**
                 * @brief Validates grid consistency and throws if malformed.
                 * @throws std::invalid_argument If any axis is empty or does
                 *         not match the corresponding dimension of `values`.
                 */
                void require_valid() const {
                    for (size_t i = 0; i < N; ++i) {
                        const size_t ax_n  = axes[ i ].get().size();
                        const size_t val_n = values.get().dim( i );
                        if (ax_n == 0) {
                            std::ostringstream oss;
                            oss << "FieldGrid: axis " << i << " ('"
                                << axis_labels[ i ] << "') is empty";
                            throw std::invalid_argument( oss.str() );
                        }
                        if (ax_n != val_n) {
                            std::ostringstream oss;
                            oss << "FieldGrid: axis " << i << " ('"
                                << axis_labels[ i ] << "') length (" << ax_n
                                << ") does not match values dimension ("
                                << val_n << ")";
                            throw std::invalid_argument( oss.str() );
                        }
                    }
                }

                /**
                 * @brief Finds the nearest grid index along axis @p axis_dim
                 *        for coordinate @p coord.
                 *
                 * If both @p coord and `axes[axis_dim]` carry physical units,
                 * @p coord is converted to `axes[axis_dim]`'s units prior to
                 * comparison. If @p coord is unitless, its raw value is
                 * compared directly against `axes[axis_dim]`.
                 *
                 * @param axis_dim Zero-based axis index (`0 <= axis_dim < N`).
                 * @param coord Coordinate value (with optional units).
                 * @return Index of the closest grid sample along @p axis_dim.
                 * @throws std::out_of_range If `axis_dim >= N`.
                 * @throws std::invalid_argument If `axes[axis_dim]` is empty.
                 * @throws NCPA::units::InvalidConversion If units are
                 *         incompatible.
                 */
                size_t nearest_index(
                    size_t axis_dim,
                    const NCPA::units::WithUnits<double>& coord ) const {
                    if (axis_dim >= N) {
                        throw std::out_of_range(
                            "FieldGrid::nearest_index(): axis index out of "
                            "range" );
                    }
                    const auto& ax_vec = axes[ axis_dim ].get();
                    if (ax_vec.empty()) {
                        throw std::invalid_argument(
                            "FieldGrid::nearest_index(): axis is empty" );
                    }
                    double target = coord.get();
                    if (coord.has_units() && axes[ axis_dim ].has_units()) {
                        target = coord.get_as( *axes[ axis_dim ].get_units() );
                    }
                    size_t best_idx = 0;
                    double best_err = std::numeric_limits<double>::infinity();
                    for (size_t i = 0; i < ax_vec.size(); ++i) {
                        const double err = std::abs( ax_vec[ i ] - target );
                        if (err < best_err) {
                            best_err = err;
                            best_idx = i;
                        }
                    }
                    return best_idx;
                }

                /**
                 * @brief Extracts a reduced-dimension slice by fixing zero or
                 *        more axes to their nearest grid samples.
                 *
                 * Fixing `K` distinct axes produces:
                 * - `FieldGrid<N, T>` when `K == 0`
                 * - `FieldGrid<N - K, T>` when `0 < K < N`
                 * - `NCPA::units::WithUnits<T>` (0-D scalar) when `K == N`
                 *
                 * @param constant_axes Axis-value pairs specifying axes to
                 *        hold constant.
                 * @return `FieldSliceResult<T>` holding the sliced grid or
                 *         scalar.
                 * @throws std::invalid_argument If this grid is invalid or
                 *         any axis is listed more than once in
                 *         @p constant_axes.
                 * @throws std::out_of_range If any axis label is unknown.
                 * @throws NCPA::units::InvalidConversion If any `AxisValue`
                 *         has units incompatible with its target axis.
                 */
                FieldSliceResult<T> slice(
                    const std::vector<AxisValue>& constant_axes ) const {
                    require_valid();
                    if (constant_axes.empty()) {
                        return *this;
                    }

                    std::array<bool, N> is_fixed {};
                    std::array<size_t, N> fixed_idx {};
                    size_t fixed_count = 0;
                    for (const auto& av : constant_axes) {
                        const size_t d = axis_index( av.axis );
                        if (is_fixed[ d ]) {
                            std::ostringstream oss;
                            oss << "FieldGrid::slice(): duplicate constant "
                                   "axis '"
                                << av.axis << "'";
                            throw std::invalid_argument( oss.str() );
                        }
                        is_fixed[ d ]  = true;
                        fixed_idx[ d ] = nearest_index( d, av.value );
                        ++fixed_count;
                    }

                    const size_t remaining = N - fixed_count;
                    if (remaining == 0) {
                        return NCPA::units::WithUnits<T>(
                            values.get().at( fixed_idx ), values.get_units() );
                    }
                    if constexpr (N >= 2) {
                        if (remaining == 1) {
                            return _extract_subgrid<1>( is_fixed, fixed_idx );
                        }
                    }
                    if constexpr (N >= 3) {
                        if (remaining == 2) {
                            return _extract_subgrid<2>( is_fixed, fixed_idx );
                        }
                    }
                    // Unreachable for valid 1 <= N <= 3
                    return *this;
                }

            private:
                template<size_t M>
                FieldGrid<M, T> _extract_subgrid(
                    const std::array<bool, N>& is_fixed,
                    const std::array<size_t, N>& fixed_idx ) const {
                    FieldGrid<M, T> out;
                    std::array<size_t, M> free_dims {};
                    std::array<size_t, M> out_shape {};
                    size_t m = 0;
                    for (size_t d = 0; d < N; ++d) {
                        if (!is_fixed[ d ]) {
                            free_dims[ m ]       = d;
                            out.axis_labels[ m ] = axis_labels[ d ];
                            out.axes[ m ]        = axes[ d ];
                            out_shape[ m ]       = axes[ d ].get().size();
                            ++m;
                        }
                    }
                    out.values.set_units( values.get_units() );
                    out.values.get().resize( out_shape );

                    NCPA::arrays::Odometer<std::array<size_t, M>> odom(
                        out_shape );
                    while (odom) {
                        const auto out_idx             = odom.tap();
                        std::array<size_t, N> full_idx = fixed_idx;
                        for (size_t k = 0; k < M; ++k) {
                            full_idx[ free_dims[ k ] ] = out_idx[ k ];
                        }
                        out.values.get().at( out_idx )
                            = values.get().at( full_idx );
                    }
                    return out;
                }
        };

        /**
         * @brief Converts a complex-valued `FieldGrid` into real-valued
         *        magnitude (`|v|`), preserving axes and units.
         * @tparam N Grid dimensionality (1, 2, or 3).
         * @param grid Input complex field grid.
         * @return Real-valued `FieldGrid<N, double>` of element magnitudes.
         */
        template<size_t N>
        inline FieldGrid<N, double> magnitude(
            const FieldGrid<N, std::complex<double>>& grid ) {
            FieldGrid<N, double> out;
            out.axis_labels = grid.axis_labels;
            out.axes        = grid.axes;
            out.values.set_units( grid.values.get_units() );
            out.values.get().resize( grid.values.get().shape() );
            std::transform(
                grid.values.get().begin(), grid.values.get().end(),
                out.values.get().begin(),
                []( const std::complex<double>& v ) { return std::abs( v ); } );
            return out;
        }

        /**
         * @brief Converts a complex-valued `FieldGrid` into decibels
         *        (`20 * log10(|v| / reference)`), clamping zero-magnitude
         *        samples to @p floor_db.
         * @tparam N Grid dimensionality (1, 2, or 3).
         * @param grid Input complex field grid.
         * @param reference Positive reference amplitude (defaults to `1.0`).
         * @param floor_db Minimum dB floor used when `|v| == 0` (defaults to
         *        `-300.0`).
         * @return Real-valued `FieldGrid<N, double>` in decibels (unitless
         *         ratio).
         * @throws std::invalid_argument If `reference <= 0.0`.
         */
        template<size_t N>
        inline FieldGrid<N, double> to_db(
            const FieldGrid<N, std::complex<double>>& grid,
            double reference = 1.0, double floor_db = -300.0 ) {
            if (reference <= 0.0) {
                throw std::invalid_argument(
                    "to_db(): reference amplitude must be positive" );
            }
            FieldGrid<N, double> out;
            out.axis_labels = grid.axis_labels;
            out.axes        = grid.axes;
            out.values.set_units( nullptr );
            out.values.get().resize( grid.values.get().shape() );
            std::transform(
                grid.values.get().begin(), grid.values.get().end(),
                out.values.get().begin(),
                [ reference, floor_db ]( const std::complex<double>& v ) {
                    const double mag = std::abs( v );
                    if (mag <= 0.0) {
                        return floor_db;
                    }
                    return std::max( floor_db,
                                     20.0 * std::log10( mag / reference ) );
                } );
            return out;
        }

        /**
         * @brief Extracts the phase angle (`std::arg(v)`) in radians from a
         *        complex-valued `FieldGrid`.
         * @tparam N Grid dimensionality (1, 2, or 3).
         * @param grid Input complex field grid.
         * @return Real-valued `FieldGrid<N, double>` with units set to
         *         `NCPA::units::RADIANS`.
         */
        template<size_t N>
        inline FieldGrid<N, double> phase(
            const FieldGrid<N, std::complex<double>>& grid ) {
            FieldGrid<N, double> out;
            out.axis_labels = grid.axis_labels;
            out.axes        = grid.axes;
            out.values.set_units( NCPA::units::RADIANS );
            out.values.get().resize( grid.values.get().shape() );
            std::transform(
                grid.values.get().begin(), grid.values.get().end(),
                out.values.get().begin(),
                []( const std::complex<double>& v ) { return std::arg( v ); } );
            return out;
        }

    }  // namespace propagation
}  // namespace NCPA

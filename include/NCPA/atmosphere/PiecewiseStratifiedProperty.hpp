/**
 * @file NCPA/atmosphere/PiecewiseStratifiedProperty.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief 2-D piecewise-stratified atmospheric property (stepped along axis 0,
 *        continuously interpolated 1-D profiles along axis 1).
 *
 * Selects the nearest 1-D profile along axis 0 (e.g., range) using exact
 * midpoint change-points `(r[i] + r[i+1]) / 2` and evaluates the selected 1-D
 * `AtmosphericProperty` along axis 1 (e.g., altitude). Horizontal derivatives
 * along axis 0 evaluate to `0.0`.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere/PiecewiseStratifiedProperty.hpp"
 *
 * using namespace NCPA::atmos;
 *
 * axis_units_t ranges( { 0.0, 350.0, 500.0 }, "km" );
 * PiecewiseStratifiedProperty prop( ranges, profiles_1d );
 * double coords[ 2 ] = { 400.0, 10.0 };
 * double val = prop.eval_f( coords, 2 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/AtmosphericProperty.hpp"
#include "NCPA/atmosphere/AtmosphericPropertyBase.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/units.hpp"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace NCPA {
    namespace atmos {

        /**
         * @brief 2-D piecewise-stratified atmospheric property combining
         *        discrete outer-axis profile selection with 1-D vertical
         *        interpolation.
         *
         * Along axis 0 (outer coordinate, e.g. range), profiles are sorted in
         * ascending order and partitioned at exact midpoints
         * `(r[i] + r[i+1]) / 2`. Along axis 1 (inner coordinate, e.g. altitude),
         * the selected 1-D `AtmosphericProperty` is evaluated continuously.
         */
        class PiecewiseStratifiedProperty : public AtmosphericPropertyBase {
            public:
                /// @brief Default constructor creating an empty property.
                PiecewiseStratifiedProperty() = default;

                /**
                 * @brief Constructs a piecewise-stratified 2-D property from an
                 *        outer axis and matching 1-D profiles.
                 *
                 * Automatically harmonizes all profile value and axis-1 units
                 * to match `profiles[0]`, sorts profiles by ascending outer
                 * coordinate, and computes midpoint change-points.
                 *
                 * @param outer_axis Outer coordinate axis (axis 0) with units.
                 * @param profiles Vector of valid 1-D `AtmosphericProperty`
                 *        instances, one per coordinate in @p outer_axis.
                 * @throws std::invalid_argument If inputs are empty, sizes
                 *         mismatch, or any profile is null or not 1-D.
                 */
                PiecewiseStratifiedProperty(
                    axis_units_t outer_axis,
                    std::vector<AtmosphericProperty> profiles ) :
                    _outer_axis( std::move( outer_axis ) ),
                    _profiles( std::move( profiles ) ) {
                    if (_outer_axis.get().empty() || _profiles.empty()) {
                        throw std::invalid_argument(
                            "PiecewiseStratifiedProperty: outer axis and "
                            "profiles must be non-empty" );
                    }
                    if (_outer_axis.get().size() != _profiles.size()) {
                        throw std::invalid_argument(
                            "PiecewiseStratifiedProperty: outer axis length "
                            "must match number of 1-D profiles" );
                    }
                    for (size_t i = 0; i < _profiles.size(); ++i) {
                        if (!_profiles[ i ]
                            || _profiles[ i ].dimensions() != 1) {
                            throw std::invalid_argument(
                                "PiecewiseStratifiedProperty: all profiles "
                                "must be valid 1-D AtmosphericProperty "
                                "instances" );
                        }
                    }
                    // Ensure all profiles share consistent value & axis-1 units
                    auto val_u = _profiles[ 0 ].get_units();
                    auto ax1_u = _profiles[ 0 ].get_axis_units( 0 );
                    for (size_t i = 1; i < _profiles.size(); ++i) {
                        if (val_u != nullptr) {
                            _profiles[ i ].convert_units( *val_u );
                        }
                        if (ax1_u != nullptr) {
                            _profiles[ i ].convert_axis_units( 0, *ax1_u );
                        }
                    }
                    _sort_and_build_change_points();
                }

                /**
                 * @brief Creates a deep polymorphic copy of this property.
                 * @return Owning pointer to the cloned `PiecewiseStratifiedProperty`.
                 */
                std::unique_ptr<AtmosphericPropertyBase> clone()
                    const override {
                    return std::make_unique<PiecewiseStratifiedProperty>(
                        *this );
                }

                /**
                 * @brief Returns the dimensionality (always `2`).
                 * @return `2`.
                 */
                size_t dimensions() const override { return 2; }

                /**
                 * @brief Returns the physical units of the property values.
                 * @return Pointer to the value `Unit`, or `nullptr` if unitless.
                 * @throws std::logic_error If no profiles are set.
                 */
                units_ptr_t get_units() const override {
                    _check_non_empty();
                    return _profiles[ 0 ].get_units();
                }

                /**
                 * @brief Converts property values across all stored 1-D
                 *        profiles to @p new_units.
                 * @param new_units Target value units.
                 */
                void convert_units(
                    const NCPA::units::Unit& new_units ) override {
                    for (auto& p : _profiles) {
                        p.convert_units( new_units );
                    }
                }

                /**
                 * @brief Returns the physical units of axis @p dim (`0` for
                 *        outer range axis, `1` for inner vertical axis).
                 * @param dim Zero-based axis index (`0` or `1`).
                 * @return Pointer to the axis `Unit`, or `nullptr` if unitless.
                 * @throws std::out_of_range If `dim >= 2`.
                 * @throws std::logic_error If no profiles are set.
                 */
                units_ptr_t get_axis_units( size_t dim ) const override {
                    _validate_axis( dim );
                    _check_non_empty();
                    return ( dim == 0 ) ? _outer_axis.get_units()
                                        : _profiles[ 0 ].get_axis_units( 0 );
                }

                /**
                 * @brief Converts axis @p dim in-place to @p new_units.
                 *
                 * Converting axis 0 also rebuilds the midpoint change-points.
                 *
                 * @param dim Zero-based axis index (`0` or `1`).
                 * @param new_units Target axis units.
                 * @throws std::out_of_range If `dim >= 2`.
                 */
                void convert_axis_units(
                    size_t dim, const NCPA::units::Unit& new_units ) override {
                    _validate_axis( dim );
                    if (dim == 0) {
                        _outer_axis.convert_units( new_units );
                        _build_change_points();
                    } else {
                        for (auto& p : _profiles) {
                            p.convert_axis_units( 0, new_units );
                        }
                    }
                }

                /**
                 * @brief Returns the number of points along axis @p dim (`0`
                 *        for profile count, `1` for first profile's length).
                 * @param dim Zero-based axis index (`0` or `1`).
                 * @return Number of samples along axis @p dim.
                 * @throws std::out_of_range If `dim >= 2`.
                 * @throws std::logic_error If no profiles are set.
                 */
                size_t size( size_t dim ) const override {
                    _validate_axis( dim );
                    _check_non_empty();
                    return ( dim == 0 ) ? _outer_axis.get().size()
                                        : _profiles[ 0 ].size( 0 );
                }

                /**
                 * @brief Returns the `[min, max]` coordinate bounds of axis
                 *        @p dim (encompassing all profiles for axis 1).
                 * @param dim Zero-based axis index (`0` or `1`).
                 * @return Pair of `{min, max}` axis limits.
                 * @throws std::out_of_range If `dim >= 2`.
                 * @throws std::logic_error If no profiles are set.
                 */
                std::pair<double, double> axis_limits(
                    size_t dim ) const override {
                    _validate_axis( dim );
                    _check_non_empty();
                    if (dim == 0) {
                        return { _outer_axis.get().front(),
                                 _outer_axis.get().back() };
                    }
                    auto lim = _profiles[ 0 ].axis_limits( 0 );
                    for (size_t i = 1; i < _profiles.size(); ++i) {
                        auto li    = _profiles[ i ].axis_limits( 0 );
                        lim.first  = std::min( lim.first, li.first );
                        lim.second = std::max( lim.second, li.second );
                    }
                    return lim;
                }

                /**
                 * @brief Returns a copy of axis @p dim with units.
                 * @param dim Zero-based axis index (`0` for outer axis, `1`
                 *        for first profile's axis).
                 * @return Coordinate axis with units.
                 * @throws std::out_of_range If `dim >= 2`.
                 * @throws std::logic_error If no profiles are set.
                 */
                axis_units_t axis( size_t dim ) const override {
                    _validate_axis( dim );
                    _check_non_empty();
                    return ( dim == 0 ) ? _outer_axis
                                        : _profiles[ 0 ].axis( 0 );
                }

                /**
                 * @brief Sets the 1-D interpolator algorithm for every stored
                 *        vertical profile.
                 * @param type 1-D interpolator type.
                 */
                void set_interpolator(
                    NCPA::interpolation::interpolator_type_t type ) override {
                    for (auto& p : _profiles) {
                        p.set_interpolator( type );
                    }
                }

                /**
                 * @brief Sets the extrapolation policy for every stored 1-D
                 *        profile.
                 * @param type Extrapolator policy.
                 */
                void set_extrapolator(
                    NCPA::interpolation::extrapolator_type type ) override {
                    for (auto& p : _profiles) {
                        p.set_extrapolator( type );
                    }
                }

                /**
                 * @brief Sets the extrapolation policy along axis @p dim
                 *        (effective for axis 1; no-op for stepped axis 0).
                 * @param dim Zero-based axis index (`0` or `1`).
                 * @param type Extrapolator policy.
                 * @throws std::out_of_range If `dim >= 2`.
                 */
                void set_extrapolator(
                    size_t dim,
                    NCPA::interpolation::extrapolator_type type ) override {
                    _validate_axis( dim );
                    if (dim == 1) {
                        for (auto& p : _profiles) {
                            p.set_extrapolator( 0, type );
                        }
                    }
                }

                /**
                 * @brief Enables or disables strict bounds checking on all
                 *        stored 1-D profiles.
                 * @param tf `true` to forbid extrapolation, `false` otherwise.
                 */
                void set_strict( bool tf ) override {
                    _strict = tf;
                    for (auto& p : _profiles) {
                        p.set_strict( tf );
                    }
                }

                /**
                 * @brief Resamples all 1-D profiles along axis 1 onto
                 *        @p new_axis.
                 * @param dim Must be `1` (resampling discrete axis 0 is forbidden).
                 * @param new_axis Target coordinate vector with optional units.
                 * @throws std::out_of_range If `dim >= 2`.
                 * @throws std::invalid_argument If `dim == 0`.
                 */
                void resample( size_t dim,
                               const axis_units_t& new_axis ) override {
                    _validate_axis( dim );
                    if (dim == 0) {
                        throw std::invalid_argument(
                            "PiecewiseStratifiedProperty::resample: cannot "
                            "resample discrete outer axis 0" );
                    }
                    for (auto& p : _profiles) {
                        p.resample( 0, new_axis );
                    }
                }

                /**
                 * @brief Resamples all 1-D profiles along axis 1 onto a
                 *        uniform step size @p new_step.
                 * @param dim Must be `1` (resampling discrete axis 0 is forbidden).
                 * @param new_step Positive uniform grid spacing.
                 * @throws std::out_of_range If `dim >= 2`.
                 * @throws std::invalid_argument If `dim == 0`.
                 */
                void resample( size_t dim, double new_step ) override {
                    _validate_axis( dim );
                    if (dim == 0) {
                        throw std::invalid_argument(
                            "PiecewiseStratifiedProperty::resample: cannot "
                            "resample discrete outer axis 0" );
                    }
                    for (auto& p : _profiles) {
                        p.resample( 0, new_step );
                    }
                }

                /**
                 * @brief Evaluates the property at `coords = {outer, inner}`.
                 * @param coords Pointer to 2 coordinates `{axis0, axis1}`.
                 * @param ncoords Must be `2`.
                 * @return Evaluated value from the nearest 1-D profile.
                 * @throws std::invalid_argument If `ncoords != 2`.
                 * @throws std::logic_error If no profiles are set.
                 */
                double eval_f( const double *coords,
                               size_t ncoords ) const override {
                    _validate_coord_count( ncoords );
                    _check_non_empty();
                    return _profiles[ _profile_index( coords[ 0 ] ) ].eval_f(
                        coords[ 1 ] );
                }

                /**
                 * @brief Evaluates the first partial derivative along axis
                 *        @p wrt (`0.0` along stepped axis 0, profile derivative
                 *        along axis 1).
                 * @param coords Pointer to 2 coordinates `{axis0, axis1}`.
                 * @param ncoords Must be `2`.
                 * @param wrt Differentiation axis (`0` or `1`).
                 * @return First partial derivative value.
                 * @throws std::invalid_argument If `ncoords != 2`.
                 * @throws std::out_of_range If `wrt >= 2`.
                 * @throws std::logic_error If no profiles are set.
                 */
                double eval_df( const double *coords, size_t ncoords,
                                size_t wrt ) const override {
                    _validate_coord_count( ncoords );
                    _validate_axis( wrt );
                    _check_non_empty();
                    if (wrt == 0) {
                        return 0.0;
                    }
                    return _profiles[ _profile_index( coords[ 0 ] ) ].eval_df(
                        coords[ 1 ], 0 );
                }

                /**
                 * @brief Evaluates the second partial derivative (non-zero only
                 *        when `wrt1 == 1 && wrt2 == 1`).
                 * @param coords Pointer to 2 coordinates `{axis0, axis1}`.
                 * @param ncoords Must be `2`.
                 * @param wrt1 First differentiation axis (`0` or `1`).
                 * @param wrt2 Second differentiation axis (`0` or `1`).
                 * @return Second partial derivative value.
                 * @throws std::invalid_argument If `ncoords != 2`.
                 * @throws std::out_of_range If `wrt1 >= 2` or `wrt2 >= 2`.
                 * @throws std::logic_error If no profiles are set.
                 */
                double eval_ddf( const double *coords, size_t ncoords,
                                 size_t wrt1, size_t wrt2 ) const override {
                    _validate_coord_count( ncoords );
                    _validate_axis( wrt1 );
                    _validate_axis( wrt2 );
                    _check_non_empty();
                    if (wrt1 == 1 && wrt2 == 1) {
                        return _profiles[ _profile_index( coords[ 0 ] ) ]
                            .eval_ddf( coords[ 1 ], 0, 0 );
                    }
                    return 0.0;
                }

                /**
                 * @brief Returns `true` if two coordinates fall within the same
                 *        piecewise-stratified range segment (same 1-D profile).
                 * @param coords1 Pointer to first coordinate vector.
                 * @param coords2 Pointer to second coordinate vector.
                 * @param ncoords Number of coordinates in each vector.
                 * @return `true` if `coords1[0]` and `coords2[0]` select the
                 *         same 1-D profile.
                 * @throws std::logic_error If no profiles are set.
                 */
                bool same( const double *coords1, const double *coords2,
                           size_t ncoords ) const override {
                    _check_non_empty();
                    if (ncoords == 0) {
                        return true;
                    }
                    return _profile_index( coords1[ 0 ] )
                        == _profile_index( coords2[ 0 ] );
                }

                /**
                 * @brief Returns the zero-based index of the 1-D profile active
                 *        at @p outer_coord.
                 * @param outer_coord Coordinate along axis 0 in current axis units.
                 * @return Active profile index.
                 * @throws std::logic_error If no profiles are set.
                 */
                size_t profile_index( double outer_coord ) const {
                    _check_non_empty();
                    return _profile_index( outer_coord );
                }

                /**
                 * @brief Returns a const reference to the 1-D
                 *        `AtmosphericProperty` active at @p outer_coord.
                 * @param outer_coord Coordinate along axis 0 in current axis units.
                 * @return Const reference to the selected 1-D profile.
                 * @throws std::logic_error If no profiles are set.
                 */
                const AtmosphericProperty& extract( double outer_coord ) const {
                    _check_non_empty();
                    return _profiles[ _profile_index( outer_coord ) ];
                }

                /**
                 * @brief Returns the sorted midpoint change-points separating
                 *        adjacent profiles along axis 0.
                 * @return Const reference to the vector of change-point coordinates.
                 */
                const std::vector<double>& change_points() const noexcept {
                    return _change_points;
                }

            private:
                void _check_non_empty() const {
                    if (_profiles.empty()) {
                        throw std::logic_error(
                            "PiecewiseStratifiedProperty: no profiles set" );
                    }
                }

                void _sort_and_build_change_points() {
                    const size_t n = _profiles.size();
                    std::vector<size_t> order( n );
                    for (size_t i = 0; i < n; ++i) {
                        order[ i ] = i;
                    }
                    const auto& r = _outer_axis.get();
                    std::sort( order.begin(), order.end(),
                               [ &r ]( size_t a, size_t b ) {
                                   return r[ a ] < r[ b ];
                               } );
                    bool sorted = true;
                    for (size_t i = 0; i < n; ++i) {
                        if (order[ i ] != i) {
                            sorted = false;
                            break;
                        }
                    }
                    if (!sorted) {
                        std::vector<double> new_r( n );
                        std::vector<AtmosphericProperty> new_p;
                        new_p.reserve( n );
                        for (size_t i = 0; i < n; ++i) {
                            new_r[ i ] = r[ order[ i ] ];
                            new_p.push_back( std::move( _profiles[ order[ i ] ] ) );
                        }
                        _outer_axis.set( std::move( new_r ) );
                        _profiles = std::move( new_p );
                    }
                    _build_change_points();
                }

                void _build_change_points() {
                    _change_points.clear();
                    const auto& r = _outer_axis.get();
                    if (r.size() <= 1) {
                        return;
                    }
                    _change_points.reserve( r.size() - 1 );
                    for (size_t i = 0; i + 1 < r.size(); ++i) {
                        _change_points.push_back( 0.5 * ( r[ i ] + r[ i + 1 ] ) );
                    }
                }

                size_t _profile_index( double r ) const {
                    auto it = std::upper_bound( _change_points.begin(),
                                                _change_points.end(), r );
                    return static_cast<size_t>( it - _change_points.begin() );
                }

                axis_units_t _outer_axis;
                std::vector<AtmosphericProperty> _profiles;
                std::vector<double> _change_points;
        };

    }  // namespace atmos
}  // namespace NCPA

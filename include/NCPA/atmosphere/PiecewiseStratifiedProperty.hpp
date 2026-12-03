/**
 * @file PiecewiseStratifiedProperty.hpp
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

        class PiecewiseStratifiedProperty : public AtmosphericPropertyBase {
            public:
                PiecewiseStratifiedProperty() = default;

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

                std::unique_ptr<AtmosphericPropertyBase> clone()
                    const override {
                    return std::make_unique<PiecewiseStratifiedProperty>(
                        *this );
                }

                size_t dimensions() const override { return 2; }

                units_ptr_t get_units() const override {
                    _check_non_empty();
                    return _profiles[ 0 ].get_units();
                }

                void convert_units(
                    const NCPA::units::Unit& new_units ) override {
                    for (auto& p : _profiles) {
                        p.convert_units( new_units );
                    }
                }

                units_ptr_t get_axis_units( size_t dim ) const override {
                    _validate_axis( dim );
                    _check_non_empty();
                    return ( dim == 0 ) ? _outer_axis.get_units()
                                        : _profiles[ 0 ].get_axis_units( 0 );
                }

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

                size_t size( size_t dim ) const override {
                    _validate_axis( dim );
                    _check_non_empty();
                    return ( dim == 0 ) ? _outer_axis.get().size()
                                        : _profiles[ 0 ].size( 0 );
                }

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

                axis_units_t axis( size_t dim ) const override {
                    _validate_axis( dim );
                    _check_non_empty();
                    return ( dim == 0 ) ? _outer_axis
                                        : _profiles[ 0 ].axis( 0 );
                }

                void set_interpolator(
                    NCPA::interpolation::interpolator_type_t type ) override {
                    for (auto& p : _profiles) {
                        p.set_interpolator( type );
                    }
                }

                void set_extrapolator(
                    NCPA::interpolation::extrapolator_type type ) override {
                    for (auto& p : _profiles) {
                        p.set_extrapolator( type );
                    }
                }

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

                void set_strict( bool tf ) override {
                    _strict = tf;
                    for (auto& p : _profiles) {
                        p.set_strict( tf );
                    }
                }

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

                double eval_f( const double *coords,
                               size_t ncoords ) const override {
                    _validate_coord_count( ncoords );
                    _check_non_empty();
                    return _profiles[ _profile_index( coords[ 0 ] ) ].eval_f(
                        coords[ 1 ] );
                }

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

                bool same( const double *coords1, const double *coords2,
                           size_t ncoords ) const override {
                    _check_non_empty();
                    if (ncoords == 0) {
                        return true;
                    }
                    return _profile_index( coords1[ 0 ] )
                        == _profile_index( coords2[ 0 ] );
                }

                size_t profile_index( double outer_coord ) const {
                    _check_non_empty();
                    return _profile_index( outer_coord );
                }

                const AtmosphericProperty& extract( double outer_coord ) const {
                    _check_non_empty();
                    return _profiles[ _profile_index( outer_coord ) ];
                }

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

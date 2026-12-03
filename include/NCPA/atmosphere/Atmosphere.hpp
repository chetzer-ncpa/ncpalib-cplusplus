/**
 * @file Atmosphere.hpp
 * @brief Unified, dimension-agnostic (1D, 2D, or 3D) atmospheric model.
 *
 * `NCPA::atmos::Atmosphere` models an atmosphere of arbitrary dimensionality
 * (`1`, `2`, or `3`) in any coordinate system. Axes are addressed by numeric
 * index (`0..D-1`) or optional string label (e.g., `"z"`, `"r"`, `"theta"`,
 * `"x"`, `"y"`).
 *
 * Each property is stored under a `std::string` key as an
 * `AtmosphericProperty` (which may independently be 0D scalar, 1D, 2D, 3D, or
 * a custom procedural/file-backed subclass of `AtmosphericPropertyBase`) paired
 * with an axis mapping into the atmosphere's axes:
 * - A 0-D scalar property (`Z0`) has an empty mapping `{}` (constant everywhere;
 *   all derivatives are `0.0`).
 * - A 1-D stratified profile (`T(z)`) in a 2-D `(r, z)` or 3-D `(x, y, z)`
 *   atmosphere maps to `{1}` or `{2}` (`{ "z" }`); horizontal derivatives are
 *   automatically `0.0`.
 * - A 2-D surface field (`Z0(x, y)`) in a 3-D atmosphere maps to `{0, 1}`
 *   (`{ "x", "y" }`).
 * - A full $D$-D field uses the identity mapping `{0, ..., D-1}` by default.
 *
 * Primary evaluation methods follow `NCPA::interpolation::Interpolator`
 * (`eval_f`, `eval_df`, `eval_ddf`), with `Atmosphere3D`-style aliases
 * (`get`, `get_first_derivative`, `get_second_derivative`).
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere.hpp"
 *
 * using namespace NCPA::atmos;
 * using NCPA::units::WithUnits;
 *
 * Atmosphere atm( { "r", "z" } );
 * axis_units_t r( { 0.0, 100.0, 200.0 }, "km" );
 * axis_units_t z( { 0.0, 1.0, 2.0, 3.0 }, "km" );
 * atm.set_axis( "r", r ).set_axis( "z", z );
 *
 * // 0-D scalar, 1-D stratified profile along "z", and 2-D field on ("r","z")
 * atm.add_property( "Z0", WithUnits<double>( 0.0, "m" ) );
 * axis_units_t t_vals( { 288.0, 281.5, 275.0, 268.5 }, "K" );
 * atm.add_property( "T", AtmosphericProperty( z, t_vals ), { "z" } );
 *
 * double T_mid = atm.eval_f( "T", 50.0, 1.5 );
 * double dTdz  = atm.eval_df( "T", 50.0, 1.5, "z" );
 * double dTdr  = atm.eval_df( "T", 50.0, 1.5, "r" );   // 0.0 (stratified)
 * atm.convert_units( "T", "degC" );
 * atm.convert_axis_units( "z", "m" );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/AtmosphericProperty.hpp"
#include "NCPA/atmosphere/AtmosphericPropertyBase.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/atmosphere/GridProperty.hpp"
#include "NCPA/atmosphere/PiecewiseStratifiedProperty.hpp"
#include "NCPA/atmosphere/ScalarProperty.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/units.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace NCPA {
    namespace atmos {

        class Atmosphere {
            public:
                struct AxisInfo {
                        std::string label;
                        axis_units_t grid;
                };

                struct PropertyEntry {
                        AtmosphericProperty property;
                        std::vector<size_t> axis_map;
                };

                Atmosphere() = default;

                explicit Atmosphere( size_t ndims ) : _axes( ndims ) {}

                explicit Atmosphere( std::vector<std::string> axis_labels ) {
                    _axes.reserve( axis_labels.size() );
                    for (auto& lbl : axis_labels) {
                        AxisInfo info;
                        info.label = std::move( lbl );
                        _axes.push_back( std::move( info ) );
                    }
                    _validate_unique_labels();
                }

                Atmosphere( std::vector<axis_units_t> axes,
                            std::vector<std::string> axis_labels = {} ) {
                    if (!axis_labels.empty()
                        && axis_labels.size() != axes.size()) {
                        throw std::invalid_argument(
                            "Atmosphere: axis_labels count must match axes "
                            "count" );
                    }
                    _axes.reserve( axes.size() );
                    for (size_t i = 0; i < axes.size(); ++i) {
                        AxisInfo info;
                        if (!axis_labels.empty()) {
                            info.label = std::move( axis_labels[ i ] );
                        }
                        info.grid = std::move( axes[ i ] );
                        _axes.push_back( std::move( info ) );
                    }
                    _validate_unique_labels();
                }

                Atmosphere( const Atmosphere& )                = default;
                Atmosphere( Atmosphere&& ) noexcept            = default;
                Atmosphere& operator=( const Atmosphere& )     = default;
                Atmosphere& operator=( Atmosphere&& ) noexcept = default;
                ~Atmosphere()                                  = default;

                friend void swap( Atmosphere& a, Atmosphere& b ) noexcept {
                    using std::swap;
                    swap( a._axes, b._axes );
                    swap( a._properties, b._properties );
                }

                explicit operator bool() const noexcept {
                    return !_axes.empty() || !_properties.empty();
                }

                // -------------------------------------------------------------
                // Coordinate axes & metadata
                // -------------------------------------------------------------
                size_t dimensions() const noexcept { return _axes.size(); }

                size_t axis_index( std::string_view label ) const {
                    for (size_t i = 0; i < _axes.size(); ++i) {
                        if (!_axes[ i ].label.empty()
                            && _axes[ i ].label == label) {
                            return i;
                        }
                    }
                    throw std::out_of_range(
                        "Atmosphere: unknown axis label '"
                        + std::string( label ) + "'" );
                }

                bool has_axis( std::string_view label ) const noexcept {
                    for (const auto& ax : _axes) {
                        if (!ax.label.empty() && ax.label == label) {
                            return true;
                        }
                    }
                    return false;
                }

                const std::string& axis_label( size_t dim ) const {
                    _validate_axis( dim );
                    return _axes[ dim ].label;
                }

                Atmosphere& set_axis_label( size_t dim, std::string label ) {
                    _validate_axis( dim );
                    _axes[ dim ].label = std::move( label );
                    _validate_unique_labels();
                    return *this;
                }

                Atmosphere& set_axis( size_t dim, axis_units_t ax ) {
                    if (dim >= _axes.size()) {
                        _axes.resize( dim + 1 );
                    }
                    _axes[ dim ].grid = std::move( ax );
                    return *this;
                }

                Atmosphere& set_axis( std::string_view label,
                                      axis_units_t ax ) {
                    return set_axis( axis_index( label ), std::move( ax ) );
                }

                Atmosphere& set_axis_units( size_t dim,
                                            const NCPA::units::Unit *u ) {
                    _validate_axis( dim );
                    _axes[ dim ].grid.set_units( u );
                    return *this;
                }

                Atmosphere& set_axis_units( size_t dim,
                                            const NCPA::units::Unit& u ) {
                    return set_axis_units( dim, &u );
                }

                Atmosphere& set_axis_units( size_t dim, std::string_view u ) {
                    return set_axis_units(
                        dim, NCPA::units::Units::from_string( u ) );
                }

                units_ptr_t get_axis_units( size_t dim ) const {
                    _validate_axis( dim );
                    if (_axes[ dim ].grid.has_units()) {
                        return _axes[ dim ].grid.get_units();
                    }
                    for (const auto& kv : _properties) {
                        const auto& map = kv.second.axis_map;
                        for (size_t k = 0; k < map.size(); ++k) {
                            if (map[ k ] == dim) {
                                return kv.second.property.get_axis_units( k );
                            }
                        }
                    }
                    return nullptr;
                }

                units_ptr_t get_axis_units( std::string_view label ) const {
                    return get_axis_units( axis_index( label ) );
                }

                axis_units_t get_axis_vector( size_t dim ) const {
                    _validate_axis( dim );
                    if (!_axes[ dim ].grid.empty()) {
                        return _axes[ dim ].grid;
                    }
                    for (const auto& kv : _properties) {
                        const auto& map = kv.second.axis_map;
                        for (size_t k = 0; k < map.size(); ++k) {
                            if (map[ k ] == dim) {
                                return kv.second.property.axis( k );
                            }
                        }
                    }
                    return _axes[ dim ].grid;
                }

                axis_units_t get_axis_vector( std::string_view label ) const {
                    return get_axis_vector( axis_index( label ) );
                }

                size_t size( size_t dim = 0 ) const {
                    _validate_axis( dim );
                    if (!_axes[ dim ].grid.empty()) {
                        return _axes[ dim ].grid.get().size();
                    }
                    for (const auto& kv : _properties) {
                        const auto& map = kv.second.axis_map;
                        for (size_t k = 0; k < map.size(); ++k) {
                            if (map[ k ] == dim) {
                                return kv.second.property.size( k );
                            }
                        }
                    }
                    return 0;
                }

                size_t size( std::string_view label ) const {
                    return size( axis_index( label ) );
                }

                std::pair<double, double> axis_limits( size_t dim = 0 ) const {
                    _validate_axis( dim );
                    if (!_axes[ dim ].grid.empty()) {
                        const auto& v = _axes[ dim ].grid.get();
                        return { v.front(), v.back() };
                    }
                    bool found = false;
                    double lo  = std::numeric_limits<double>::max();
                    double hi  = std::numeric_limits<double>::lowest();
                    for (const auto& kv : _properties) {
                        const auto& map = kv.second.axis_map;
                        for (size_t k = 0; k < map.size(); ++k) {
                            if (map[ k ] == dim) {
                                auto lim = kv.second.property.axis_limits( k );
                                lo       = std::min( lo, lim.first );
                                hi       = std::max( hi, lim.second );
                                found    = true;
                            }
                        }
                    }
                    if (!found) {
                        throw std::logic_error(
                            "Atmosphere::axis_limits: no grid or property "
                            "defined on axis "
                            + std::to_string( dim ) );
                    }
                    return { lo, hi };
                }

                std::pair<double, double> axis_limits(
                    std::string_view label ) const {
                    return axis_limits( axis_index( label ) );
                }

                double get_minimum_axis( size_t dim = 0 ) const {
                    return axis_limits( dim ).first;
                }

                double get_minimum_axis( std::string_view label ) const {
                    return axis_limits( label ).first;
                }

                double get_maximum_axis( size_t dim = 0 ) const {
                    return axis_limits( dim ).second;
                }

                double get_maximum_axis( std::string_view label ) const {
                    return axis_limits( label ).second;
                }

                // -------------------------------------------------------------
                // Unit conversion (axes and properties)
                // -------------------------------------------------------------
                Atmosphere& convert_axis_units(
                    size_t dim, const NCPA::units::Unit& new_units ) {
                    _validate_axis( dim );
                    if (_axes[ dim ].grid.has_units()) {
                        _axes[ dim ].grid.convert_units( new_units );
                    } else {
                        _axes[ dim ].grid.set_units( &new_units );
                    }
                    for (auto& kv : _properties) {
                        const auto& map = kv.second.axis_map;
                        for (size_t k = 0; k < map.size(); ++k) {
                            if (map[ k ] == dim) {
                                kv.second.property.convert_axis_units(
                                    k, new_units );
                            }
                        }
                    }
                    return *this;
                }

                Atmosphere& convert_axis_units(
                    size_t dim, const NCPA::units::Unit *new_units ) {
                    if (new_units == nullptr) {
                        throw NCPA::units::UnitsNotSet(
                            "Atmosphere::convert_axis_units: null unit "
                            "pointer" );
                    }
                    return convert_axis_units( dim, *new_units );
                }

                Atmosphere& convert_axis_units( size_t dim,
                                                std::string_view new_units ) {
                    return convert_axis_units(
                        dim, *NCPA::units::Units::from_string( new_units ) );
                }

                Atmosphere& convert_axis_units(
                    std::string_view label,
                    const NCPA::units::Unit& new_units ) {
                    return convert_axis_units( axis_index( label ), new_units );
                }

                Atmosphere& convert_axis_units(
                    std::string_view label,
                    const NCPA::units::Unit *new_units ) {
                    return convert_axis_units( axis_index( label ), new_units );
                }

                Atmosphere& convert_axis_units( std::string_view label,
                                                std::string_view new_units ) {
                    return convert_axis_units( axis_index( label ), new_units );
                }

                Atmosphere& convert_units(
                    const std::string& key,
                    const NCPA::units::Unit& new_units ) {
                    _entry( key ).property.convert_units( new_units );
                    return *this;
                }

                Atmosphere& convert_units(
                    const std::string& key,
                    const NCPA::units::Unit *new_units ) {
                    _entry( key ).property.convert_units( new_units );
                    return *this;
                }

                Atmosphere& convert_units( const std::string& key,
                                           std::string_view new_units ) {
                    _entry( key ).property.convert_units( new_units );
                    return *this;
                }

                units_ptr_t get_units( const std::string& key ) const {
                    return _entry( key ).property.get_units();
                }

                // -------------------------------------------------------------
                // Property management (add, copy, remove, inspect)
                // -------------------------------------------------------------
                Atmosphere& add_property( const std::string& key,
                                          AtmosphericProperty prop,
                                          std::vector<size_t> axis_map ) {
                    if (!prop) {
                        throw std::invalid_argument(
                            "Atmosphere::add_property: property is null" );
                    }
                    const size_t pdims = prop.dimensions();
                    if (axis_map.size() != pdims) {
                        std::ostringstream oss;
                        oss << "Atmosphere::add_property('" << key
                            << "'): axis_map length (" << axis_map.size()
                            << ") must match property dimensionality (" << pdims
                            << ")";
                        throw std::invalid_argument( oss.str() );
                    }
                    for (size_t i = 0; i < axis_map.size(); ++i) {
                        if (axis_map[ i ] >= _axes.size()) {
                            std::ostringstream oss;
                            oss << "Atmosphere::add_property('" << key
                                << "'): axis_map[" << i
                                << "] = " << axis_map[ i ]
                                << " out of range for " << _axes.size()
                                << "-D atmosphere";
                            throw std::out_of_range( oss.str() );
                        }
                        for (size_t j = i + 1; j < axis_map.size(); ++j) {
                            if (axis_map[ i ] == axis_map[ j ]) {
                                throw std::invalid_argument(
                                    "Atmosphere::add_property('" + key
                                    + "'): duplicate axis index in axis_map" );
                            }
                        }
                    }

                    // Harmonize axis units between atmosphere and property
                    for (size_t k = 0; k < pdims; ++k) {
                        size_t d   = axis_map[ k ];
                        auto atm_u = _axes[ d ].grid.get_units();
                        auto prop_u = prop.get_axis_units( k );
                        if (atm_u != nullptr && prop_u != nullptr
                            && !atm_u->equals( prop_u )) {
                            prop.convert_axis_units( k, *atm_u );
                        } else if (atm_u == nullptr && prop_u != nullptr) {
                            _axes[ d ].grid.set_units( prop_u );
                        }
                    }

                    _properties[ key ]
                        = PropertyEntry { std::move( prop ),
                                          std::move( axis_map ) };
                    return *this;
                }

                Atmosphere& add_property(
                    const std::string& key, AtmosphericProperty prop,
                    std::initializer_list<size_t> axis_map ) {
                    return add_property( key, std::move( prop ),
                                         std::vector<size_t>( axis_map ) );
                }

                Atmosphere& add_property(
                    const std::string& key, AtmosphericProperty prop,
                    std::initializer_list<std::string_view> axis_labels ) {
                    std::vector<size_t> map;
                    map.reserve( axis_labels.size() );
                    for (auto lbl : axis_labels) {
                        map.push_back( axis_index( lbl ) );
                    }
                    return add_property( key, std::move( prop ),
                                         std::move( map ) );
                }

                Atmosphere& add_property(
                    const std::string& key, AtmosphericProperty prop,
                    const std::vector<std::string>& axis_labels ) {
                    std::vector<size_t> map;
                    map.reserve( axis_labels.size() );
                    for (const auto& lbl : axis_labels) {
                        map.push_back( axis_index( lbl ) );
                    }
                    return add_property( key, std::move( prop ),
                                         std::move( map ) );
                }

                Atmosphere& add_property( const std::string& key,
                                          AtmosphericProperty prop ) {
                    if (!prop) {
                        throw std::invalid_argument(
                            "Atmosphere::add_property: property is null" );
                    }
                    const size_t pdims = prop.dimensions();
                    if (pdims == 0) {
                        return add_property( key, std::move( prop ),
                                             std::vector<size_t> {} );
                    }
                    if (_axes.empty()) {
                        _axes.resize( pdims );
                    }
                    if (pdims != _axes.size()) {
                        std::ostringstream oss;
                        oss << "Atmosphere::add_property('" << key
                            << "'): property is " << pdims
                            << "-D while atmosphere is " << _axes.size()
                            << "-D; supply an explicit axis_map or axis labels";
                        throw std::invalid_argument( oss.str() );
                    }
                    std::vector<size_t> id( pdims );
                    for (size_t i = 0; i < pdims; ++i) {
                        id[ i ] = i;
                    }
                    return add_property( key, std::move( prop ),
                                         std::move( id ) );
                }

                Atmosphere& add_property( const std::string& key,
                                          property_ptr_t engine,
                                          std::vector<size_t> axis_map ) {
                    return add_property(
                        key, AtmosphericProperty( std::move( engine ) ),
                        std::move( axis_map ) );
                }

                Atmosphere& add_property( const std::string& key,
                                          property_ptr_t engine ) {
                    return add_property(
                        key, AtmosphericProperty( std::move( engine ) ) );
                }

                Atmosphere& add_property( const std::string& key,
                                          scalar_units_t value ) {
                    return add_property(
                        key, AtmosphericProperty( std::move( value ) ),
                        std::vector<size_t> {} );
                }

                Atmosphere& add_property( const std::string& key, double value,
                                          std::string_view units = "" ) {
                    return add_property(
                        key, units.empty() ? scalar_units_t( value )
                                           : scalar_units_t( value, units ) );
                }

                Atmosphere& add_property( const std::string& key,
                                          const axis_units_t& values_1d ) {
                    if (_axes.size() != 1 || _axes[ 0 ].grid.empty()) {
                        throw std::logic_error(
                            "Atmosphere::add_property(1D values): 1-D "
                            "atmosphere axis must be set first" );
                    }
                    return add_property(
                        key, AtmosphericProperty( _axes[ 0 ].grid, values_1d ) );
                }

                Atmosphere& add_property( const std::string& key,
                                          grid_units_t<1> values_1d ) {
                    if (_axes.size() != 1 || _axes[ 0 ].grid.empty()) {
                        throw std::logic_error(
                            "Atmosphere::add_property(1D grid): 1-D atmosphere "
                            "axis must be set first" );
                    }
                    return add_property(
                        key, AtmosphericProperty( _axes[ 0 ].grid,
                                                  std::move( values_1d ) ) );
                }

                Atmosphere& add_property( const std::string& key,
                                          grid_units_t<2> values_2d ) {
                    if (_axes.size() != 2 || _axes[ 0 ].grid.empty()
                        || _axes[ 1 ].grid.empty()) {
                        throw std::logic_error(
                            "Atmosphere::add_property(2D grid): 2-D atmosphere "
                            "axes must be set first" );
                    }
                    return add_property(
                        key, AtmosphericProperty( _axes[ 0 ].grid,
                                                  _axes[ 1 ].grid,
                                                  std::move( values_2d ) ) );
                }

                Atmosphere& add_property( const std::string& key,
                                          grid_units_t<3> values_3d ) {
                    if (_axes.size() != 3 || _axes[ 0 ].grid.empty()
                        || _axes[ 1 ].grid.empty() || _axes[ 2 ].grid.empty()) {
                        throw std::logic_error(
                            "Atmosphere::add_property(3D grid): 3-D atmosphere "
                            "axes must be set first" );
                    }
                    return add_property(
                        key, AtmosphericProperty( _axes[ 0 ].grid,
                                                  _axes[ 1 ].grid,
                                                  _axes[ 2 ].grid,
                                                  std::move( values_3d ) ) );
                }

                Atmosphere& copy_property( const std::string& old_key,
                                           const std::string& new_key ) {
                    const auto& src       = _entry( old_key );
                    _properties[ new_key ] = PropertyEntry { src.property,
                                                             src.axis_map };
                    return *this;
                }

                Atmosphere& remove_property( const std::string& key ) {
                    auto it = _properties.find( key );
                    if (it == _properties.end()) {
                        throw std::out_of_range(
                            "Atmosphere::remove_property: key '" + key
                            + "' not found" );
                    }
                    _properties.erase( it );
                    return *this;
                }

                bool contains_key( const std::string& key ) const noexcept {
                    return _properties.find( key ) != _properties.end();
                }

                bool contains_scalar( const std::string& key ) const noexcept {
                    auto it = _properties.find( key );
                    return it != _properties.end()
                        && it->second.property.dimensions() == 0;
                }

                bool contains_vector( const std::string& key ) const noexcept {
                    auto it = _properties.find( key );
                    return it != _properties.end()
                        && it->second.property.dimensions() > 0;
                }

                std::vector<std::string> get_keys() const {
                    std::vector<std::string> keys;
                    keys.reserve( _properties.size() );
                    for (const auto& kv : _properties) {
                        keys.push_back( kv.first );
                    }
                    return keys;
                }

                std::vector<std::string> get_scalar_keys() const {
                    std::vector<std::string> keys;
                    for (const auto& kv : _properties) {
                        if (kv.second.property.dimensions() == 0) {
                            keys.push_back( kv.first );
                        }
                    }
                    return keys;
                }

                std::vector<std::string> get_vector_keys() const {
                    std::vector<std::string> keys;
                    for (const auto& kv : _properties) {
                        if (kv.second.property.dimensions() > 0) {
                            keys.push_back( kv.first );
                        }
                    }
                    return keys;
                }

                AtmosphericProperty& property( const std::string& key ) {
                    return _entry( key ).property;
                }

                const AtmosphericProperty& property(
                    const std::string& key ) const {
                    return _entry( key ).property;
                }

                const std::vector<size_t>& property_axes(
                    const std::string& key ) const {
                    return _entry( key ).axis_map;
                }

                size_t property_dimensions( const std::string& key ) const {
                    return _entry( key ).property.dimensions();
                }

                // -------------------------------------------------------------
                // Interpolator, extrapolator, resampling & stratification
                // -------------------------------------------------------------
                Atmosphere& set_interpolator(
                    NCPA::interpolation::interpolator_type_t type ) {
                    const size_t tdim = NCPA::interpolation::dimensions( type );
                    for (auto& kv : _properties) {
                        auto& prop = kv.second.property;
                        if (dynamic_cast<PiecewiseStratifiedProperty *>(
                                prop.engine() )
                            != nullptr) {
                            if (tdim == 1) {
                                prop.set_interpolator( type );
                            }
                        } else if (prop.dimensions() == tdim) {
                            prop.set_interpolator( type );
                        }
                    }
                    return *this;
                }

                Atmosphere& set_interpolator(
                    const std::string& key,
                    NCPA::interpolation::interpolator_type_t type ) {
                    _entry( key ).property.set_interpolator( type );
                    return *this;
                }

                Atmosphere& set_extrapolator(
                    NCPA::interpolation::extrapolator_type type ) {
                    for (auto& kv : _properties) {
                        if (kv.second.property.dimensions() > 0) {
                            kv.second.property.set_extrapolator( type );
                        }
                    }
                    return *this;
                }

                Atmosphere& set_extrapolator(
                    size_t dim, NCPA::interpolation::extrapolator_type type ) {
                    _validate_axis( dim );
                    for (auto& kv : _properties) {
                        const auto& map = kv.second.axis_map;
                        for (size_t k = 0; k < map.size(); ++k) {
                            if (map[ k ] == dim) {
                                kv.second.property.set_extrapolator( k, type );
                            }
                        }
                    }
                    return *this;
                }

                Atmosphere& set_extrapolator(
                    std::string_view label,
                    NCPA::interpolation::extrapolator_type type ) {
                    return set_extrapolator( axis_index( label ), type );
                }

                Atmosphere& set_strict( bool tf ) {
                    for (auto& kv : _properties) {
                        kv.second.property.set_strict( tf );
                    }
                    return *this;
                }

                Atmosphere& resample( size_t dim,
                                      const axis_units_t& new_axis ) {
                    _validate_axis( dim );
                    for (auto& kv : _properties) {
                        const auto& map = kv.second.axis_map;
                        for (size_t k = 0; k < map.size(); ++k) {
                            if (map[ k ] == dim) {
                                kv.second.property.resample( k, new_axis );
                            }
                        }
                    }
                    if (!new_axis.has_units()
                        && _axes[ dim ].grid.has_units()) {
                        _axes[ dim ].grid = axis_units_t(
                            new_axis.get(), _axes[ dim ].grid.get_units(),
                            _axes[ dim ].grid.strict() );
                    } else {
                        _axes[ dim ].grid = new_axis;
                    }
                    return *this;
                }

                Atmosphere& resample( std::string_view label,
                                      const axis_units_t& new_axis ) {
                    return resample( axis_index( label ), new_axis );
                }

                Atmosphere& resample( size_t dim, double new_step ) {
                    _validate_axis( dim );
                    if (new_step <= 0.0) {
                        throw std::invalid_argument(
                            "Atmosphere::resample: step must be positive" );
                    }
                    auto [ lo, hi ] = axis_limits( dim );
                    std::vector<double> pts;
                    for (double v = lo; v <= hi + 1e-12 * new_step;
                         v += new_step) {
                        pts.push_back( std::min( v, hi ) );
                    }
                    if (pts.empty() || std::abs( pts.back() - hi ) > 1e-12) {
                        pts.push_back( hi );
                    }
                    axis_units_t new_ax( std::move( pts ),
                                         get_axis_units( dim ) );
                    return resample( dim, new_ax );
                }

                Atmosphere& resample( std::string_view label,
                                      double new_step ) {
                    return resample( axis_index( label ), new_step );
                }

                bool is_stratified() const {
                    if (_axes.size() <= 1) {
                        return true;
                    }
                    const size_t last = _axes.size() - 1;
                    for (const auto& kv : _properties) {
                        for (size_t ax : kv.second.axis_map) {
                            if (ax != last) {
                                return false;
                            }
                        }
                    }
                    return true;
                }

                bool same( const double *coords1, const double *coords2,
                           size_t ncoords ) const {
                    if (ncoords != _axes.size()) {
                        throw std::invalid_argument(
                            "Atmosphere::same: coordinate count mismatch" );
                    }
                    for (const auto& kv : _properties) {
                        const auto& map = kv.second.axis_map;
                        double local1[ 3 ], local2[ 3 ];
                        for (size_t k = 0; k < map.size(); ++k) {
                            local1[ k ] = coords1[ map[ k ] ];
                            local2[ k ] = coords2[ map[ k ] ];
                        }
                        if (!kv.second.property.same( local1, local2,
                                                      map.size() )) {
                            return false;
                        }
                    }
                    return true;
                }

                bool same( double x0_a, double x0_b ) const {
                    if (_axes.size() == 1) {
                        return same( &x0_a, &x0_b, 1 );
                    }
                    // Convenience for 2-D stratified / piecewise-stratified
                    // checking along axis 0 (e.g. range)
                    if (_axes.size() == 2) {
                        double c1[ 2 ] = { x0_a, 0.0 };
                        double c2[ 2 ] = { x0_b, 0.0 };
                        return same( c1, c2, 2 );
                    }
                    throw std::invalid_argument(
                        "Atmosphere::same(r1, r2): requires 1-D or 2-D "
                        "atmosphere" );
                }

                bool same( const scalar_units_t& r1,
                           const scalar_units_t& r2 ) const {
                    return same( _to_axis_units( r1, 0 ),
                                 _to_axis_units( r2, 0 ) );
                }

                // -------------------------------------------------------------
                // Primary Interpolator-style evaluation API (eval_f/df/ddf)
                // -------------------------------------------------------------
                double eval_f( const std::string& key, const double *coords,
                               size_t ncoords ) const {
                    const auto& entry = _entry( key );
                    const auto& map   = entry.axis_map;
                    if (ncoords == _axes.size()) {
                        double local[ 3 ];
                        for (size_t k = 0; k < map.size(); ++k) {
                            local[ k ] = coords[ map[ k ] ];
                        }
                        return entry.property.eval_f( local, map.size() );
                    }
                    if (ncoords == map.size()) {
                        return entry.property.eval_f( coords, ncoords );
                    }
                    std::ostringstream oss;
                    oss << "Atmosphere::eval_f('" << key << "'): expected "
                        << _axes.size() << " (atmosphere) or " << map.size()
                        << " (property) coordinate(s), got " << ncoords;
                    throw std::invalid_argument( oss.str() );
                }

                double eval_f( const std::string& key,
                               const std::vector<double>& coords ) const {
                    return eval_f( key, coords.data(), coords.size() );
                }

                double eval_f( const std::string& key ) const {
                    return eval_f( key, nullptr, 0 );
                }

                double eval_f( const std::string& key, double x0 ) const {
                    return eval_f( key, &x0, 1 );
                }

                double eval_f( const std::string& key,
                               const scalar_units_t& x0 ) const {
                    const auto& entry = _entry( key );
                    double c0         = ( _axes.size() == 1 )
                                          ? _to_axis_units( x0, 0 )
                                          : _to_prop_axis_units( entry, x0, 0 );
                    return eval_f( key, &c0, 1 );
                }

                double eval_f( const std::string& key, double x0,
                               double x1 ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_f( key, c, 2 );
                }

                double eval_f( const std::string& key,
                               const scalar_units_t& x0,
                               const scalar_units_t& x1 ) const {
                    const auto& entry = _entry( key );
                    const bool full   = ( _axes.size() == 2 );
                    const double c[ 2 ]
                        = { full ? _to_axis_units( x0, 0 )
                                 : _to_prop_axis_units( entry, x0, 0 ),
                            full ? _to_axis_units( x1, 1 )
                                 : _to_prop_axis_units( entry, x1, 1 ) };
                    return eval_f( key, c, 2 );
                }

                double eval_f( const std::string& key, double x0, double x1,
                               double x2 ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_f( key, c, 3 );
                }

                double eval_f( const std::string& key,
                               const scalar_units_t& x0,
                               const scalar_units_t& x1,
                               const scalar_units_t& x2 ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_f( key, c, 3 );
                }

                // First derivatives
                double eval_df( const std::string& key, const double *coords,
                                size_t ncoords, size_t wrt ) const {
                    const auto& entry = _entry( key );
                    const auto& map   = entry.axis_map;
                    if (ncoords == _axes.size()) {
                        _validate_axis( wrt );
                        size_t local_wrt = map.size();
                        double local[ 3 ];
                        for (size_t k = 0; k < map.size(); ++k) {
                            local[ k ] = coords[ map[ k ] ];
                            if (map[ k ] == wrt) {
                                local_wrt = k;
                            }
                        }
                        if (local_wrt == map.size()) {
                            return 0.0;  // Property does not vary along axis wrt
                        }
                        return entry.property.eval_df( local, map.size(),
                                                       local_wrt );
                    }
                    if (ncoords == map.size()) {
                        return entry.property.eval_df( coords, ncoords, wrt );
                    }
                    std::ostringstream oss;
                    oss << "Atmosphere::eval_df('" << key << "'): expected "
                        << _axes.size() << " (atmosphere) or " << map.size()
                        << " (property) coordinate(s), got " << ncoords;
                    throw std::invalid_argument( oss.str() );
                }

                double eval_df( const std::string& key,
                                const std::vector<double>& coords,
                                size_t wrt ) const {
                    return eval_df( key, coords.data(), coords.size(), wrt );
                }

                double eval_df( const std::string& key,
                                const std::vector<double>& coords,
                                std::string_view wrt ) const {
                    return eval_df( key, coords, axis_index( wrt ) );
                }

                double eval_df( const std::string& key, double x0,
                                size_t wrt = 0 ) const {
                    return eval_df( key, &x0, 1, wrt );
                }

                double eval_df( const std::string& key, double x0,
                                std::string_view wrt ) const {
                    return eval_df( key, &x0, 1, axis_index( wrt ) );
                }

                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                size_t wrt = 0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_df( key, &c0, 1, wrt );
                }

                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                std::string_view wrt ) const {
                    return eval_df( key, x0, axis_index( wrt ) );
                }

                double eval_df( const std::string& key, double x0, double x1,
                                size_t wrt ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_df( key, c, 2, wrt );
                }

                double eval_df( const std::string& key, double x0, double x1,
                                std::string_view wrt ) const {
                    return eval_df( key, x0, x1, axis_index( wrt ) );
                }

                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                const scalar_units_t& x1, size_t wrt ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_df( key, c, 2, wrt );
                }

                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                const scalar_units_t& x1,
                                std::string_view wrt ) const {
                    return eval_df( key, x0, x1, axis_index( wrt ) );
                }

                double eval_df( const std::string& key, double x0, double x1,
                                double x2, size_t wrt ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_df( key, c, 3, wrt );
                }

                double eval_df( const std::string& key, double x0, double x1,
                                double x2, std::string_view wrt ) const {
                    return eval_df( key, x0, x1, x2, axis_index( wrt ) );
                }

                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                const scalar_units_t& x1,
                                const scalar_units_t& x2, size_t wrt ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_df( key, c, 3, wrt );
                }

                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                const scalar_units_t& x1,
                                const scalar_units_t& x2,
                                std::string_view wrt ) const {
                    return eval_df( key, x0, x1, x2, axis_index( wrt ) );
                }

                // Second derivatives
                double eval_ddf( const std::string& key, const double *coords,
                                 size_t ncoords, size_t wrt1,
                                 size_t wrt2 ) const {
                    const auto& entry = _entry( key );
                    const auto& map   = entry.axis_map;
                    if (ncoords == _axes.size()) {
                        _validate_axis( wrt1 );
                        _validate_axis( wrt2 );
                        size_t lw1 = map.size();
                        size_t lw2 = map.size();
                        double local[ 3 ];
                        for (size_t k = 0; k < map.size(); ++k) {
                            local[ k ] = coords[ map[ k ] ];
                            if (map[ k ] == wrt1) {
                                lw1 = k;
                            }
                            if (map[ k ] == wrt2) {
                                lw2 = k;
                            }
                        }
                        if (lw1 == map.size() || lw2 == map.size()) {
                            return 0.0;
                        }
                        return entry.property.eval_ddf( local, map.size(), lw1,
                                                        lw2 );
                    }
                    if (ncoords == map.size()) {
                        return entry.property.eval_ddf( coords, ncoords, wrt1,
                                                        wrt2 );
                    }
                    std::ostringstream oss;
                    oss << "Atmosphere::eval_ddf('" << key << "'): expected "
                        << _axes.size() << " (atmosphere) or " << map.size()
                        << " (property) coordinate(s), got " << ncoords;
                    throw std::invalid_argument( oss.str() );
                }

                double eval_ddf( const std::string& key,
                                 const std::vector<double>& coords, size_t wrt1,
                                 size_t wrt2 ) const {
                    return eval_ddf( key, coords.data(), coords.size(), wrt1,
                                     wrt2 );
                }

                double eval_ddf( const std::string& key,
                                 const std::vector<double>& coords,
                                 std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, coords, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                double eval_ddf( const std::string& key, double x0,
                                 size_t wrt1 = 0, size_t wrt2 = 0 ) const {
                    return eval_ddf( key, &x0, 1, wrt1, wrt2 );
                }

                double eval_ddf( const std::string& key,
                                 const scalar_units_t& x0, size_t wrt1 = 0,
                                 size_t wrt2 = 0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_ddf( key, &c0, 1, wrt1, wrt2 );
                }

                double eval_ddf( const std::string& key, double x0, double x1,
                                 size_t wrt1, size_t wrt2 ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_ddf( key, c, 2, wrt1, wrt2 );
                }

                double eval_ddf( const std::string& key, double x0, double x1,
                                 std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, x0, x1, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                double eval_ddf( const std::string& key,
                                 const scalar_units_t& x0,
                                 const scalar_units_t& x1, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_ddf( key, c, 2, wrt1, wrt2 );
                }

                double eval_ddf( const std::string& key,
                                 const scalar_units_t& x0,
                                 const scalar_units_t& x1,
                                 std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, x0, x1, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                double eval_ddf( const std::string& key, double x0, double x1,
                                 double x2, size_t wrt1, size_t wrt2 ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_ddf( key, c, 3, wrt1, wrt2 );
                }

                double eval_ddf( const std::string& key, double x0, double x1,
                                 double x2, std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, x0, x1, x2, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                double eval_ddf( const std::string& key,
                                 const scalar_units_t& x0,
                                 const scalar_units_t& x1,
                                 const scalar_units_t& x2, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_ddf( key, c, 3, wrt1, wrt2 );
                }

                double eval_ddf( const std::string& key,
                                 const scalar_units_t& x0,
                                 const scalar_units_t& x1,
                                 const scalar_units_t& x2,
                                 std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, x0, x1, x2, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                // -------------------------------------------------------------
                // Atmosphere3D-style aliases forwarding to eval_f/df/ddf
                // -------------------------------------------------------------
                template<typename... Args>
                double get( Args&&... args ) const {
                    return eval_f( std::forward<Args>( args )... );
                }

                template<typename... Args>
                double get_first_derivative( Args&&... args ) const {
                    return eval_df( std::forward<Args>( args )... );
                }

                template<typename... Args>
                double get_second_derivative( Args&&... args ) const {
                    return eval_ddf( std::forward<Args>( args )... );
                }

                // -------------------------------------------------------------
                // Diagnostics / Printing
                // -------------------------------------------------------------
                void print( std::ostream& os ) const {
                    os << "Atmosphere (" << _axes.size() << "D):\n";
                    for (size_t d = 0; d < _axes.size(); ++d) {
                        os << "  Axis " << d;
                        if (!_axes[ d ].label.empty()) {
                            os << " (" << _axes[ d ].label << ")";
                        }
                        auto u = get_axis_units( d );
                        if (u != nullptr) {
                            os << " [" << u->to_string() << "]";
                        }
                        size_t n = size( d );
                        if (n > 0) {
                            auto [ lo, hi ] = axis_limits( d );
                            os << ": " << n << " points (" << lo << " .. " << hi
                               << ")";
                        }
                        os << "\n";
                    }
                    auto keys = get_keys();
                    std::sort( keys.begin(), keys.end() );
                    os << "  Properties (" << keys.size() << "):\n";
                    for (const auto& k : keys) {
                        const auto& e = _properties.at( k );
                        os << "    " << k << " (" << e.property.dimensions()
                           << "D";
                        if (auto u = e.property.get_units(); u != nullptr) {
                            os << ", " << u->to_string();
                        }
                        if (!e.axis_map.empty()) {
                            os << ", axes=[";
                            for (size_t i = 0; i < e.axis_map.size(); ++i) {
                                if (i > 0) {
                                    os << ",";
                                }
                                size_t ax = e.axis_map[ i ];
                                if (!_axes[ ax ].label.empty()) {
                                    os << _axes[ ax ].label;
                                } else {
                                    os << ax;
                                }
                            }
                            os << "]";
                        }
                        os << ")\n";
                    }
                }

                friend std::ostream& operator<<( std::ostream& os,
                                                 const Atmosphere& atm ) {
                    atm.print( os );
                    return os;
                }

            private:
                void _validate_axis( size_t dim ) const {
                    if (dim >= _axes.size()) {
                        std::ostringstream oss;
                        oss << "Atmosphere: axis index " << dim
                            << " out of range for " << _axes.size()
                            << "-D atmosphere";
                        throw std::out_of_range( oss.str() );
                    }
                }

                void _validate_unique_labels() const {
                    for (size_t i = 0; i < _axes.size(); ++i) {
                        if (_axes[ i ].label.empty()) {
                            continue;
                        }
                        for (size_t j = i + 1; j < _axes.size(); ++j) {
                            if (_axes[ i ].label == _axes[ j ].label) {
                                throw std::invalid_argument(
                                    "Atmosphere: duplicate axis label '"
                                    + _axes[ i ].label + "'" );
                            }
                        }
                    }
                }

                PropertyEntry& _entry( const std::string& key ) {
                    auto it = _properties.find( key );
                    if (it == _properties.end()) {
                        throw std::out_of_range( "Atmosphere: key '" + key
                                                 + "' not found" );
                    }
                    return it->second;
                }

                const PropertyEntry& _entry( const std::string& key ) const {
                    auto it = _properties.find( key );
                    if (it == _properties.end()) {
                        throw std::out_of_range( "Atmosphere: key '" + key
                                                 + "' not found" );
                    }
                    return it->second;
                }

                double _to_axis_units( const scalar_units_t& v,
                                       size_t dim ) const {
                    auto u = get_axis_units( dim );
                    return ( u != nullptr && v.has_units() ) ? v.get_as( u )
                                                             : v.get();
                }

                double _to_prop_axis_units( const PropertyEntry& entry,
                                            const scalar_units_t& v,
                                            size_t prop_dim ) const {
                    auto u = entry.property.get_axis_units( prop_dim );
                    return ( u != nullptr && v.has_units() ) ? v.get_as( u )
                                                             : v.get();
                }

                std::vector<AxisInfo> _axes;
                std::unordered_map<std::string, PropertyEntry> _properties;
        };

    }  // namespace atmos
}  // namespace NCPA

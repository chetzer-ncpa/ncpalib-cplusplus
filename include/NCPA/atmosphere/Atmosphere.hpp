/**
 * @file NCPA/atmosphere/Atmosphere.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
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
 * - A full \f$D\f$-D field uses the identity mapping `{0, ..., D-1}` by default.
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

        /**
         * @brief Unified, dimension-agnostic (1-D, 2-D, or 3-D) atmospheric
         *        model storing named scalar and multi-dimensional properties
         *        mapped onto coordinate axes.
         *
         * Supports addressing axes by numeric index or string label, automatic
         * unit harmonization across axes and properties, stratified and
         * piecewise-stratified subsets of axes, resampling, interpolation
         * configuration, and `eval_f`/`eval_df`/`eval_ddf` evaluation.
         */
        class Atmosphere {
            public:
                /**
                 * @brief Metadata and optional coordinate grid for a single
                 *        atmosphere axis.
                 */
                struct AxisInfo {
                        std::string label;  ///< Optional human-readable axis label (e.g., `"Z"`, `"R"`).
                        axis_units_t grid;  ///< Coordinate vector and physical units for this axis.
                };

                /**
                 * @brief Stored property together with its mapping from local
                 *        property axes to atmosphere axes.
                 */
                struct PropertyEntry {
                        AtmosphericProperty property;  ///< Underlying polymorphic atmospheric property.
                        std::vector<size_t> axis_map;  ///< Atmosphere axis index for each local property axis.
                };

                /// @brief Default constructor creating an empty 0-D atmosphere.
                Atmosphere() = default;

                /**
                 * @brief Constructs an atmosphere with @p ndims unlabeled axes.
                 * @param ndims Number of coordinate axes.
                 */
                explicit Atmosphere( size_t ndims ) : _axes( ndims ) {}

                /**
                 * @brief Constructs an atmosphere with named coordinate axes.
                 * @param axis_labels Unique string labels for each axis.
                 * @throws std::invalid_argument If duplicate non-empty labels exist.
                 */
                explicit Atmosphere( std::vector<std::string> axis_labels ) {
                    _axes.reserve( axis_labels.size() );
                    for (auto& lbl : axis_labels) {
                        AxisInfo info;
                        info.label = std::move( lbl );
                        _axes.push_back( std::move( info ) );
                    }
                    _validate_unique_labels();
                }

                /**
                 * @brief Constructs an atmosphere from coordinate axis vectors
                 *        and optional labels.
                 * @param axes Coordinate vectors with units for each axis.
                 * @param axis_labels Optional unique labels matching `axes.size()`.
                 * @throws std::invalid_argument If @p axis_labels is non-empty
                 *         with mismatched size or contains duplicates.
                 */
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

                /// @brief Defaulted copy constructor (deep-copies all properties).
                Atmosphere( const Atmosphere& )                = default;
                /// @brief Defaulted move constructor.
                Atmosphere( Atmosphere&& ) noexcept            = default;
                /// @brief Defaulted copy assignment operator.
                Atmosphere& operator=( const Atmosphere& )     = default;
                /// @brief Defaulted move assignment operator.
                Atmosphere& operator=( Atmosphere&& ) noexcept = default;
                /// @brief Defaulted destructor.
                ~Atmosphere()                                  = default;

                /**
                 * @brief Swaps two `Atmosphere` instances without throwing.
                 * @param a First atmosphere.
                 * @param b Second atmosphere.
                 */
                friend void swap( Atmosphere& a, Atmosphere& b ) noexcept {
                    using std::swap;
                    swap( a._axes, b._axes );
                    swap( a._properties, b._properties );
                }

                /**
                 * @brief Checks whether the atmosphere has any axes or properties.
                 * @return `true` if non-empty, `false` otherwise.
                 */
                explicit operator bool() const noexcept {
                    return !_axes.empty() || !_properties.empty();
                }

                // -------------------------------------------------------------
                // Coordinate axes & metadata
                // -------------------------------------------------------------
                /**
                 * @brief Returns the number of coordinate axes.
                 * @return Dimensionality of the atmosphere.
                 */
                size_t dimensions() const noexcept { return _axes.size(); }

                /**
                 * @brief Resolves a string axis label to its zero-based axis index.
                 * @param label Axis label to look up.
                 * @return Zero-based axis index.
                 * @throws std::out_of_range If no axis has @p label.
                 */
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

                /**
                 * @brief Checks whether an axis with label @p label exists.
                 * @param label Axis label to check.
                 * @return `true` if found, `false` otherwise.
                 */
                bool has_axis( std::string_view label ) const noexcept {
                    for (const auto& ax : _axes) {
                        if (!ax.label.empty() && ax.label == label) {
                            return true;
                        }
                    }
                    return false;
                }

                /**
                 * @brief Returns the string label of axis @p dim.
                 * @param dim Zero-based axis index.
                 * @return Const reference to the axis label (may be empty).
                 * @throws std::out_of_range If @p dim is out of range.
                 */
                const std::string& axis_label( size_t dim ) const {
                    _validate_axis( dim );
                    return _axes[ dim ].label;
                }

                /**
                 * @brief Assigns a unique label to axis @p dim.
                 * @param dim Zero-based axis index.
                 * @param label New axis label.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p dim is out of range.
                 * @throws std::invalid_argument If @p label duplicates another axis.
                 */
                Atmosphere& set_axis_label( size_t dim, std::string label ) {
                    _validate_axis( dim );
                    _axes[ dim ].label = std::move( label );
                    _validate_unique_labels();
                    return *this;
                }

                /**
                 * @brief Sets the coordinate grid for axis @p dim (expanding
                 *        axis storage if `dim >= dimensions()`).
                 * @param dim Zero-based axis index.
                 * @param ax Coordinate vector with units.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& set_axis( size_t dim, axis_units_t ax ) {
                    if (dim >= _axes.size()) {
                        _axes.resize( dim + 1 );
                    }
                    _axes[ dim ].grid = std::move( ax );
                    return *this;
                }

                /**
                 * @brief Sets the coordinate grid for the axis named @p label.
                 * @param label Axis label.
                 * @param ax Coordinate vector with units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p label is not found.
                 */
                Atmosphere& set_axis( std::string_view label,
                                      axis_units_t ax ) {
                    return set_axis( axis_index( label ), std::move( ax ) );
                }

                /**
                 * @brief Sets (retags without scaling) the units of axis @p dim.
                 * @param dim Zero-based axis index.
                 * @param u Pointer to the `Unit` to assign.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
                Atmosphere& set_axis_units( size_t dim,
                                            const NCPA::units::Unit *u ) {
                    _validate_axis( dim );
                    _axes[ dim ].grid.set_units( u );
                    return *this;
                }

                /**
                 * @brief Sets (retags without scaling) the units of axis @p dim.
                 * @param dim Zero-based axis index.
                 * @param u Reference to the `Unit` to assign.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
                Atmosphere& set_axis_units( size_t dim,
                                            const NCPA::units::Unit& u ) {
                    return set_axis_units( dim, &u );
                }

                /**
                 * @brief Sets (retags without scaling) the units of axis @p dim
                 *        from a unit string.
                 * @param dim Zero-based axis index.
                 * @param u Unit string specification (e.g., `"km"`).
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
                Atmosphere& set_axis_units( size_t dim, std::string_view u ) {
                    return set_axis_units(
                        dim, NCPA::units::Units::from_string( u ) );
                }

                /**
                 * @brief Returns the physical units of axis @p dim (falling
                 *        back to mapped properties if the axis grid has no units).
                 * @param dim Zero-based axis index.
                 * @return Pointer to axis `Unit`, or `nullptr` if unitless.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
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

                /**
                 * @brief Returns the physical units of the axis named @p label.
                 * @param label Axis label.
                 * @return Pointer to axis `Unit`, or `nullptr` if unitless.
                 * @throws std::out_of_range If @p label is not found.
                 */
                units_ptr_t get_axis_units( std::string_view label ) const {
                    return get_axis_units( axis_index( label ) );
                }

                /**
                 * @brief Returns a copy of the coordinate vector and units for
                 *        axis @p dim.
                 * @param dim Zero-based axis index.
                 * @return Axis coordinates with units.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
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

                /**
                 * @brief Returns a copy of the coordinate vector and units for
                 *        the axis named @p label.
                 * @param label Axis label.
                 * @return Axis coordinates with units.
                 * @throws std::out_of_range If @p label is not found.
                 */
                axis_units_t get_axis_vector( std::string_view label ) const {
                    return get_axis_vector( axis_index( label ) );
                }

                /**
                 * @brief Returns the number of grid points along axis @p dim.
                 * @param dim Zero-based axis index (defaults to `0`).
                 * @return Axis length, or `0` if no grid is defined.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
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

                /**
                 * @brief Returns the number of grid points along the axis named
                 *        @p label.
                 * @param label Axis label.
                 * @return Axis length.
                 * @throws std::out_of_range If @p label is not found.
                 */
                size_t size( std::string_view label ) const {
                    return size( axis_index( label ) );
                }

                /**
                 * @brief Returns the `[min, max]` coordinate bounds of axis
                 *        @p dim.
                 * @param dim Zero-based axis index (defaults to `0`).
                 * @return Pair of `{min, max}` axis limits.
                 * @throws std::out_of_range If @p dim is out of range.
                 * @throws std::logic_error If no grid or property defines axis @p dim.
                 */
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

                /**
                 * @brief Returns the `[min, max]` coordinate bounds of the axis
                 *        named @p label.
                 * @param label Axis label.
                 * @return Pair of `{min, max}` axis limits.
                 * @throws std::out_of_range If @p label is not found.
                 */
                std::pair<double, double> axis_limits(
                    std::string_view label ) const {
                    return axis_limits( axis_index( label ) );
                }

                /**
                 * @brief Returns the minimum coordinate value along axis @p dim.
                 * @param dim Zero-based axis index (defaults to `0`).
                 * @return Lower coordinate bound.
                 */
                double get_minimum_axis( size_t dim = 0 ) const {
                    return axis_limits( dim ).first;
                }

                /**
                 * @brief Returns the minimum coordinate value along the axis
                 *        named @p label.
                 * @param label Axis label.
                 * @return Lower coordinate bound.
                 */
                double get_minimum_axis( std::string_view label ) const {
                    return axis_limits( label ).first;
                }

                /**
                 * @brief Returns the maximum coordinate value along axis @p dim.
                 * @param dim Zero-based axis index (defaults to `0`).
                 * @return Upper coordinate bound.
                 */
                double get_maximum_axis( size_t dim = 0 ) const {
                    return axis_limits( dim ).second;
                }

                /**
                 * @brief Returns the maximum coordinate value along the axis
                 *        named @p label.
                 * @param label Axis label.
                 * @return Upper coordinate bound.
                 */
                double get_maximum_axis( std::string_view label ) const {
                    return axis_limits( label ).second;
                }

                // -------------------------------------------------------------
                // Unit conversion (axes and properties)
                // -------------------------------------------------------------
                /**
                 * @brief Converts axis @p dim and all properties mapped onto it
                 *        in-place to @p new_units.
                 * @param dim Zero-based axis index.
                 * @param new_units Target axis units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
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

                /**
                 * @brief Converts axis @p dim in-place using a unit pointer.
                 * @param dim Zero-based axis index.
                 * @param new_units Non-null pointer to target axis units.
                 * @return Reference to `*this` for method chaining.
                 * @throws NCPA::units::UnitsNotSet If @p new_units is null.
                 */
                Atmosphere& convert_axis_units(
                    size_t dim, const NCPA::units::Unit *new_units ) {
                    if (new_units == nullptr) {
                        throw NCPA::units::UnitsNotSet(
                            "Atmosphere::convert_axis_units: null unit "
                            "pointer" );
                    }
                    return convert_axis_units( dim, *new_units );
                }

                /**
                 * @brief Converts axis @p dim in-place using a unit string.
                 * @param dim Zero-based axis index.
                 * @param new_units Target unit string (e.g., `"m"`, `"km"`).
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& convert_axis_units( size_t dim,
                                                std::string_view new_units ) {
                    return convert_axis_units(
                        dim, *NCPA::units::Units::from_string( new_units ) );
                }

                /**
                 * @brief Converts the axis named @p label in-place to @p new_units.
                 * @param label Axis label.
                 * @param new_units Target axis units.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& convert_axis_units(
                    std::string_view label,
                    const NCPA::units::Unit& new_units ) {
                    return convert_axis_units( axis_index( label ), new_units );
                }

                /**
                 * @brief Converts the axis named @p label in-place using a unit
                 *        pointer.
                 * @param label Axis label.
                 * @param new_units Non-null pointer to target axis units.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& convert_axis_units(
                    std::string_view label,
                    const NCPA::units::Unit *new_units ) {
                    return convert_axis_units( axis_index( label ), new_units );
                }

                /**
                 * @brief Converts the axis named @p label in-place using a unit
                 *        string.
                 * @param label Axis label.
                 * @param new_units Target unit string.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& convert_axis_units( std::string_view label,
                                                std::string_view new_units ) {
                    return convert_axis_units( axis_index( label ), new_units );
                }

                /**
                 * @brief Converts the values of property @p key in-place to
                 *        @p new_units.
                 * @param key Property key name.
                 * @param new_units Target value units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p key is not found.
                 */
                Atmosphere& convert_units(
                    const std::string& key,
                    const NCPA::units::Unit& new_units ) {
                    _entry( key ).property.convert_units( new_units );
                    return *this;
                }

                /**
                 * @brief Converts the values of property @p key in-place using
                 *        a unit pointer.
                 * @param key Property key name.
                 * @param new_units Non-null pointer to target value units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p key is not found.
                 */
                Atmosphere& convert_units(
                    const std::string& key,
                    const NCPA::units::Unit *new_units ) {
                    _entry( key ).property.convert_units( new_units );
                    return *this;
                }

                /**
                 * @brief Converts the values of property @p key in-place using
                 *        a unit string.
                 * @param key Property key name.
                 * @param new_units Target unit string (e.g., `"degC"`, `"Pa"`).
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p key is not found.
                 */
                Atmosphere& convert_units( const std::string& key,
                                           std::string_view new_units ) {
                    _entry( key ).property.convert_units( new_units );
                    return *this;
                }

                /**
                 * @brief Returns the physical units of property @p key.
                 * @param key Property key name.
                 * @return Pointer to value `Unit`, or `nullptr` if unitless.
                 * @throws std::out_of_range If @p key is not found.
                 */
                units_ptr_t get_units( const std::string& key ) const {
                    return _entry( key ).property.get_units();
                }

                // -------------------------------------------------------------
                // Property management (add, copy, remove, inspect)
                // -------------------------------------------------------------
                /**
                 * @brief Adds or replaces a property with an explicit axis
                 *        mapping, harmonizing axis units with the atmosphere.
                 * @param key Property key name.
                 * @param prop Valid `AtmosphericProperty` to store.
                 * @param axis_map Atmosphere axis index corresponding to each
                 *        local axis of @p prop (empty for 0-D scalars).
                 * @return Reference to `*this` for method chaining.
                 * @throws std::invalid_argument If @p prop is null, @p axis_map
                 *         size does not match `prop.dimensions()`, or
                 *         @p axis_map contains duplicates.
                 * @throws std::out_of_range If any index in @p axis_map is
                 *         out of range.
                 */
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

                /**
                 * @brief Adds or replaces a property with an initializer-list
                 *        axis index mapping.
                 * @param key Property key name.
                 * @param prop Valid `AtmosphericProperty`.
                 * @param axis_map Brace-enclosed list of atmosphere axis indices.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& add_property(
                    const std::string& key, AtmosphericProperty prop,
                    std::initializer_list<size_t> axis_map ) {
                    return add_property( key, std::move( prop ),
                                         std::vector<size_t>( axis_map ) );
                }

                /**
                 * @brief Adds or replaces a property mapped by an
                 *        initializer-list of axis labels.
                 * @param key Property key name.
                 * @param prop Valid `AtmosphericProperty`.
                 * @param axis_labels Brace-enclosed list of axis labels.
                 * @return Reference to `*this` for method chaining.
                 */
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

                /**
                 * @brief Adds or replaces a property mapped by a vector of axis
                 *        labels.
                 * @param key Property key name.
                 * @param prop Valid `AtmosphericProperty`.
                 * @param axis_labels Vector of axis labels.
                 * @return Reference to `*this` for method chaining.
                 */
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

                /**
                 * @brief Adds or replaces a property using the default mapping
                 *        (empty `{}` for 0-D scalars, identity `{0, ..., D-1}`
                 *        for full-dimensional properties).
                 * @param key Property key name.
                 * @param prop Valid `AtmosphericProperty`.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::invalid_argument If @p prop is null or its
                 *         dimensionality is non-zero and differs from `dimensions()`.
                 */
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

                /**
                 * @brief Adds or replaces a property directly from an owning
                 *        `AtmosphericPropertyBase` engine pointer with an
                 *        explicit axis mapping.
                 * @param key Property key name.
                 * @param engine Owning pointer to a property engine.
                 * @param axis_map Atmosphere axis index mapping.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& add_property( const std::string& key,
                                          property_ptr_t engine,
                                          std::vector<size_t> axis_map ) {
                    return add_property(
                        key, AtmosphericProperty( std::move( engine ) ),
                        std::move( axis_map ) );
                }

                /**
                 * @brief Adds or replaces a property directly from an owning
                 *        `AtmosphericPropertyBase` engine pointer using the
                 *        default axis mapping.
                 * @param key Property key name.
                 * @param engine Owning pointer to a property engine.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& add_property( const std::string& key,
                                          property_ptr_t engine ) {
                    return add_property(
                        key, AtmosphericProperty( std::move( engine ) ) );
                }

                /**
                 * @brief Adds or replaces a 0-D scalar property from a
                 *        `scalar_units_t`.
                 * @param key Property key name.
                 * @param value Scalar value with units.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& add_property( const std::string& key,
                                          scalar_units_t value ) {
                    return add_property(
                        key, AtmosphericProperty( std::move( value ) ),
                        std::vector<size_t> {} );
                }

                /**
                 * @brief Adds or replaces a 0-D scalar property from a raw
                 *        value and optional unit string.
                 * @param key Property key name.
                 * @param value Numeric scalar value.
                 * @param units Optional unit string (unitless if empty).
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& add_property( const std::string& key, double value,
                                          std::string_view units = "" ) {
                    return add_property(
                        key, units.empty() ? scalar_units_t( value )
                                           : scalar_units_t( value, units ) );
                }

                /**
                 * @brief Convenience method adding a 1-D property using axis 0
                 *        of a 1-D atmosphere.
                 * @param key Property key name.
                 * @param values_1d 1-D values vector with units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the atmosphere is not 1-D or axis
                 *         0 has not been set.
                 */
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

                /**
                 * @brief Convenience method adding a 1-D gridded property using
                 *        axis 0 of a 1-D atmosphere.
                 * @param key Property key name.
                 * @param values_1d 1-D `SmartArray` values with units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the atmosphere is not 1-D or axis
                 *         0 has not been set.
                 */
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

                /**
                 * @brief Convenience method adding a 2-D gridded property using
                 *        the axes of a 2-D atmosphere.
                 * @param key Property key name.
                 * @param values_2d 2-D `SmartArray` values with units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the atmosphere is not 2-D or axes
                 *         have not been set.
                 */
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

                /**
                 * @brief Convenience method adding a 3-D gridded property using
                 *        the axes of a 3-D atmosphere.
                 * @param key Property key name.
                 * @param values_3d 3-D `SmartArray` values with units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the atmosphere is not 3-D or axes
                 *         have not been set.
                 */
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

                /**
                 * @brief Deep-copies an existing property under a new key name.
                 * @param old_key Existing property key.
                 * @param new_key Destination property key.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p old_key is not found.
                 */
                Atmosphere& copy_property( const std::string& old_key,
                                           const std::string& new_key ) {
                    const auto& src       = _entry( old_key );
                    _properties[ new_key ] = PropertyEntry { src.property,
                                                             src.axis_map };
                    return *this;
                }

                /**
                 * @brief Removes the property stored under @p key.
                 * @param key Property key name to remove.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p key is not found.
                 */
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

                /**
                 * @brief Checks whether any property with key @p key exists.
                 * @param key Property key name.
                 * @return `true` if present, `false` otherwise.
                 */
                bool contains_key( const std::string& key ) const noexcept {
                    return _properties.find( key ) != _properties.end();
                }

                /**
                 * @brief Checks whether a 0-D scalar property with key @p key
                 *        exists.
                 * @param key Property key name.
                 * @return `true` if present and 0-D, `false` otherwise.
                 */
                bool contains_scalar( const std::string& key ) const noexcept {
                    auto it = _properties.find( key );
                    return it != _properties.end()
                        && it->second.property.dimensions() == 0;
                }

                /**
                 * @brief Checks whether a spatially varying (> 0-D) property
                 *        with key @p key exists.
                 * @param key Property key name.
                 * @return `true` if present and `dimensions() > 0`, `false` otherwise.
                 */
                bool contains_vector( const std::string& key ) const noexcept {
                    auto it = _properties.find( key );
                    return it != _properties.end()
                        && it->second.property.dimensions() > 0;
                }

                /**
                 * @brief Returns all stored property keys.
                 * @return Vector of all property key names.
                 */
                std::vector<std::string> get_keys() const {
                    std::vector<std::string> keys;
                    keys.reserve( _properties.size() );
                    for (const auto& kv : _properties) {
                        keys.push_back( kv.first );
                    }
                    return keys;
                }

                /**
                 * @brief Returns the keys of all 0-D scalar properties.
                 * @return Vector of scalar property key names.
                 */
                std::vector<std::string> get_scalar_keys() const {
                    std::vector<std::string> keys;
                    for (const auto& kv : _properties) {
                        if (kv.second.property.dimensions() == 0) {
                            keys.push_back( kv.first );
                        }
                    }
                    return keys;
                }

                /**
                 * @brief Returns the keys of all spatially varying (> 0-D)
                 *        properties.
                 * @return Vector of non-scalar property key names.
                 */
                std::vector<std::string> get_vector_keys() const {
                    std::vector<std::string> keys;
                    for (const auto& kv : _properties) {
                        if (kv.second.property.dimensions() > 0) {
                            keys.push_back( kv.first );
                        }
                    }
                    return keys;
                }

                /**
                 * @brief Returns a mutable reference to the `AtmosphericProperty`
                 *        stored under @p key.
                 * @param key Property key name.
                 * @return Mutable reference to the property.
                 * @throws std::out_of_range If @p key is not found.
                 */
                AtmosphericProperty& property( const std::string& key ) {
                    return _entry( key ).property;
                }

                /**
                 * @brief Returns a const reference to the `AtmosphericProperty`
                 *        stored under @p key.
                 * @param key Property key name.
                 * @return Const reference to the property.
                 * @throws std::out_of_range If @p key is not found.
                 */
                const AtmosphericProperty& property(
                    const std::string& key ) const {
                    return _entry( key ).property;
                }

                /**
                 * @brief Returns the atmosphere axis mapping vector for
                 *        property @p key.
                 * @param key Property key name.
                 * @return Const reference to the property's axis index map.
                 * @throws std::out_of_range If @p key is not found.
                 */
                const std::vector<size_t>& property_axes(
                    const std::string& key ) const {
                    return _entry( key ).axis_map;
                }

                /**
                 * @brief Returns the intrinsic dimensionality of property @p key.
                 * @param key Property key name.
                 * @return Property dimensionality (0, 1, 2, or 3).
                 * @throws std::out_of_range If @p key is not found.
                 */
                size_t property_dimensions( const std::string& key ) const {
                    return _entry( key ).property.dimensions();
                }

                // -------------------------------------------------------------
                // Interpolator, extrapolator, resampling & stratification
                // -------------------------------------------------------------
                /**
                 * @brief Applies an interpolator type to all stored properties
                 *        whose dimensionality matches @p type (including 1-D
                 *        vertical splines inside `PiecewiseStratifiedProperty`).
                 * @param type Interpolator algorithm enum value.
                 * @return Reference to `*this` for method chaining.
                 */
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

                /**
                 * @brief Sets the interpolator algorithm for a single property
                 *        @p key.
                 * @param key Property key name.
                 * @param type Interpolator algorithm enum value.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p key is not found.
                 */
                Atmosphere& set_interpolator(
                    const std::string& key,
                    NCPA::interpolation::interpolator_type_t type ) {
                    _entry( key ).property.set_interpolator( type );
                    return *this;
                }

                /**
                 * @brief Sets the extrapolation policy for all non-scalar
                 *        properties.
                 * @param type Extrapolator policy.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& set_extrapolator(
                    NCPA::interpolation::extrapolator_type type ) {
                    for (auto& kv : _properties) {
                        if (kv.second.property.dimensions() > 0) {
                            kv.second.property.set_extrapolator( type );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Sets the extrapolation policy along axis @p dim for
                 *        all properties mapped onto that axis.
                 * @param dim Zero-based axis index.
                 * @param type Extrapolator policy.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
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

                /**
                 * @brief Sets the extrapolation policy along the axis named
                 *        @p label.
                 * @param label Axis label.
                 * @param type Extrapolator policy.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& set_extrapolator(
                    std::string_view label,
                    NCPA::interpolation::extrapolator_type type ) {
                    return set_extrapolator( axis_index( label ), type );
                }

                /**
                 * @brief Enables or disables strict bounds checking across all
                 *        stored properties.
                 * @param tf `true` to forbid extrapolation, `false` otherwise.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& set_strict( bool tf ) {
                    for (auto& kv : _properties) {
                        kv.second.property.set_strict( tf );
                    }
                    return *this;
                }

                /**
                 * @brief Resamples axis @p dim and all properties mapped onto
                 *        it onto @p new_axis.
                 * @param dim Zero-based axis index.
                 * @param new_axis Target coordinate vector with optional units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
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

                /**
                 * @brief Resamples the axis named @p label onto @p new_axis.
                 * @param label Axis label.
                 * @param new_axis Target coordinate vector with optional units.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& resample( std::string_view label,
                                      const axis_units_t& new_axis ) {
                    return resample( axis_index( label ), new_axis );
                }

                /**
                 * @brief Resamples axis @p dim onto a uniform grid spacing of
                 *        @p new_step (in current axis units).
                 * @param dim Zero-based axis index.
                 * @param new_step Positive step size.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If @p dim is out of range.
                 * @throws std::invalid_argument If `new_step <= 0.0`.
                 */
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

                /**
                 * @brief Resamples the axis named @p label onto a uniform step
                 *        size @p new_step.
                 * @param label Axis label.
                 * @param new_step Positive step size.
                 * @return Reference to `*this` for method chaining.
                 */
                Atmosphere& resample( std::string_view label,
                                      double new_step ) {
                    return resample( axis_index( label ), new_step );
                }

                /**
                 * @brief Returns `true` if the atmosphere is horizontally
                 *        stratified (all properties depend at most on the final
                 *        vertical axis).
                 * @return `true` if stratified (including 0-D/1-D atmospheres).
                 */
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

                /**
                 * @brief Checks whether all properties map two coordinate
                 *        vectors to the same underlying profile.
                 * @param coords1 Pointer to first coordinate vector.
                 * @param coords2 Pointer to second coordinate vector.
                 * @param ncoords Number of coordinates (must equal `dimensions()`).
                 * @return `true` if every stored property reports `same()`.
                 * @throws std::invalid_argument If `ncoords != dimensions()`.
                 */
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

                /**
                 * @brief Convenience check whether two axis-0 coordinates (e.g.
                 *        ranges in a 2-D piecewise-stratified atmosphere) share
                 *        the same vertical profile.
                 * @param x0_a First coordinate along axis 0.
                 * @param x0_b Second coordinate along axis 0.
                 * @return `true` if both coordinates map to the same profile.
                 * @throws std::invalid_argument If `dimensions()` is not 1 or 2.
                 */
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

                /**
                 * @brief Unit-aware convenience overload of `same(x0_a, x0_b)`.
                 * @param r1 First axis-0 coordinate with units.
                 * @param r2 Second axis-0 coordinate with units.
                 * @return `true` if both coordinates map to the same profile.
                 */
                bool same( const scalar_units_t& r1,
                           const scalar_units_t& r2 ) const {
                    return same( _to_axis_units( r1, 0 ),
                                 _to_axis_units( r2, 0 ) );
                }

                // -------------------------------------------------------------
                // Primary Interpolator-style evaluation API (eval_f/df/ddf)
                // -------------------------------------------------------------
                /**
                 * @brief Evaluates property @p key at a raw coordinate array
                 *        (accepting either full atmosphere coordinates or the
                 *        property's local coordinates).
                 * @param key Property key name.
                 * @param coords Pointer to @p ncoords coordinate values.
                 * @param ncoords Number of coordinates (`dimensions()` or
                 *        `property_dimensions(key)`).
                 * @return Evaluated property value in its current units.
                 * @throws std::out_of_range If @p key is not found.
                 * @throws std::invalid_argument If @p ncoords matches neither
                 *         atmosphere nor property dimensionality.
                 */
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

                /**
                 * @brief Evaluates property @p key at a vector of coordinates.
                 * @param key Property key name.
                 * @param coords Coordinate vector in current axis units.
                 * @return Evaluated property value.
                 */
                double eval_f( const std::string& key,
                               const std::vector<double>& coords ) const {
                    return eval_f( key, coords.data(), coords.size() );
                }

                /**
                 * @brief Evaluates a 0-D scalar property @p key.
                 * @param key Property key name.
                 * @return Scalar value in current property units.
                 */
                double eval_f( const std::string& key ) const {
                    return eval_f( key, nullptr, 0 );
                }

                /**
                 * @brief Evaluates property @p key at a 1-D coordinate @p x0.
                 * @param key Property key name.
                 * @param x0 Coordinate value in current axis units.
                 * @return Evaluated property value.
                 */
                double eval_f( const std::string& key, double x0 ) const {
                    return eval_f( key, &x0, 1 );
                }

                /**
                 * @brief Evaluates property @p key at a unit-aware 1-D
                 *        coordinate @p x0.
                 * @param key Property key name.
                 * @param x0 Coordinate with units.
                 * @return Evaluated property value.
                 */
                double eval_f( const std::string& key,
                               const scalar_units_t& x0 ) const {
                    const auto& entry = _entry( key );
                    double c0         = ( _axes.size() == 1 )
                                          ? _to_axis_units( x0, 0 )
                                          : _to_prop_axis_units( entry, x0, 0 );
                    return eval_f( key, &c0, 1 );
                }

                /**
                 * @brief Evaluates property @p key at 2-D coordinates `(@p x0, @p x1)`.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @return Evaluated property value.
                 */
                double eval_f( const std::string& key, double x0,
                               double x1 ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_f( key, c, 2 );
                }

                /**
                 * @brief Evaluates property @p key at unit-aware 2-D
                 *        coordinates `(@p x0, @p x1)`.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @return Evaluated property value.
                 */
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

                /**
                 * @brief Evaluates property @p key at 3-D coordinates
                 *        `(@p x0, @p x1, @p x2)`.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param x2 Coordinate along axis 2.
                 * @return Evaluated property value.
                 */
                double eval_f( const std::string& key, double x0, double x1,
                               double x2 ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_f( key, c, 3 );
                }

                /**
                 * @brief Evaluates property @p key at unit-aware 3-D
                 *        coordinates `(@p x0, @p x1, @p x2)`.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param x2 Coordinate with units along axis 2.
                 * @return Evaluated property value.
                 */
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
                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key with respect to axis @p wrt at a raw coordinate
                 *        array (returns `0.0` if @p key does not vary along @p wrt).
                 * @param key Property key name.
                 * @param coords Pointer to @p ncoords coordinate values.
                 * @param ncoords Number of coordinates.
                 * @param wrt Zero-based differentiation axis index.
                 * @return First partial derivative value.
                 * @throws std::out_of_range If @p key is not found or @p wrt is invalid.
                 * @throws std::invalid_argument If @p ncoords is invalid.
                 */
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

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key along axis index @p wrt at a coordinate vector.
                 * @param key Property key name.
                 * @param coords Coordinate vector.
                 * @param wrt Zero-based differentiation axis index.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key,
                                const std::vector<double>& coords,
                                size_t wrt ) const {
                    return eval_df( key, coords.data(), coords.size(), wrt );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key along axis label @p wrt at a coordinate vector.
                 * @param key Property key name.
                 * @param coords Coordinate vector.
                 * @param wrt Differentiation axis label.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key,
                                const std::vector<double>& coords,
                                std::string_view wrt ) const {
                    return eval_df( key, coords, axis_index( wrt ) );
                }

                /**
                 * @brief Evaluates the first derivative of property @p key at a
                 *        1-D coordinate @p x0.
                 * @param key Property key name.
                 * @param x0 Coordinate value.
                 * @param wrt Differentiation axis index (defaults to `0`).
                 * @return First derivative value.
                 */
                double eval_df( const std::string& key, double x0,
                                size_t wrt = 0 ) const {
                    return eval_df( key, &x0, 1, wrt );
                }

                /**
                 * @brief Evaluates the first derivative of property @p key at a
                 *        1-D coordinate @p x0 with respect to axis label @p wrt.
                 * @param key Property key name.
                 * @param x0 Coordinate value.
                 * @param wrt Differentiation axis label.
                 * @return First derivative value.
                 */
                double eval_df( const std::string& key, double x0,
                                std::string_view wrt ) const {
                    return eval_df( key, &x0, 1, axis_index( wrt ) );
                }

                /**
                 * @brief Evaluates the first derivative of property @p key at a
                 *        unit-aware 1-D coordinate @p x0.
                 * @param key Property key name.
                 * @param x0 Coordinate with units.
                 * @param wrt Differentiation axis index (defaults to `0`).
                 * @return First derivative value.
                 */
                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                size_t wrt = 0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_df( key, &c0, 1, wrt );
                }

                /**
                 * @brief Evaluates the first derivative of property @p key at a
                 *        unit-aware 1-D coordinate @p x0 along axis label @p wrt.
                 * @param key Property key name.
                 * @param x0 Coordinate with units.
                 * @param wrt Differentiation axis label.
                 * @return First derivative value.
                 */
                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                std::string_view wrt ) const {
                    return eval_df( key, x0, axis_index( wrt ) );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key at 2-D coordinates `(@p x0, @p x1)`.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param wrt Differentiation axis index.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key, double x0, double x1,
                                size_t wrt ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_df( key, c, 2, wrt );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key at 2-D coordinates `(@p x0, @p x1)` along axis
                 *        label @p wrt.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param wrt Differentiation axis label.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key, double x0, double x1,
                                std::string_view wrt ) const {
                    return eval_df( key, x0, x1, axis_index( wrt ) );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key at unit-aware 2-D coordinates `(@p x0, @p x1)`.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param wrt Differentiation axis index.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                const scalar_units_t& x1, size_t wrt ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_df( key, c, 2, wrt );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key at unit-aware 2-D coordinates `(@p x0, @p x1)`
                 *        along axis label @p wrt.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param wrt Differentiation axis label.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                const scalar_units_t& x1,
                                std::string_view wrt ) const {
                    return eval_df( key, x0, x1, axis_index( wrt ) );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key at 3-D coordinates `(@p x0, @p x1, @p x2)`.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param x2 Coordinate along axis 2.
                 * @param wrt Differentiation axis index.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key, double x0, double x1,
                                double x2, size_t wrt ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_df( key, c, 3, wrt );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key at 3-D coordinates `(@p x0, @p x1, @p x2)`
                 *        along axis label @p wrt.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param x2 Coordinate along axis 2.
                 * @param wrt Differentiation axis label.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key, double x0, double x1,
                                double x2, std::string_view wrt ) const {
                    return eval_df( key, x0, x1, x2, axis_index( wrt ) );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key at unit-aware 3-D coordinates
                 *        `(@p x0, @p x1, @p x2)`.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param x2 Coordinate with units along axis 2.
                 * @param wrt Differentiation axis index.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                const scalar_units_t& x1,
                                const scalar_units_t& x2, size_t wrt ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_df( key, c, 3, wrt );
                }

                /**
                 * @brief Evaluates the first partial derivative of property
                 *        @p key at unit-aware 3-D coordinates
                 *        `(@p x0, @p x1, @p x2)` along axis label @p wrt.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param x2 Coordinate with units along axis 2.
                 * @param wrt Differentiation axis label.
                 * @return First partial derivative value.
                 */
                double eval_df( const std::string& key,
                                const scalar_units_t& x0,
                                const scalar_units_t& x1,
                                const scalar_units_t& x2,
                                std::string_view wrt ) const {
                    return eval_df( key, x0, x1, x2, axis_index( wrt ) );
                }

                // Second derivatives
                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key with respect to axes @p wrt1 and @p wrt2 at a
                 *        raw coordinate array (returns `0.0` if @p key does not
                 *        depend on either axis).
                 * @param key Property key name.
                 * @param coords Pointer to @p ncoords coordinate values.
                 * @param ncoords Number of coordinates.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @return Second partial derivative value.
                 * @throws std::out_of_range If @p key is not found or axes are invalid.
                 * @throws std::invalid_argument If @p ncoords is invalid.
                 */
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

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at a coordinate vector using axis indices.
                 * @param key Property key name.
                 * @param coords Coordinate vector.
                 * @param wrt1 First differentiation axis index.
                 * @param wrt2 Second differentiation axis index.
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const std::string& key,
                                 const std::vector<double>& coords, size_t wrt1,
                                 size_t wrt2 ) const {
                    return eval_ddf( key, coords.data(), coords.size(), wrt1,
                                     wrt2 );
                }

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at a coordinate vector using axis labels.
                 * @param key Property key name.
                 * @param coords Coordinate vector.
                 * @param wrt1 First differentiation axis label.
                 * @param wrt2 Second differentiation axis label.
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const std::string& key,
                                 const std::vector<double>& coords,
                                 std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, coords, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                /**
                 * @brief Evaluates the second derivative of property @p key at
                 *        a 1-D coordinate @p x0.
                 * @param key Property key name.
                 * @param x0 Coordinate value.
                 * @param wrt1 First differentiation axis index (defaults to `0`).
                 * @param wrt2 Second differentiation axis index (defaults to `0`).
                 * @return Second derivative value.
                 */
                double eval_ddf( const std::string& key, double x0,
                                 size_t wrt1 = 0, size_t wrt2 = 0 ) const {
                    return eval_ddf( key, &x0, 1, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second derivative of property @p key at
                 *        a unit-aware 1-D coordinate @p x0.
                 * @param key Property key name.
                 * @param x0 Coordinate with units.
                 * @param wrt1 First differentiation axis index (defaults to `0`).
                 * @param wrt2 Second differentiation axis index (defaults to `0`).
                 * @return Second derivative value.
                 */
                double eval_ddf( const std::string& key,
                                 const scalar_units_t& x0, size_t wrt1 = 0,
                                 size_t wrt2 = 0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_ddf( key, &c0, 1, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at 2-D coordinates `(@p x0, @p x1)`.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param wrt1 First differentiation axis index.
                 * @param wrt2 Second differentiation axis index.
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const std::string& key, double x0, double x1,
                                 size_t wrt1, size_t wrt2 ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_ddf( key, c, 2, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at 2-D coordinates `(@p x0, @p x1)` using axis
                 *        labels.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param wrt1 First differentiation axis label.
                 * @param wrt2 Second differentiation axis label.
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const std::string& key, double x0, double x1,
                                 std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, x0, x1, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at unit-aware 2-D coordinates `(@p x0, @p x1)`.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param wrt1 First differentiation axis index.
                 * @param wrt2 Second differentiation axis index.
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const std::string& key,
                                 const scalar_units_t& x0,
                                 const scalar_units_t& x1, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_ddf( key, c, 2, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at unit-aware 2-D coordinates `(@p x0, @p x1)`
                 *        using axis labels.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param wrt1 First differentiation axis label.
                 * @param wrt2 Second differentiation axis label.
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const std::string& key,
                                 const scalar_units_t& x0,
                                 const scalar_units_t& x1,
                                 std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, x0, x1, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at 3-D coordinates `(@p x0, @p x1, @p x2)`.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param x2 Coordinate along axis 2.
                 * @param wrt1 First differentiation axis index.
                 * @param wrt2 Second differentiation axis index.
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const std::string& key, double x0, double x1,
                                 double x2, size_t wrt1, size_t wrt2 ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_ddf( key, c, 3, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at 3-D coordinates `(@p x0, @p x1, @p x2)`
                 *        using axis labels.
                 * @param key Property key name.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param x2 Coordinate along axis 2.
                 * @param wrt1 First differentiation axis label.
                 * @param wrt2 Second differentiation axis label.
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const std::string& key, double x0, double x1,
                                 double x2, std::string_view wrt1,
                                 std::string_view wrt2 ) const {
                    return eval_ddf( key, x0, x1, x2, axis_index( wrt1 ),
                                     axis_index( wrt2 ) );
                }

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at unit-aware 3-D coordinates
                 *        `(@p x0, @p x1, @p x2)`.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param x2 Coordinate with units along axis 2.
                 * @param wrt1 First differentiation axis index.
                 * @param wrt2 Second differentiation axis index.
                 * @return Second partial derivative value.
                 */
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

                /**
                 * @brief Evaluates the second partial derivative of property
                 *        @p key at unit-aware 3-D coordinates
                 *        `(@p x0, @p x1, @p x2)` using axis labels.
                 * @param key Property key name.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param x2 Coordinate with units along axis 2.
                 * @param wrt1 First differentiation axis label.
                 * @param wrt2 Second differentiation axis label.
                 * @return Second partial derivative value.
                 */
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
                /**
                 * @brief Alias forwarding all arguments to `eval_f()`.
                 * @tparam Args Argument types forwarded to `eval_f`.
                 * @param args Property key and coordinates passed to `eval_f`.
                 * @return Evaluated property value.
                 */
                template<typename... Args>
                double get( Args&&... args ) const {
                    return eval_f( std::forward<Args>( args )... );
                }

                /**
                 * @brief Evaluates property @p key at @p args and wraps the
                 *        result with the property's physical units.
                 * @tparam Args Coordinate argument types forwarded to
                 *         `eval_f()`.
                 * @param key Property key name.
                 * @param args Coordinates forwarded to `eval_f()`.
                 * @return Evaluated property value paired with its units.
                 */
                template<typename... Args>
                NCPA::units::WithUnits<double> get_with_units(
                    const std::string& key, Args&&... args ) const {
                    return NCPA::units::WithUnits<double> {
                        eval_f( key, std::forward<Args>( args )... ),
                        get_units( key )
                    };
                }

                /**
                 * @brief Alias forwarding all arguments to `eval_df()`.
                 * @tparam Args Argument types forwarded to `eval_df`.
                 * @param args Property key, coordinates, and axis passed to `eval_df`.
                 * @return First partial derivative value.
                 */
                template<typename... Args>
                double get_first_derivative( Args&&... args ) const {
                    return eval_df( std::forward<Args>( args )... );
                }

                /**
                 * @brief Alias forwarding all arguments to `eval_ddf()`.
                 * @tparam Args Argument types forwarded to `eval_ddf`.
                 * @param args Property key, coordinates, and axes passed to `eval_ddf`.
                 * @return Second partial derivative value.
                 */
                template<typename... Args>
                double get_second_derivative( Args&&... args ) const {
                    return eval_ddf( std::forward<Args>( args )... );
                }

                // -------------------------------------------------------------
                // Grid sampling helpers
                // -------------------------------------------------------------
                /**
                 * @brief Samples property @p key onto the atmosphere's own
                 *        @p N-D coordinate grid, returning a unit-tagged
                 *        `grid_units_t<N>`.
                 *
                 * Here @p N is the dimensionality (`1`, `2`, or `3`) of the
                 * atmosphere and returned `SmartArray`, not a zero-based axis
                 * index. If @p key is stored as a `GridProperty<N>` with
                 * identity axis mapping and axes matching the atmosphere's
                 * axes, its underlying `grid_units_t<N>` values are returned
                 * directly without interpolation. Otherwise, @p key is
                 * evaluated across all grid points via `eval_f()` (handling
                 * scalars, stratified sub-dimensional properties, piecewise
                 * profiles, and procedural engines seamlessly).
                 *
                 * @tparam N Number of dimensions (`1`, `2`, or `3`).
                 * @param key Property key name.
                 * @return `grid_units_t<N>` containing sampled values with the
                 *         property's physical units.
                 * @throws std::invalid_argument If `dimensions() != N`.
                 * @throws std::out_of_range If @p key is not found.
                 * @throws std::logic_error If any atmosphere axis has no
                 *         defined grid points.
                 */
                template<size_t N>
                grid_units_t<N> sample( const std::string& key ) const {
                    static_assert(
                        N >= 1 && N <= 3,
                        "Atmosphere::sample<N>: N must be 1, 2, or 3" );
                    if (_axes.size() != N) {
                        std::ostringstream oss;
                        oss << "Atmosphere::sample<" << N << ">('" << key
                            << "'): atmosphere is " << _axes.size() << "-D";
                        throw std::invalid_argument( oss.str() );
                    }
                    std::array<axis_units_t, N> axes;
                    for (size_t d = 0; d < N; ++d) {
                        axes[ d ] = get_axis_vector( d );
                        if (axes[ d ].get().empty()) {
                            std::ostringstream oss;
                            oss << "Atmosphere::sample<" << N << ">('" << key
                                << "'): axis " << d << " has no grid points";
                            throw std::logic_error( oss.str() );
                        }
                    }
                    return sample<N>( key, axes );
                }

                /**
                 * @brief Samples property @p key onto caller-supplied
                 *        coordinate axes, returning a unit-tagged
                 *        `grid_units_t<N>`.
                 *
                 * Each axis in @p axes is converted automatically to the
                 * corresponding atmosphere axis's units if both carry units.
                 * If @p key is backed by a `GridProperty<N>` with identity
                 * axis mapping and axes identical to @p axes (after unit
                 * conversion), its stored `grid_units_t<N>` values are
                 * returned directly without re-interpolation.
                 *
                 * @tparam N Number of dimensions (`1`, `2`, or `3`).
                 * @param key Property key name.
                 * @param axes Target coordinate axes (length @p N) with
                 *        optional units.
                 * @return `grid_units_t<N>` containing sampled values with the
                 *         property's physical units.
                 * @throws std::invalid_argument If `dimensions() != N` or any
                 *         axis in @p axes is empty.
                 * @throws std::out_of_range If @p key is not found.
                 */
                template<size_t N>
                grid_units_t<N> sample(
                    const std::string& key,
                    const std::array<axis_units_t, N>& axes ) const {
                    static_assert(
                        N >= 1 && N <= 3,
                        "Atmosphere::sample<N>: N must be 1, 2, or 3" );
                    if (_axes.size() != N) {
                        std::ostringstream oss;
                        oss << "Atmosphere::sample<" << N << ">('" << key
                            << "'): atmosphere is " << _axes.size() << "-D";
                        throw std::invalid_argument( oss.str() );
                    }
                    const auto& entry = _entry( key );

                    std::array<std::vector<double>, N> coords;
                    std::array<size_t, N> shape;
                    for (size_t d = 0; d < N; ++d) {
                        if (axes[ d ].get().empty()) {
                            std::ostringstream oss;
                            oss << "Atmosphere::sample<" << N << ">('" << key
                                << "'): target axis " << d << " is empty";
                            throw std::invalid_argument( oss.str() );
                        }
                        auto atm_u = get_axis_units( d );
                        if (atm_u != nullptr && axes[ d ].has_units()
                            && !atm_u->equals( axes[ d ].get_units() )) {
                            coords[ d ] = axes[ d ].get_as( atm_u );
                        } else {
                            coords[ d ] = axes[ d ].get();
                        }
                        shape[ d ] = coords[ d ].size();
                    }

                    // Fast path: direct copy from matching GridProperty<N>
                    const auto& map = entry.axis_map;
                    if (entry.property.dimensions() == N && map.size() == N) {
                        bool identity_map = true;
                        for (size_t d = 0; d < N; ++d) {
                            if (map[ d ] != d) {
                                identity_map = false;
                                break;
                            }
                        }
                        if (identity_map) {
                            const auto *gp
                                = dynamic_cast<const GridProperty<N> *>(
                                    entry.property.engine() );
                            if (gp != nullptr) {
                                bool axes_match = true;
                                for (size_t d = 0; d < N; ++d) {
                                    auto gp_ax = gp->axis( d );
                                    auto atm_u = get_axis_units( d );
                                    std::vector<double> gp_coords;
                                    if (atm_u != nullptr && gp_ax.has_units()
                                        && !atm_u->equals(
                                            gp_ax.get_units() )) {
                                        gp_coords = gp_ax.get_as( atm_u );
                                    } else {
                                        gp_coords = gp_ax.get();
                                    }
                                    if (gp_coords != coords[ d ]) {
                                        axes_match = false;
                                        break;
                                    }
                                }
                                if (axes_match) {
                                    return gp->values();
                                }
                            }
                        }
                    }

                    // General path: evaluate property across all grid points
                    NCPA::arrays::SmartArray<N, double> vals( shape );
                    double local[ 3 ];
                    if constexpr (N == 1) {
                        for (size_t i = 0; i < shape[ 0 ]; ++i) {
                            if (map.size() == 1) {
                                local[ 0 ] = coords[ 0 ][ i ];
                            }
                            vals.at( i )
                                = entry.property.eval_f( local, map.size() );
                        }
                    } else if constexpr (N == 2) {
                        for (size_t i = 0; i < shape[ 0 ]; ++i) {
                            for (size_t j = 0; j < shape[ 1 ]; ++j) {
                                const double c[ 2 ]
                                    = { coords[ 0 ][ i ], coords[ 1 ][ j ] };
                                for (size_t k = 0; k < map.size(); ++k) {
                                    local[ k ] = c[ map[ k ] ];
                                }
                                vals.at( i, j ) = entry.property.eval_f(
                                    local, map.size() );
                            }
                        }
                    } else {
                        for (size_t i = 0; i < shape[ 0 ]; ++i) {
                            for (size_t j = 0; j < shape[ 1 ]; ++j) {
                                for (size_t k = 0; k < shape[ 2 ]; ++k) {
                                    const double c[ 3 ]
                                        = { coords[ 0 ][ i ], coords[ 1 ][ j ],
                                            coords[ 2 ][ k ] };
                                    for (size_t m = 0; m < map.size(); ++m) {
                                        local[ m ] = c[ map[ m ] ];
                                    }
                                    vals.at( i, j, k ) = entry.property.eval_f(
                                        local, map.size() );
                                }
                            }
                        }
                    }

                    return grid_units_t<N>( std::move( vals ),
                                            entry.property.get_units() );
                }

                /**
                 * @brief Convenience overload sampling a property in a 1-D
                 *        atmosphere onto @p ax0.
                 * @param key Property key name.
                 * @param ax0 Target coordinate axis with optional units.
                 * @return 1-D sampled `grid_units_t<1>` with property units.
                 */
                grid_units_t<1> sample( const std::string& key,
                                        const axis_units_t& ax0 ) const {
                    return sample<1>( key, std::array<axis_units_t, 1> { ax0 } );
                }

                /**
                 * @brief Convenience overload sampling a property in a 2-D
                 *        atmosphere onto `(ax0, ax1)`.
                 * @param key Property key name.
                 * @param ax0 First target coordinate axis with optional units.
                 * @param ax1 Second target coordinate axis with optional units.
                 * @return 2-D sampled `grid_units_t<2>` with property units.
                 */
                grid_units_t<2> sample( const std::string& key,
                                        const axis_units_t& ax0,
                                        const axis_units_t& ax1 ) const {
                    return sample<2>(
                        key, std::array<axis_units_t, 2> { ax0, ax1 } );
                }

                /**
                 * @brief Convenience overload sampling a property in a 3-D
                 *        atmosphere onto `(ax0, ax1, ax2)`.
                 * @param key Property key name.
                 * @param ax0 First target coordinate axis with optional units.
                 * @param ax1 Second target coordinate axis with optional units.
                 * @param ax2 Third target coordinate axis with optional units.
                 * @return 3-D sampled `grid_units_t<3>` with property units.
                 */
                grid_units_t<3> sample( const std::string& key,
                                        const axis_units_t& ax0,
                                        const axis_units_t& ax1,
                                        const axis_units_t& ax2 ) const {
                    return sample<3>(
                        key, std::array<axis_units_t, 3> { ax0, ax1, ax2 } );
                }

                /**
                 * @brief Broadcasts coordinate axis @p dim across the
                 *        atmosphere's full @p N-D grid as a `grid_units_t<N>`.
                 *
                 * Here @p N is the dimensionality (`1`, `2`, or `3`) of the
                 * atmosphere and returned `SmartArray`, while @p dim is the
                 * zero-based index of the coordinate axis whose values are
                 * broadcast.
                 *
                 * @tparam N Number of dimensions (`1`, `2`, or `3`).
                 * @param dim Zero-based axis index (`0 <= dim < N`, defaults
                 *        to `0`).
                 * @return `grid_units_t<N>` populated with the coordinates of
                 *         axis @p dim and its physical units.
                 * @throws std::invalid_argument If `dimensions() != N`.
                 * @throws std::out_of_range If @p dim is out of range.
                 * @throws std::logic_error If any atmosphere axis has no
                 *         defined grid points.
                 */
                template<size_t N>
                grid_units_t<N> sample_axis( size_t dim = 0 ) const {
                    static_assert(
                        N >= 1 && N <= 3,
                        "Atmosphere::sample_axis<N>: N must be 1, 2, or 3" );
                    if (_axes.size() != N) {
                        std::ostringstream oss;
                        oss << "Atmosphere::sample_axis<" << N
                            << ">: atmosphere is " << _axes.size() << "-D";
                        throw std::invalid_argument( oss.str() );
                    }
                    _validate_axis( dim );

                    std::array<axis_units_t, N> axes;
                    std::array<size_t, N> shape;
                    for (size_t d = 0; d < N; ++d) {
                        axes[ d ] = get_axis_vector( d );
                        if (axes[ d ].get().empty()) {
                            std::ostringstream oss;
                            oss << "Atmosphere::sample_axis<" << N
                                << ">: axis " << d << " has no grid points";
                            throw std::logic_error( oss.str() );
                        }
                        shape[ d ] = axes[ d ].get().size();
                    }

                    const auto& ax = axes[ dim ].get();
                    NCPA::arrays::SmartArray<N, double> vals( shape );
                    if constexpr (N == 1) {
                        for (size_t i = 0; i < shape[ 0 ]; ++i) {
                            vals.at( i ) = ax[ i ];
                        }
                    } else if constexpr (N == 2) {
                        for (size_t i = 0; i < shape[ 0 ]; ++i) {
                            for (size_t j = 0; j < shape[ 1 ]; ++j) {
                                vals.at( i, j ) = ax[ ( dim == 0 ) ? i : j ];
                            }
                        }
                    } else {
                        for (size_t i = 0; i < shape[ 0 ]; ++i) {
                            for (size_t j = 0; j < shape[ 1 ]; ++j) {
                                for (size_t k = 0; k < shape[ 2 ]; ++k) {
                                    vals.at( i, j, k )
                                        = ax[ ( dim == 0 )
                                                  ? i
                                                  : ( ( dim == 1 ) ? j : k ) ];
                                }
                            }
                        }
                    }

                    return grid_units_t<N>( std::move( vals ),
                                            axes[ dim ].get_units() );
                }

                /**
                 * @brief Broadcasts the coordinate axis named @p label across
                 *        the atmosphere's full @p N-D grid as a
                 *        `grid_units_t<N>`.
                 * @tparam N Number of dimensions (`1`, `2`, or `3`).
                 * @param label Axis label (e.g., `"Z"`, `"R"`).
                 * @return `grid_units_t<N>` populated with the coordinates of
                 *         axis @p label and its physical units.
                 * @throws std::invalid_argument If `dimensions() != N`.
                 * @throws std::out_of_range If @p label is not found.
                 * @throws std::logic_error If any atmosphere axis has no
                 *         defined grid points.
                 */
                template<size_t N>
                grid_units_t<N> sample_axis( std::string_view label ) const {
                    return sample_axis<N>( axis_index( label ) );
                }

                // -------------------------------------------------------------
                // Diagnostics / Printing
                // -------------------------------------------------------------
                /**
                 * @brief Writes a human-readable summary of the atmosphere's
                 *        axes and properties to @p os.
                 * @param os Destination output stream.
                 */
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

                /**
                 * @brief Stream insertion operator calling `atm.print(os)`.
                 * @param os Destination output stream.
                 * @param atm Atmosphere to summarize.
                 * @return Reference to @p os.
                 */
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

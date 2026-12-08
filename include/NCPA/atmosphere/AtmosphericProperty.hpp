/**
 * @file NCPA/atmosphere/AtmosphericProperty.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Value-semantics wrapper for any 0D-3D atmospheric property.
 *
 * `NCPA::atmos::AtmosphericProperty` owns a polymorphic
 * `AtmosphericPropertyBase` engine (scalar, 1D/2D/3D interpolated grid,
 * piecewise-stratified, or a user-defined procedural/file-backed subclass).
 *
 * Primary evaluation methods follow the `NCPA::interpolation::Interpolator`
 * naming (`eval_f`, `eval_df`, `eval_ddf`), with `Atmosphere3D`-style aliases
 * (`get`, `get_first_derivative`, `get_second_derivative`) forwarding to them.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere/AtmosphericProperty.hpp"
 *
 * using namespace NCPA::atmos;
 * using NCPA::units::WithUnits;
 *
 * // 0-D scalar property
 * AtmosphericProperty z0( WithUnits<double>( 100.0, "m" ) );
 * double val = z0.eval_f();
 *
 * // 1-D gridded property
 * axis_units_t z( { 0.0, 1.0, 2.0 }, "km" );
 * axis_units_t t( { 288.0, 281.5, 275.0 }, "K" );
 * AtmosphericProperty temp( z, t );
 * double t_500m = temp.eval_f( WithUnits<double>( 500.0, "m" ) );
 * double dtdz   = temp.eval_df( 0.5, 0 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/AtmosphericPropertyBase.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/atmosphere/GridProperty.hpp"
#include "NCPA/atmosphere/ScalarProperty.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/units.hpp"

#include <array>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace NCPA {
    namespace atmos {

        /**
         * @brief Value-semantics polymorphic wrapper for any 0-D through 3-D
         *        atmospheric property.
         *
         * Manages ownership of an `AtmosphericPropertyBase` engine with deep
         * copy semantics and provides convenient typed overloads for unit
         * conversion, interpolation configuration, resampling, and value or
         * derivative evaluation (both raw coordinates and unit-aware
         * `scalar_units_t` coordinates).
         */
        class AtmosphericProperty {
            public:
                /// @brief Default constructor creating an empty (null) property.
                AtmosphericProperty() = default;

                /**
                 * @brief Constructs a property taking ownership of a custom or
                 *        pre-built `AtmosphericPropertyBase` engine.
                 * @param engine Owning pointer to the underlying engine.
                 */
                explicit AtmosphericProperty( property_ptr_t engine ) :
                    _ptr( std::move( engine ) ) {}

                // Convenience constructors for built-in 0D/1D/2D/3D properties
                /**
                 * @brief Constructs a 0-D scalar property (`ScalarProperty`).
                 * @param value Scalar value with units.
                 */
                explicit AtmosphericProperty( scalar_units_t value ) :
                    _ptr( std::make_unique<ScalarProperty>(
                        std::move( value ) ) ) {}

                /**
                 * @brief Constructs a 1-D gridded property (`GridProperty<1>`)
                 *        from an axis and a 1-D `SmartArray` of values.
                 * @param ax0 Coordinate axis with units.
                 * @param vals 1-D grid values with units.
                 * @param interp_type 1-D interpolator algorithm.
                 */
                AtmosphericProperty(
                    axis_units_t ax0, grid_units_t<1> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 1 ) ) :
                    _ptr( std::make_unique<GridProperty<1>>(
                        std::move( ax0 ), std::move( vals ), interp_type ) ) {}

                /**
                 * @brief Constructs a 1-D gridded property (`GridProperty<1>`)
                 *        from an axis and a `std::vector`-backed `axis_units_t`.
                 * @param ax0 Coordinate axis with units.
                 * @param vals 1-D values with units.
                 * @param interp_type 1-D interpolator algorithm.
                 */
                AtmosphericProperty(
                    axis_units_t ax0, const axis_units_t& vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 1 ) ) :
                    _ptr( std::make_unique<GridProperty<1>>(
                        std::move( ax0 ), vals, interp_type ) ) {}

                /**
                 * @brief Constructs a 2-D gridded property (`GridProperty<2>`).
                 * @param ax0 First coordinate axis with units.
                 * @param ax1 Second coordinate axis with units.
                 * @param vals 2-D grid values with units.
                 * @param interp_type 2-D interpolator algorithm.
                 */
                AtmosphericProperty(
                    axis_units_t ax0, axis_units_t ax1, grid_units_t<2> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 2 ) ) :
                    _ptr( std::make_unique<GridProperty<2>>(
                        std::move( ax0 ), std::move( ax1 ), std::move( vals ),
                        interp_type ) ) {}

                /**
                 * @brief Constructs a 3-D gridded property (`GridProperty<3>`).
                 * @param ax0 First coordinate axis with units.
                 * @param ax1 Second coordinate axis with units.
                 * @param ax2 Third coordinate axis with units.
                 * @param vals 3-D grid values with units.
                 * @param interp_type 3-D interpolator algorithm.
                 */
                AtmosphericProperty(
                    axis_units_t ax0, axis_units_t ax1, axis_units_t ax2,
                    grid_units_t<3> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 3 ) ) :
                    _ptr( std::make_unique<GridProperty<3>>(
                        std::move( ax0 ), std::move( ax1 ), std::move( ax2 ),
                        std::move( vals ), interp_type ) ) {}

                /**
                 * @brief Deep copy constructor via polymorphic `clone()`.
                 * @param other Property to copy.
                 */
                AtmosphericProperty( const AtmosphericProperty& other ) :
                    _ptr( other._ptr ? other._ptr->clone() : nullptr ) {}

                /// @brief Defaulted move constructor.
                AtmosphericProperty( AtmosphericProperty&& ) noexcept = default;

                /// @brief Defaulted destructor.
                ~AtmosphericProperty() = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Source property passed by value.
                 * @return Reference to `*this`.
                 */
                AtmosphericProperty& operator=( AtmosphericProperty other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Swaps two `AtmosphericProperty` instances.
                 * @param a First property.
                 * @param b Second property.
                 */
                friend void swap( AtmosphericProperty& a,
                                  AtmosphericProperty& b ) noexcept {
                    using std::swap;
                    swap( a._ptr, b._ptr );
                }

                /**
                 * @brief Checks whether this wrapper owns a non-null engine.
                 * @return `true` if populated, `false` if empty.
                 */
                explicit operator bool() const noexcept {
                    return static_cast<bool>( _ptr );
                }

                /**
                 * @brief Returns a non-owning mutable pointer to the
                 *        underlying `AtmosphericPropertyBase` engine.
                 * @return Pointer to engine, or `nullptr` if empty.
                 */
                AtmosphericPropertyBase *engine() noexcept {
                    return _ptr.get();
                }

                /**
                 * @brief Returns a non-owning const pointer to the underlying
                 *        `AtmosphericPropertyBase` engine.
                 * @return Const pointer to engine, or `nullptr` if empty.
                 */
                const AtmosphericPropertyBase *engine() const noexcept {
                    return _ptr.get();
                }

                // Metadata & units
                /**
                 * @brief Returns the number of independent dimensions of the
                 *        underlying property.
                 * @return Dimensionality (0, 1, 2, or 3).
                 * @throws std::logic_error If the internal engine is null.
                 */
                size_t dimensions() const {
                    _check_pointer();
                    return _ptr->dimensions();
                }

                /**
                 * @brief Returns the physical units of the property values.
                 * @return Pointer to value `Unit`, or `nullptr` if unitless.
                 * @throws std::logic_error If the internal engine is null.
                 */
                units_ptr_t get_units() const {
                    _check_pointer();
                    return _ptr->get_units();
                }

                /**
                 * @brief Converts property values in-place to @p new_units.
                 * @param new_units Target value units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& convert_units(
                    const NCPA::units::Unit& new_units ) {
                    _check_pointer();
                    _ptr->convert_units( new_units );
                    return *this;
                }

                /**
                 * @brief Converts property values in-place using a unit pointer.
                 * @param new_units Non-null pointer to target value units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 * @throws NCPA::units::UnitsNotSet If @p new_units is null.
                 */
                AtmosphericProperty& convert_units(
                    const NCPA::units::Unit *new_units ) {
                    _check_pointer();
                    _ptr->convert_units( new_units );
                    return *this;
                }

                /**
                 * @brief Converts property values in-place using a unit string.
                 * @param new_units Target unit string (e.g., `"K"`, `"m/s"`).
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& convert_units(
                    std::string_view new_units ) {
                    _check_pointer();
                    _ptr->convert_units( new_units );
                    return *this;
                }

                /**
                 * @brief Returns the physical units of coordinate axis @p dim.
                 * @param dim Zero-based axis index.
                 * @return Pointer to axis `Unit`, or `nullptr` if unitless.
                 * @throws std::logic_error If the internal engine is null.
                 */
                units_ptr_t get_axis_units( size_t dim ) const {
                    _check_pointer();
                    return _ptr->get_axis_units( dim );
                }

                /**
                 * @brief Converts coordinate axis @p dim in-place to @p new_units.
                 * @param dim Zero-based axis index.
                 * @param new_units Target axis units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& convert_axis_units(
                    size_t dim, const NCPA::units::Unit& new_units ) {
                    _check_pointer();
                    _ptr->convert_axis_units( dim, new_units );
                    return *this;
                }

                /**
                 * @brief Converts coordinate axis @p dim in-place using a unit
                 *        pointer.
                 * @param dim Zero-based axis index.
                 * @param new_units Non-null pointer to target axis units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 * @throws NCPA::units::UnitsNotSet If @p new_units is null.
                 */
                AtmosphericProperty& convert_axis_units(
                    size_t dim, const NCPA::units::Unit *new_units ) {
                    _check_pointer();
                    _ptr->convert_axis_units( dim, new_units );
                    return *this;
                }

                /**
                 * @brief Converts coordinate axis @p dim in-place using a unit
                 *        string.
                 * @param dim Zero-based axis index.
                 * @param new_units Target unit string (e.g., `"km"`, `"m"`).
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& convert_axis_units(
                    size_t dim, std::string_view new_units ) {
                    _check_pointer();
                    _ptr->convert_axis_units( dim, new_units );
                    return *this;
                }

                /**
                 * @brief Returns the number of grid points along axis @p dim.
                 * @param dim Zero-based axis index (defaults to `0`).
                 * @return Axis length.
                 * @throws std::logic_error If the internal engine is null.
                 */
                size_t size( size_t dim = 0 ) const {
                    _check_pointer();
                    return _ptr->size( dim );
                }

                /**
                 * @brief Returns the `[min, max]` coordinate bounds of axis @p dim.
                 * @param dim Zero-based axis index (defaults to `0`).
                 * @return Pair of `{min, max}` bounds.
                 * @throws std::logic_error If the internal engine is null.
                 */
                std::pair<double, double> axis_limits( size_t dim = 0 ) const {
                    _check_pointer();
                    return _ptr->axis_limits( dim );
                }

                /**
                 * @brief Returns a copy of coordinate axis @p dim with units.
                 * @param dim Zero-based axis index (defaults to `0`).
                 * @return Copy of the requested axis.
                 * @throws std::logic_error If the internal engine is null.
                 */
                axis_units_t axis( size_t dim = 0 ) const {
                    _check_pointer();
                    return _ptr->axis( dim );
                }

                /**
                 * @brief Configures the underlying interpolator algorithm.
                 * @param type Interpolator type enum value.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& set_interpolator(
                    NCPA::interpolation::interpolator_type_t type ) {
                    _check_pointer();
                    _ptr->set_interpolator( type );
                    return *this;
                }

                /**
                 * @brief Configures the extrapolation policy for all axes.
                 * @param type Extrapolator policy.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& set_extrapolator(
                    NCPA::interpolation::extrapolator_type type ) {
                    _check_pointer();
                    _ptr->set_extrapolator( type );
                    return *this;
                }

                /**
                 * @brief Configures the extrapolation policy for axis @p dim.
                 * @param dim Zero-based axis index.
                 * @param type Extrapolator policy.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& set_extrapolator(
                    size_t dim, NCPA::interpolation::extrapolator_type type ) {
                    _check_pointer();
                    _ptr->set_extrapolator( dim, type );
                    return *this;
                }

                /**
                 * @brief Resamples the property along axis @p dim onto
                 *        @p new_axis.
                 * @param dim Zero-based axis index.
                 * @param new_axis Target coordinate vector with optional units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& resample( size_t dim,
                                               const axis_units_t& new_axis ) {
                    _check_pointer();
                    _ptr->resample( dim, new_axis );
                    return *this;
                }

                /**
                 * @brief Resamples the property along axis @p dim onto a
                 *        uniform step size @p new_step.
                 * @param dim Zero-based axis index.
                 * @param new_step Positive uniform grid spacing in current axis units.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& resample( size_t dim, double new_step ) {
                    _check_pointer();
                    _ptr->resample( dim, new_step );
                    return *this;
                }

                /**
                 * @brief Returns whether strict bounds checking is enabled.
                 * @return `true` if strict mode is active.
                 * @throws std::logic_error If the internal engine is null.
                 */
                bool strict() const {
                    _check_pointer();
                    return _ptr->strict();
                }

                /**
                 * @brief Enables or disables strict bounds checking.
                 * @param tf `true` to forbid extrapolation, `false` otherwise.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                AtmosphericProperty& set_strict( bool tf ) {
                    _check_pointer();
                    _ptr->set_strict( tf );
                    return *this;
                }

                /**
                 * @brief Checks whether two coordinate vectors map to the same
                 *        underlying profile.
                 * @param coords1 Pointer to first coordinate vector.
                 * @param coords2 Pointer to second coordinate vector.
                 * @param ncoords Number of coordinates in each vector.
                 * @return `true` if both points share the same profile.
                 * @throws std::logic_error If the internal engine is null.
                 */
                bool same( const double *coords1, const double *coords2,
                           size_t ncoords ) const {
                    _check_pointer();
                    return _ptr->same( coords1, coords2, ncoords );
                }

                // -------------------------------------------------------------
                // Primary Interpolator-style evaluation API (eval_f/df/ddf)
                // -------------------------------------------------------------

                // Pointer / vector forms
                /**
                 * @brief Evaluates the property at a raw coordinate array.
                 * @param coords Pointer to @p ncoords coordinates in current axis units.
                 * @param ncoords Number of coordinates.
                 * @return Evaluated property value.
                 * @throws std::logic_error If the internal engine is null.
                 */
                double eval_f( const double *coords, size_t ncoords ) const {
                    _check_pointer();
                    return _ptr->eval_f( coords, ncoords );
                }

                /**
                 * @brief Evaluates the property at a vector of coordinates.
                 * @param coords Coordinate vector in current axis units.
                 * @return Evaluated property value.
                 * @throws std::logic_error If the internal engine is null.
                 */
                double eval_f( const std::vector<double>& coords ) const {
                    return eval_f( coords.data(), coords.size() );
                }

                /**
                 * @brief Evaluates the first partial derivative along axis
                 *        @p wrt at a raw coordinate array.
                 * @param coords Pointer to @p ncoords coordinates.
                 * @param ncoords Number of coordinates.
                 * @param wrt Zero-based differentiation axis index.
                 * @return First partial derivative value.
                 * @throws std::logic_error If the internal engine is null.
                 */
                double eval_df( const double *coords, size_t ncoords,
                                size_t wrt ) const {
                    _check_pointer();
                    return _ptr->eval_df( coords, ncoords, wrt );
                }

                /**
                 * @brief Evaluates the first partial derivative along axis
                 *        @p wrt at a coordinate vector.
                 * @param coords Coordinate vector in current axis units.
                 * @param wrt Zero-based differentiation axis index.
                 * @return First partial derivative value.
                 * @throws std::logic_error If the internal engine is null.
                 */
                double eval_df( const std::vector<double>& coords,
                                size_t wrt ) const {
                    return eval_df( coords.data(), coords.size(), wrt );
                }

                /**
                 * @brief Evaluates the second partial derivative with respect
                 *        to axes @p wrt1 and @p wrt2 at a raw coordinate array.
                 * @param coords Pointer to @p ncoords coordinates.
                 * @param ncoords Number of coordinates.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @return Second partial derivative value.
                 * @throws std::logic_error If the internal engine is null.
                 */
                double eval_ddf( const double *coords, size_t ncoords,
                                 size_t wrt1, size_t wrt2 ) const {
                    _check_pointer();
                    return _ptr->eval_ddf( coords, ncoords, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second partial derivative with respect
                 *        to axes @p wrt1 and @p wrt2 at a coordinate vector.
                 * @param coords Coordinate vector in current axis units.
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @return Second partial derivative value.
                 * @throws std::logic_error If the internal engine is null.
                 */
                double eval_ddf( const std::vector<double>& coords, size_t wrt1,
                                 size_t wrt2 ) const {
                    return eval_ddf( coords.data(), coords.size(), wrt1, wrt2 );
                }

                // 0-D evaluation
                /**
                 * @brief Evaluates a 0-D (scalar) property.
                 * @return Stored scalar value in current property units.
                 * @throws std::logic_error If the internal engine is null.
                 */
                double eval_f() const { return eval_f( nullptr, 0 ); }

                // 1-D evaluation
                /**
                 * @brief Evaluates a 1-D property at coordinate @p x0.
                 * @param x0 Coordinate along axis 0 in current axis units.
                 * @return Evaluated property value.
                 */
                double eval_f( double x0 ) const {
                    return eval_f( &x0, 1 );
                }

                /**
                 * @brief Evaluates a 1-D property at a unit-aware coordinate
                 *        @p x0 (automatically converted to axis 0 units).
                 * @param x0 Coordinate with units along axis 0.
                 * @return Evaluated property value.
                 */
                double eval_f( const scalar_units_t& x0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_f( &c0, 1 );
                }

                /**
                 * @brief Evaluates the first derivative of a 1-D property at @p x0.
                 * @param x0 Coordinate along axis 0 in current axis units.
                 * @param wrt Differentiation axis index (defaults to `0`).
                 * @return First derivative value.
                 */
                double eval_df( double x0, size_t wrt = 0 ) const {
                    return eval_df( &x0, 1, wrt );
                }

                /**
                 * @brief Evaluates the first derivative of a 1-D property at a
                 *        unit-aware coordinate @p x0.
                 * @param x0 Coordinate with units along axis 0.
                 * @param wrt Differentiation axis index (defaults to `0`).
                 * @return First derivative value.
                 */
                double eval_df( const scalar_units_t& x0,
                                size_t wrt = 0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_df( &c0, 1, wrt );
                }

                /**
                 * @brief Evaluates the second derivative of a 1-D property at @p x0.
                 * @param x0 Coordinate along axis 0 in current axis units.
                 * @param wrt1 First differentiation axis index (defaults to `0`).
                 * @param wrt2 Second differentiation axis index (defaults to `0`).
                 * @return Second derivative value.
                 */
                double eval_ddf( double x0, size_t wrt1 = 0,
                                 size_t wrt2 = 0 ) const {
                    return eval_ddf( &x0, 1, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second derivative of a 1-D property at a
                 *        unit-aware coordinate @p x0.
                 * @param x0 Coordinate with units along axis 0.
                 * @param wrt1 First differentiation axis index (defaults to `0`).
                 * @param wrt2 Second differentiation axis index (defaults to `0`).
                 * @return Second derivative value.
                 */
                double eval_ddf( const scalar_units_t& x0, size_t wrt1 = 0,
                                 size_t wrt2 = 0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_ddf( &c0, 1, wrt1, wrt2 );
                }

                // 2-D evaluation
                /**
                 * @brief Evaluates a 2-D property at `(@p x0, @p x1)`.
                 * @param x0 Coordinate along axis 0 in current axis units.
                 * @param x1 Coordinate along axis 1 in current axis units.
                 * @return Evaluated property value.
                 */
                double eval_f( double x0, double x1 ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_f( c, 2 );
                }

                /**
                 * @brief Evaluates a 2-D property at unit-aware coordinates
                 *        `(@p x0, @p x1)`.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @return Evaluated property value.
                 */
                double eval_f( const scalar_units_t& x0,
                               const scalar_units_t& x1 ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_f( c, 2 );
                }

                /**
                 * @brief Evaluates the first partial derivative of a 2-D
                 *        property at `(@p x0, @p x1)`.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param wrt Zero-based differentiation axis (`0` or `1`).
                 * @return First partial derivative value.
                 */
                double eval_df( double x0, double x1, size_t wrt ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_df( c, 2, wrt );
                }

                /**
                 * @brief Evaluates the first partial derivative of a 2-D
                 *        property at unit-aware coordinates `(@p x0, @p x1)`.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param wrt Zero-based differentiation axis (`0` or `1`).
                 * @return First partial derivative value.
                 */
                double eval_df( const scalar_units_t& x0,
                                const scalar_units_t& x1, size_t wrt ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_df( c, 2, wrt );
                }

                /**
                 * @brief Evaluates the second partial derivative of a 2-D
                 *        property at `(@p x0, @p x1)`.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param wrt1 First differentiation axis (`0` or `1`).
                 * @param wrt2 Second differentiation axis (`0` or `1`).
                 * @return Second partial derivative value.
                 */
                double eval_ddf( double x0, double x1, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_ddf( c, 2, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second partial derivative of a 2-D
                 *        property at unit-aware coordinates `(@p x0, @p x1)`.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param wrt1 First differentiation axis (`0` or `1`).
                 * @param wrt2 Second differentiation axis (`0` or `1`).
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const scalar_units_t& x0,
                                 const scalar_units_t& x1, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_ddf( c, 2, wrt1, wrt2 );
                }

                // 3-D evaluation
                /**
                 * @brief Evaluates a 3-D property at `(@p x0, @p x1, @p x2)`.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param x2 Coordinate along axis 2.
                 * @return Evaluated property value.
                 */
                double eval_f( double x0, double x1, double x2 ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_f( c, 3 );
                }

                /**
                 * @brief Evaluates a 3-D property at unit-aware coordinates
                 *        `(@p x0, @p x1, @p x2)`.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param x2 Coordinate with units along axis 2.
                 * @return Evaluated property value.
                 */
                double eval_f( const scalar_units_t& x0,
                               const scalar_units_t& x1,
                               const scalar_units_t& x2 ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_f( c, 3 );
                }

                /**
                 * @brief Evaluates the first partial derivative of a 3-D
                 *        property at `(@p x0, @p x1, @p x2)`.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param x2 Coordinate along axis 2.
                 * @param wrt Zero-based differentiation axis (`0`, `1`, or `2`).
                 * @return First partial derivative value.
                 */
                double eval_df( double x0, double x1, double x2,
                                size_t wrt ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_df( c, 3, wrt );
                }

                /**
                 * @brief Evaluates the first partial derivative of a 3-D
                 *        property at unit-aware coordinates `(@p x0, @p x1, @p x2)`.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param x2 Coordinate with units along axis 2.
                 * @param wrt Zero-based differentiation axis (`0`, `1`, or `2`).
                 * @return First partial derivative value.
                 */
                double eval_df( const scalar_units_t& x0,
                                const scalar_units_t& x1,
                                const scalar_units_t& x2, size_t wrt ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_df( c, 3, wrt );
                }

                /**
                 * @brief Evaluates the second partial derivative of a 3-D
                 *        property at `(@p x0, @p x1, @p x2)`.
                 * @param x0 Coordinate along axis 0.
                 * @param x1 Coordinate along axis 1.
                 * @param x2 Coordinate along axis 2.
                 * @param wrt1 First differentiation axis (`0`, `1`, or `2`).
                 * @param wrt2 Second differentiation axis (`0`, `1`, or `2`).
                 * @return Second partial derivative value.
                 */
                double eval_ddf( double x0, double x1, double x2, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_ddf( c, 3, wrt1, wrt2 );
                }

                /**
                 * @brief Evaluates the second partial derivative of a 3-D
                 *        property at unit-aware coordinates `(@p x0, @p x1, @p x2)`.
                 * @param x0 Coordinate with units along axis 0.
                 * @param x1 Coordinate with units along axis 1.
                 * @param x2 Coordinate with units along axis 2.
                 * @param wrt1 First differentiation axis (`0`, `1`, or `2`).
                 * @param wrt2 Second differentiation axis (`0`, `1`, or `2`).
                 * @return Second partial derivative value.
                 */
                double eval_ddf( const scalar_units_t& x0,
                                 const scalar_units_t& x1,
                                 const scalar_units_t& x2, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_ddf( c, 3, wrt1, wrt2 );
                }

                // -------------------------------------------------------------
                // Atmosphere3D-style aliases forwarding to eval_f/df/ddf
                // -------------------------------------------------------------
                /**
                 * @brief Alias forwarding all arguments to `eval_f()`.
                 * @tparam Args Argument types forwarded to `eval_f`.
                 * @param args Coordinates passed to `eval_f`.
                 * @return Evaluated property value.
                 */
                template<typename... Args>
                double get( Args&&... args ) const {
                    return eval_f( std::forward<Args>( args )... );
                }

                /**
                 * @brief Alias forwarding all arguments to `eval_df()`.
                 * @tparam Args Argument types forwarded to `eval_df`.
                 * @param args Coordinates and differentiation axis passed to `eval_df`.
                 * @return First partial derivative value.
                 */
                template<typename... Args>
                double get_first_derivative( Args&&... args ) const {
                    return eval_df( std::forward<Args>( args )... );
                }

                /**
                 * @brief Alias forwarding all arguments to `eval_ddf()`.
                 * @tparam Args Argument types forwarded to `eval_ddf`.
                 * @param args Coordinates and differentiation axes passed to `eval_ddf`.
                 * @return Second partial derivative value.
                 */
                template<typename... Args>
                double get_second_derivative( Args&&... args ) const {
                    return eval_ddf( std::forward<Args>( args )... );
                }

            private:
                void _check_pointer() const {
                    if (!_ptr) {
                        throw std::logic_error(
                            "AtmosphericProperty: internal engine is null" );
                    }
                }

                double _to_axis_units( const scalar_units_t& v,
                                       size_t dim ) const {
                    _check_pointer();
                    auto u = _ptr->get_axis_units( dim );
                    return ( u != nullptr && v.has_units() ) ? v.get_as( u )
                                                             : v.get();
                }

                property_ptr_t _ptr;
        };

    }  // namespace atmos
}  // namespace NCPA

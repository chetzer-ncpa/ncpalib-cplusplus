/**
 * @file NCPA/atmosphere/AtmosphericPropertyBase.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 8, 2026
 * @version 1.1.0
 * @brief Abstract polymorphic base class for 0D-3D atmospheric properties.
 *
 * Defines `NCPA::atmos::AtmosphericPropertyBase`, the dimension-agnostic
 * interface implemented by built-in grid, scalar, and piecewise-stratified
 * properties, as well as user-defined procedural or on-the-fly file-backed
 * properties (such as streaming slices from large NetCDF/WRF datasets).
 * Inherits polymorphic cloning (`clone()` and `default_clone()`) from
 * `NCPA::CloneBase<AtmosphericPropertyBase>`.
 *
 * @code{.cpp}
 * // Example: custom analytic (grid-free) 1-D isothermal temperature property
 * class AnalyticTemp
 *     : public NCPA::Cloneable<AnalyticTemp,
 *                              NCPA::atmos::AtmosphericPropertyBase> {
 *   public:
 *     size_t dimensions() const override { return 1; }
 *     NCPA::atmos::units_ptr_t get_units() const override { return _u; }
 *     void convert_units( const NCPA::units::Unit& u ) override { ... }
 *     NCPA::atmos::units_ptr_t get_axis_units( size_t ) const override { return _zu; }
 *     void convert_axis_units( size_t, const NCPA::units::Unit& u ) override { ... }
 *     double eval_f( const double *c, size_t n ) const override { return _t0 - _lapse * c[0]; }
 *     double eval_df( const double *, size_t, size_t ) const override { return -_lapse; }
 *     double eval_ddf( const double *, size_t, size_t, size_t ) const override { return 0.0; }
 * };
 * @endcode
 */
#pragma once

#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/exceptions.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/units.hpp"

#include <cstddef>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace NCPA {
    namespace atmos {

        /**
         * @brief Abstract polymorphic base class for 0-D through 3-D
         *        atmospheric properties.
         *
         * Inherits polymorphic cloning (`clone()` and `default_clone()`) from
         * `NCPA::CloneBase<AtmosphericPropertyBase>`. Concrete subclasses
         * should inherit from
         * `NCPA::Cloneable<Derived, AtmosphericPropertyBase>` and implement
         * dimensionality/unit queries and conversions, and value/derivative
         * evaluation (`eval_f`, `eval_df`, `eval_ddf`). Grid-specific
         * operations (e.g., `size`, `axis`, `resample`, `set_interpolator`)
         * default to throwing `NCPA::NotImplementedError` so analytic or
         * streamed properties do not need to materialize grids.
         */
        class AtmosphericPropertyBase
            : public NCPA::CloneBase<AtmosphericPropertyBase> {
            public:
                /// @brief Virtual destructor.
                virtual ~AtmosphericPropertyBase() = default;

                // Dimensionality & units
                /**
                 * @brief Returns the number of independent coordinate
                 *        dimensions (0 for scalar, 1-3 for spatial fields).
                 * @return Property dimensionality.
                 */
                virtual size_t dimensions() const = 0;

                /**
                 * @brief Returns the physical units of the property values.
                 * @return Pointer to the value `Unit`, or `nullptr` if unitless.
                 */
                virtual units_ptr_t get_units() const = 0;

                /**
                 * @brief Converts the property values in-place to @p new_units.
                 * @param new_units Target value units.
                 */
                virtual void convert_units(
                    const NCPA::units::Unit& new_units )
                    = 0;

                /**
                 * @brief Converts the property values in-place using a unit
                 *        pointer.
                 * @param new_units Non-null pointer to the target value units.
                 * @throws NCPA::units::UnitsNotSet If @p new_units is null.
                 */
                void convert_units( const NCPA::units::Unit *new_units ) {
                    if (new_units == nullptr) {
                        throw NCPA::units::UnitsNotSet(
                            "convert_units: null unit pointer" );
                    }
                    this->convert_units( *new_units );
                }

                /**
                 * @brief Converts the property values in-place using a unit
                 *        string specification.
                 * @param new_units Unit string (e.g., `"K"`, `"degC"`, `"m/s"`).
                 */
                void convert_units( std::string_view new_units ) {
                    this->convert_units(
                        *NCPA::units::Units::from_string( new_units ) );
                }

                /**
                 * @brief Returns the physical units of coordinate axis @p dim.
                 * @param dim Zero-based axis index.
                 * @return Pointer to the axis `Unit`, or `nullptr` if unitless.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
                virtual units_ptr_t get_axis_units( size_t dim ) const = 0;

                /**
                 * @brief Converts coordinate axis @p dim in-place to
                 *        @p new_units.
                 * @param dim Zero-based axis index.
                 * @param new_units Target axis units.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
                virtual void convert_axis_units(
                    size_t dim, const NCPA::units::Unit& new_units )
                    = 0;

                /**
                 * @brief Converts coordinate axis @p dim in-place using a unit
                 *        pointer.
                 * @param dim Zero-based axis index.
                 * @param new_units Non-null pointer to the target axis units.
                 * @throws NCPA::units::UnitsNotSet If @p new_units is null.
                 * @throws std::out_of_range If @p dim is out of range.
                 */
                void convert_axis_units( size_t dim,
                                         const NCPA::units::Unit *new_units ) {
                    if (new_units == nullptr) {
                        throw NCPA::units::UnitsNotSet(
                            "convert_axis_units: null unit pointer" );
                    }
                    this->convert_axis_units( dim, *new_units );
                }

                /**
                 * @brief Converts coordinate axis @p dim in-place using a unit
                 *        string specification.
                 * @param dim Zero-based axis index.
                 * @param new_units Unit string (e.g., `"km"`, `"m"`).
                 * @throws std::out_of_range If @p dim is out of range.
                 */
                void convert_axis_units( size_t dim,
                                         std::string_view new_units ) {
                    this->convert_axis_units(
                        dim, *NCPA::units::Units::from_string( new_units ) );
                }

                // Core evaluation (matching Interpolator API semantics)
                /**
                 * @brief Evaluates the property value at the given coordinates.
                 * @param coords Pointer to @p ncoords coordinate values in the
                 *        property's current axis units (may be null when
                 *        `ncoords == 0`).
                 * @param ncoords Number of coordinates (must equal `dimensions()`).
                 * @return Evaluated property value in the property's current units.
                 * @throws std::invalid_argument If @p ncoords does not match `dimensions()`.
                 */
                virtual double eval_f( const double *coords,
                                       size_t ncoords ) const
                    = 0;

                /**
                 * @brief Evaluates the first partial derivative of the property
                 *        with respect to axis @p wrt.
                 * @param coords Pointer to @p ncoords coordinate values.
                 * @param ncoords Number of coordinates (must equal `dimensions()`).
                 * @param wrt Zero-based axis index to differentiate with respect to.
                 * @return First partial derivative value.
                 * @throws std::invalid_argument If @p ncoords does not match `dimensions()`.
                 * @throws std::out_of_range If @p wrt is out of range.
                 */
                virtual double eval_df( const double *coords, size_t ncoords,
                                        size_t wrt ) const
                    = 0;

                /**
                 * @brief Evaluates the second partial derivative of the
                 *        property with respect to axes @p wrt1 and @p wrt2.
                 * @param coords Pointer to @p ncoords coordinate values.
                 * @param ncoords Number of coordinates (must equal `dimensions()`).
                 * @param wrt1 First zero-based differentiation axis index.
                 * @param wrt2 Second zero-based differentiation axis index.
                 * @return Second partial derivative value.
                 * @throws std::invalid_argument If @p ncoords does not match `dimensions()`.
                 * @throws std::out_of_range If @p wrt1 or @p wrt2 is out of range.
                 */
                virtual double eval_ddf( const double *coords, size_t ncoords,
                                         size_t wrt1, size_t wrt2 ) const
                    = 0;

                // Optional grid / spline / domain operations (default to
                // NotImplementedError so procedural or streamed properties need
                // not materialize grids)
                /**
                 * @brief Returns the number of grid points along the specified
                 *        axis (optional; grid-backed properties only).
                 * @return Number of samples along the axis.
                 * @throws NCPA::NotImplementedError If unsupported by this property type.
                 */
                virtual size_t size( size_t /*dim*/ ) const {
                    throw NCPA::NotImplementedError(
                        "size() is not supported by this property type" );
                }

                /**
                 * @brief Returns the `[min, max]` coordinate bounds along the
                 *        specified axis (optional).
                 * @return Pair of `{min, max}` axis limits in current axis units.
                 * @throws NCPA::NotImplementedError If unsupported by this property type.
                 */
                virtual std::pair<double, double> axis_limits(
                    size_t /*dim*/ ) const {
                    throw NCPA::NotImplementedError(
                        "axis_limits() is not supported by this property "
                        "type" );
                }

                /**
                 * @brief Returns a copy of the coordinate axis vector with
                 *        units (optional).
                 * @return Coordinate axis vector and units.
                 * @throws NCPA::NotImplementedError If unsupported by this property type.
                 */
                virtual axis_units_t axis( size_t /*dim*/ ) const {
                    throw NCPA::NotImplementedError(
                        "axis() is not supported by this property type" );
                }

                /**
                 * @brief Sets the underlying interpolation algorithm (optional).
                 * @throws NCPA::NotImplementedError If unsupported by this property type.
                 */
                virtual void set_interpolator(
                    NCPA::interpolation::interpolator_type_t /*type*/ ) {
                    throw NCPA::NotImplementedError(
                        "set_interpolator() is not supported by this property "
                        "type" );
                }

                /**
                 * @brief Sets the extrapolation policy across all axes (optional).
                 * @throws NCPA::NotImplementedError If unsupported by this property type.
                 */
                virtual void set_extrapolator(
                    NCPA::interpolation::extrapolator_type /*type*/ ) {
                    throw NCPA::NotImplementedError(
                        "set_extrapolator() is not supported by this property "
                        "type" );
                }

                /**
                 * @brief Sets the extrapolation policy for a single axis (optional).
                 * @throws NCPA::NotImplementedError If unsupported by this property type.
                 */
                virtual void set_extrapolator(
                    size_t /*dim*/,
                    NCPA::interpolation::extrapolator_type /*type*/ ) {
                    throw NCPA::NotImplementedError(
                        "set_extrapolator() is not supported by this property "
                        "type" );
                }

                /**
                 * @brief Resamples the property onto a new coordinate vector
                 *        along the specified axis (optional).
                 * @throws NCPA::NotImplementedError If unsupported by this property type.
                 */
                virtual void resample( size_t /*dim*/,
                                       const axis_units_t& /*new_axis*/ ) {
                    throw NCPA::NotImplementedError(
                        "resample() is not supported by this property type" );
                }

                /**
                 * @brief Resamples the property onto a uniform grid spacing
                 *        along the specified axis (optional).
                 * @throws NCPA::NotImplementedError If unsupported by this property type.
                 */
                virtual void resample( size_t /*dim*/, double /*new_step*/ ) {
                    throw NCPA::NotImplementedError(
                        "resample() is not supported by this property type" );
                }

                /**
                 * @brief Returns whether strict bounds checking (disallowing
                 *        extrapolation) is enabled.
                 * @return `true` if strict mode is active, `false` otherwise.
                 */
                virtual bool strict() const { return _strict; }

                /**
                 * @brief Enables or disables strict bounds checking.
                 * @param tf `true` to forbid out-of-bounds extrapolation,
                 *        `false` to allow constant/configured extrapolation.
                 */
                virtual void set_strict( bool tf ) { _strict = tf; }

                /**
                 * @brief Returns true if two coordinate vectors refer to the
                 *        same underlying profile (e.g., within a stratified or
                 *        piecewise-stratified property). Defaults to checking
                 *        coordinate equality.
                 * @param coords1 Pointer to first coordinate vector.
                 * @param coords2 Pointer to second coordinate vector.
                 * @param ncoords Number of coordinates in each vector.
                 * @return `true` if the two coordinate points map to the same profile.
                 */
                virtual bool same( const double *coords1,
                                   const double *coords2,
                                   size_t ncoords ) const {
                    for (size_t i = 0; i < ncoords; ++i) {
                        if (coords1[ i ] != coords2[ i ]) {
                            return false;
                        }
                    }
                    return true;
                }

            protected:
                void _validate_axis( size_t dim ) const {
                    if (dim >= this->dimensions()) {
                        std::ostringstream oss;
                        oss << "Invalid axis index " << dim << " for "
                            << this->dimensions() << "-D property";
                        throw std::out_of_range( oss.str() );
                    }
                }

                void _validate_coord_count( size_t ncoords ) const {
                    if (ncoords != this->dimensions()) {
                        std::ostringstream oss;
                        oss << "Expected " << this->dimensions()
                            << " coordinate(s), got " << ncoords;
                        throw std::invalid_argument( oss.str() );
                    }
                }

                bool _strict = false;
        };

    }  // namespace atmos
}  // namespace NCPA

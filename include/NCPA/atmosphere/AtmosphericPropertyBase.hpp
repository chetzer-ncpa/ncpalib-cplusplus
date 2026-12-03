/**
 * @file AtmosphericPropertyBase.hpp
 * @brief Abstract polymorphic base class for 0D-3D atmospheric properties.
 *
 * Defines `NCPA::atmos::AtmosphericPropertyBase`, the dimension-agnostic
 * interface implemented by built-in grid, scalar, and piecewise-stratified
 * properties, as well as user-defined procedural or on-the-fly file-backed
 * properties (such as streaming slices from large NetCDF/WRF datasets).
 *
 * @code{.cpp}
 * // Example: custom analytic (grid-free) 1-D isothermal temperature property
 * class AnalyticTemp : public NCPA::atmos::AtmosphericPropertyBase {
 *   public:
 *     std::unique_ptr<AtmosphericPropertyBase> clone() const override {
 *         return std::make_unique<AnalyticTemp>( *this );
 *     }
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

        class AtmosphericPropertyBase {
            public:
                virtual ~AtmosphericPropertyBase() = default;

                virtual std::unique_ptr<AtmosphericPropertyBase> clone() const
                    = 0;

                // Dimensionality & units
                virtual size_t dimensions() const = 0;

                virtual units_ptr_t get_units() const = 0;

                virtual void convert_units(
                    const NCPA::units::Unit& new_units )
                    = 0;

                void convert_units( const NCPA::units::Unit *new_units ) {
                    if (new_units == nullptr) {
                        throw NCPA::units::UnitsNotSet(
                            "convert_units: null unit pointer" );
                    }
                    this->convert_units( *new_units );
                }

                void convert_units( std::string_view new_units ) {
                    this->convert_units(
                        *NCPA::units::Units::from_string( new_units ) );
                }

                virtual units_ptr_t get_axis_units( size_t dim ) const = 0;

                virtual void convert_axis_units(
                    size_t dim, const NCPA::units::Unit& new_units )
                    = 0;

                void convert_axis_units( size_t dim,
                                         const NCPA::units::Unit *new_units ) {
                    if (new_units == nullptr) {
                        throw NCPA::units::UnitsNotSet(
                            "convert_axis_units: null unit pointer" );
                    }
                    this->convert_axis_units( dim, *new_units );
                }

                void convert_axis_units( size_t dim,
                                         std::string_view new_units ) {
                    this->convert_axis_units(
                        dim, *NCPA::units::Units::from_string( new_units ) );
                }

                // Core evaluation (matching Interpolator API semantics)
                virtual double eval_f( const double *coords,
                                       size_t ncoords ) const
                    = 0;

                virtual double eval_df( const double *coords, size_t ncoords,
                                        size_t wrt ) const
                    = 0;

                virtual double eval_ddf( const double *coords, size_t ncoords,
                                         size_t wrt1, size_t wrt2 ) const
                    = 0;

                // Optional grid / spline / domain operations (default to
                // NotImplementedError so procedural or streamed properties need
                // not materialize grids)
                virtual size_t size( size_t /*dim*/ ) const {
                    throw NCPA::NotImplementedError(
                        "size() is not supported by this property type" );
                }

                virtual std::pair<double, double> axis_limits(
                    size_t /*dim*/ ) const {
                    throw NCPA::NotImplementedError(
                        "axis_limits() is not supported by this property "
                        "type" );
                }

                virtual axis_units_t axis( size_t /*dim*/ ) const {
                    throw NCPA::NotImplementedError(
                        "axis() is not supported by this property type" );
                }

                virtual void set_interpolator(
                    NCPA::interpolation::interpolator_type_t /*type*/ ) {
                    throw NCPA::NotImplementedError(
                        "set_interpolator() is not supported by this property "
                        "type" );
                }

                virtual void set_extrapolator(
                    NCPA::interpolation::extrapolator_type /*type*/ ) {
                    throw NCPA::NotImplementedError(
                        "set_extrapolator() is not supported by this property "
                        "type" );
                }

                virtual void set_extrapolator(
                    size_t /*dim*/,
                    NCPA::interpolation::extrapolator_type /*type*/ ) {
                    throw NCPA::NotImplementedError(
                        "set_extrapolator() is not supported by this property "
                        "type" );
                }

                virtual void resample( size_t /*dim*/,
                                       const axis_units_t& /*new_axis*/ ) {
                    throw NCPA::NotImplementedError(
                        "resample() is not supported by this property type" );
                }

                virtual void resample( size_t /*dim*/, double /*new_step*/ ) {
                    throw NCPA::NotImplementedError(
                        "resample() is not supported by this property type" );
                }

                virtual bool strict() const { return _strict; }

                virtual void set_strict( bool tf ) { _strict = tf; }

                /**
                 * @brief Returns true if two coordinate vectors refer to the
                 *        same underlying profile (e.g., within a stratified or
                 *        piecewise-stratified property). Defaults to checking
                 *        coordinate equality.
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

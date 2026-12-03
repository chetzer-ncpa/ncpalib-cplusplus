/**
 * @file AtmosphericProperty.hpp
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

        class AtmosphericProperty {
            public:
                AtmosphericProperty() = default;

                explicit AtmosphericProperty( property_ptr_t engine ) :
                    _ptr( std::move( engine ) ) {}

                // Convenience constructors for built-in 0D/1D/2D/3D properties
                explicit AtmosphericProperty( scalar_units_t value ) :
                    _ptr( std::make_unique<ScalarProperty>(
                        std::move( value ) ) ) {}

                AtmosphericProperty(
                    axis_units_t ax0, grid_units_t<1> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 1 ) ) :
                    _ptr( std::make_unique<GridProperty<1>>(
                        std::move( ax0 ), std::move( vals ), interp_type ) ) {}

                AtmosphericProperty(
                    axis_units_t ax0, const axis_units_t& vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 1 ) ) :
                    _ptr( std::make_unique<GridProperty<1>>(
                        std::move( ax0 ), vals, interp_type ) ) {}

                AtmosphericProperty(
                    axis_units_t ax0, axis_units_t ax1, grid_units_t<2> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 2 ) ) :
                    _ptr( std::make_unique<GridProperty<2>>(
                        std::move( ax0 ), std::move( ax1 ), std::move( vals ),
                        interp_type ) ) {}

                AtmosphericProperty(
                    axis_units_t ax0, axis_units_t ax1, axis_units_t ax2,
                    grid_units_t<3> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 3 ) ) :
                    _ptr( std::make_unique<GridProperty<3>>(
                        std::move( ax0 ), std::move( ax1 ), std::move( ax2 ),
                        std::move( vals ), interp_type ) ) {}

                AtmosphericProperty( const AtmosphericProperty& other ) :
                    _ptr( other._ptr ? other._ptr->clone() : nullptr ) {}

                AtmosphericProperty( AtmosphericProperty&& ) noexcept = default;

                ~AtmosphericProperty() = default;

                AtmosphericProperty& operator=( AtmosphericProperty other ) {
                    swap( *this, other );
                    return *this;
                }

                friend void swap( AtmosphericProperty& a,
                                  AtmosphericProperty& b ) noexcept {
                    using std::swap;
                    swap( a._ptr, b._ptr );
                }

                explicit operator bool() const noexcept {
                    return static_cast<bool>( _ptr );
                }

                AtmosphericPropertyBase *engine() noexcept {
                    return _ptr.get();
                }

                const AtmosphericPropertyBase *engine() const noexcept {
                    return _ptr.get();
                }

                // Metadata & units
                size_t dimensions() const {
                    _check_pointer();
                    return _ptr->dimensions();
                }

                units_ptr_t get_units() const {
                    _check_pointer();
                    return _ptr->get_units();
                }

                AtmosphericProperty& convert_units(
                    const NCPA::units::Unit& new_units ) {
                    _check_pointer();
                    _ptr->convert_units( new_units );
                    return *this;
                }

                AtmosphericProperty& convert_units(
                    const NCPA::units::Unit *new_units ) {
                    _check_pointer();
                    _ptr->convert_units( new_units );
                    return *this;
                }

                AtmosphericProperty& convert_units(
                    std::string_view new_units ) {
                    _check_pointer();
                    _ptr->convert_units( new_units );
                    return *this;
                }

                units_ptr_t get_axis_units( size_t dim ) const {
                    _check_pointer();
                    return _ptr->get_axis_units( dim );
                }

                AtmosphericProperty& convert_axis_units(
                    size_t dim, const NCPA::units::Unit& new_units ) {
                    _check_pointer();
                    _ptr->convert_axis_units( dim, new_units );
                    return *this;
                }

                AtmosphericProperty& convert_axis_units(
                    size_t dim, const NCPA::units::Unit *new_units ) {
                    _check_pointer();
                    _ptr->convert_axis_units( dim, new_units );
                    return *this;
                }

                AtmosphericProperty& convert_axis_units(
                    size_t dim, std::string_view new_units ) {
                    _check_pointer();
                    _ptr->convert_axis_units( dim, new_units );
                    return *this;
                }

                size_t size( size_t dim = 0 ) const {
                    _check_pointer();
                    return _ptr->size( dim );
                }

                std::pair<double, double> axis_limits( size_t dim = 0 ) const {
                    _check_pointer();
                    return _ptr->axis_limits( dim );
                }

                axis_units_t axis( size_t dim = 0 ) const {
                    _check_pointer();
                    return _ptr->axis( dim );
                }

                AtmosphericProperty& set_interpolator(
                    NCPA::interpolation::interpolator_type_t type ) {
                    _check_pointer();
                    _ptr->set_interpolator( type );
                    return *this;
                }

                AtmosphericProperty& set_extrapolator(
                    NCPA::interpolation::extrapolator_type type ) {
                    _check_pointer();
                    _ptr->set_extrapolator( type );
                    return *this;
                }

                AtmosphericProperty& set_extrapolator(
                    size_t dim, NCPA::interpolation::extrapolator_type type ) {
                    _check_pointer();
                    _ptr->set_extrapolator( dim, type );
                    return *this;
                }

                AtmosphericProperty& resample( size_t dim,
                                               const axis_units_t& new_axis ) {
                    _check_pointer();
                    _ptr->resample( dim, new_axis );
                    return *this;
                }

                AtmosphericProperty& resample( size_t dim, double new_step ) {
                    _check_pointer();
                    _ptr->resample( dim, new_step );
                    return *this;
                }

                bool strict() const {
                    _check_pointer();
                    return _ptr->strict();
                }

                AtmosphericProperty& set_strict( bool tf ) {
                    _check_pointer();
                    _ptr->set_strict( tf );
                    return *this;
                }

                bool same( const double *coords1, const double *coords2,
                           size_t ncoords ) const {
                    _check_pointer();
                    return _ptr->same( coords1, coords2, ncoords );
                }

                // -------------------------------------------------------------
                // Primary Interpolator-style evaluation API (eval_f/df/ddf)
                // -------------------------------------------------------------

                // Pointer / vector forms
                double eval_f( const double *coords, size_t ncoords ) const {
                    _check_pointer();
                    return _ptr->eval_f( coords, ncoords );
                }

                double eval_f( const std::vector<double>& coords ) const {
                    return eval_f( coords.data(), coords.size() );
                }

                double eval_df( const double *coords, size_t ncoords,
                                size_t wrt ) const {
                    _check_pointer();
                    return _ptr->eval_df( coords, ncoords, wrt );
                }

                double eval_df( const std::vector<double>& coords,
                                size_t wrt ) const {
                    return eval_df( coords.data(), coords.size(), wrt );
                }

                double eval_ddf( const double *coords, size_t ncoords,
                                 size_t wrt1, size_t wrt2 ) const {
                    _check_pointer();
                    return _ptr->eval_ddf( coords, ncoords, wrt1, wrt2 );
                }

                double eval_ddf( const std::vector<double>& coords, size_t wrt1,
                                 size_t wrt2 ) const {
                    return eval_ddf( coords.data(), coords.size(), wrt1, wrt2 );
                }

                // 0-D evaluation
                double eval_f() const { return eval_f( nullptr, 0 ); }

                // 1-D evaluation
                double eval_f( double x0 ) const {
                    return eval_f( &x0, 1 );
                }

                double eval_f( const scalar_units_t& x0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_f( &c0, 1 );
                }

                double eval_df( double x0, size_t wrt = 0 ) const {
                    return eval_df( &x0, 1, wrt );
                }

                double eval_df( const scalar_units_t& x0,
                                size_t wrt = 0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_df( &c0, 1, wrt );
                }

                double eval_ddf( double x0, size_t wrt1 = 0,
                                 size_t wrt2 = 0 ) const {
                    return eval_ddf( &x0, 1, wrt1, wrt2 );
                }

                double eval_ddf( const scalar_units_t& x0, size_t wrt1 = 0,
                                 size_t wrt2 = 0 ) const {
                    double c0 = _to_axis_units( x0, 0 );
                    return eval_ddf( &c0, 1, wrt1, wrt2 );
                }

                // 2-D evaluation
                double eval_f( double x0, double x1 ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_f( c, 2 );
                }

                double eval_f( const scalar_units_t& x0,
                               const scalar_units_t& x1 ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_f( c, 2 );
                }

                double eval_df( double x0, double x1, size_t wrt ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_df( c, 2, wrt );
                }

                double eval_df( const scalar_units_t& x0,
                                const scalar_units_t& x1, size_t wrt ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_df( c, 2, wrt );
                }

                double eval_ddf( double x0, double x1, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 2 ] = { x0, x1 };
                    return eval_ddf( c, 2, wrt1, wrt2 );
                }

                double eval_ddf( const scalar_units_t& x0,
                                 const scalar_units_t& x1, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 2 ]
                        = { _to_axis_units( x0, 0 ), _to_axis_units( x1, 1 ) };
                    return eval_ddf( c, 2, wrt1, wrt2 );
                }

                // 3-D evaluation
                double eval_f( double x0, double x1, double x2 ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_f( c, 3 );
                }

                double eval_f( const scalar_units_t& x0,
                               const scalar_units_t& x1,
                               const scalar_units_t& x2 ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_f( c, 3 );
                }

                double eval_df( double x0, double x1, double x2,
                                size_t wrt ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_df( c, 3, wrt );
                }

                double eval_df( const scalar_units_t& x0,
                                const scalar_units_t& x1,
                                const scalar_units_t& x2, size_t wrt ) const {
                    const double c[ 3 ] = { _to_axis_units( x0, 0 ),
                                            _to_axis_units( x1, 1 ),
                                            _to_axis_units( x2, 2 ) };
                    return eval_df( c, 3, wrt );
                }

                double eval_ddf( double x0, double x1, double x2, size_t wrt1,
                                 size_t wrt2 ) const {
                    const double c[ 3 ] = { x0, x1, x2 };
                    return eval_ddf( c, 3, wrt1, wrt2 );
                }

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

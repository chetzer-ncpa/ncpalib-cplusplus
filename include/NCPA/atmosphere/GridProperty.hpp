/**
 * @file GridProperty.hpp
 * @brief N-dimensional (1D, 2D, or 3D) interpolated atmospheric property with
 *        per-axis and value units.
 *
 * `NCPA::atmos::GridProperty<N>` unifies 1-D, 2-D, and 3-D gridded atmospheric
 * fields into a single template backed by `NCPA::units::WithUnits`,
 * `std::vector<double>` axes, `NCPA::arrays::SmartArray<N, double>` values,
 * and `NCPA::interpolation::Interpolator<double>`.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere/GridProperty.hpp"
 *
 * using namespace NCPA::atmos;
 * using NCPA::arrays::SmartArray;
 *
 * axis_units_t z( { 0.0, 1.0, 2.0, 3.0 }, "km" );
 * axis_units_t t( { 288.0, 281.5, 275.0, 268.5 }, "K" );
 *
 * GridProperty<1> temp( z, t );
 * temp.convert_axis_units( 0, "m" );
 * double coord  = 500.0;
 * double t_500m = temp.eval_f( &coord, 1 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/AtmosphericPropertyBase.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/units.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace NCPA {
    namespace atmos {

        template<size_t N>
        class GridProperty : public AtmosphericPropertyBase {
            static_assert( N >= 1 && N <= 3,
                           "GridProperty dimensionality N must be 1, 2, or 3" );

            public:
                GridProperty() :
                    _interp_type( default_interpolator_type( N ) ) {
                    _extrap_types.fill(
                        NCPA::interpolation::extrapolator_type::CONSTANT );
                }

                explicit GridProperty(
                    NCPA::interpolation::interpolator_type_t interp_type ) :
                    _interp_type( interp_type ) {
                    _validate_interp_type( interp_type );
                    _extrap_types.fill(
                        NCPA::interpolation::extrapolator_type::CONSTANT );
                }

                // 1-D convenience constructor
                template<size_t M = N, std::enable_if_t<M == 1, int> = 0>
                GridProperty(
                    axis_units_t ax0, grid_units_t<1> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 1 ) ) :
                    _axes { std::move( ax0 ) },
                    _values( std::move( vals ) ),
                    _interp_type( interp_type ) {
                    _validate_interp_type( interp_type );
                    _validate_shapes();
                    _extrap_types.fill(
                        NCPA::interpolation::extrapolator_type::CONSTANT );
                }

                // 1-D convenience constructor from axis_units_t values
                template<size_t M = N, std::enable_if_t<M == 1, int> = 0>
                GridProperty(
                    axis_units_t ax0, const axis_units_t& vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 1 ) ) :
                    _axes { std::move( ax0 ) },
                    _values( _make_1d_grid( vals.get() ), vals.get_units(),
                             vals.strict() ),
                    _interp_type( interp_type ) {
                    _validate_interp_type( interp_type );
                    _validate_shapes();
                    _extrap_types.fill(
                        NCPA::interpolation::extrapolator_type::CONSTANT );
                }

                // 2-D convenience constructor
                template<size_t M = N, std::enable_if_t<M == 2, int> = 0>
                GridProperty(
                    axis_units_t ax0, axis_units_t ax1, grid_units_t<2> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 2 ) ) :
                    _axes { std::move( ax0 ), std::move( ax1 ) },
                    _values( std::move( vals ) ),
                    _interp_type( interp_type ) {
                    _validate_interp_type( interp_type );
                    _validate_shapes();
                    _extrap_types.fill(
                        NCPA::interpolation::extrapolator_type::CONSTANT );
                }

                // 3-D convenience constructor
                template<size_t M = N, std::enable_if_t<M == 3, int> = 0>
                GridProperty(
                    axis_units_t ax0, axis_units_t ax1, axis_units_t ax2,
                    grid_units_t<3> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( 3 ) ) :
                    _axes { std::move( ax0 ), std::move( ax1 ),
                            std::move( ax2 ) },
                    _values( std::move( vals ) ),
                    _interp_type( interp_type ) {
                    _validate_interp_type( interp_type );
                    _validate_shapes();
                    _extrap_types.fill(
                        NCPA::interpolation::extrapolator_type::CONSTANT );
                }

                // Generic array-of-axes constructor
                GridProperty(
                    std::array<axis_units_t, N> axes, grid_units_t<N> vals,
                    NCPA::interpolation::interpolator_type_t interp_type
                    = default_interpolator_type( N ) ) :
                    _axes( std::move( axes ) ),
                    _values( std::move( vals ) ),
                    _interp_type( interp_type ) {
                    _validate_interp_type( interp_type );
                    _validate_shapes();
                    _extrap_types.fill(
                        NCPA::interpolation::extrapolator_type::CONSTANT );
                }

                GridProperty( const GridProperty& other ) :
                    AtmosphericPropertyBase( other ),
                    _axes( other._axes ),
                    _values( other._values ),
                    _interp_type( other._interp_type ),
                    _extrap_types( other._extrap_types ),
                    _dirty( true ) {}

                GridProperty( GridProperty&& ) noexcept = default;

                GridProperty& operator=( GridProperty other ) {
                    swap( *this, other );
                    return *this;
                }

                friend void swap( GridProperty& a, GridProperty& b ) noexcept {
                    using std::swap;
                    swap( a._strict, b._strict );
                    swap( a._axes, b._axes );
                    swap( a._values, b._values );
                    swap( a._interp_type, b._interp_type );
                    swap( a._extrap_types, b._extrap_types );
                    swap( a._interp, b._interp );
                    swap( a._dirty, b._dirty );
                }

                std::unique_ptr<AtmosphericPropertyBase> clone()
                    const override {
                    return std::make_unique<GridProperty<N>>( *this );
                }

                size_t dimensions() const override { return N; }

                units_ptr_t get_units() const override {
                    return _values.get_units();
                }

                void convert_units(
                    const NCPA::units::Unit& new_units ) override {
                    _values.convert_units( new_units );
                    _dirty = true;
                }

                units_ptr_t get_axis_units( size_t dim ) const override {
                    _validate_axis( dim );
                    return _axes[ dim ].get_units();
                }

                void convert_axis_units(
                    size_t dim, const NCPA::units::Unit& new_units ) override {
                    _validate_axis( dim );
                    _axes[ dim ].convert_units( new_units );
                    _dirty = true;
                }

                size_t size( size_t dim ) const override {
                    _validate_axis( dim );
                    return _axes[ dim ].get().size();
                }

                std::pair<double, double> axis_limits(
                    size_t dim ) const override {
                    _validate_axis( dim );
                    const auto& ax = _axes[ dim ].get();
                    if (ax.empty()) {
                        throw std::logic_error(
                            "GridProperty::axis_limits: axis is empty" );
                    }
                    return { ax.front(), ax.back() };
                }

                axis_units_t axis( size_t dim ) const override {
                    _validate_axis( dim );
                    return _axes[ dim ];
                }

                const grid_units_t<N>& values() const noexcept {
                    return _values;
                }

                void set_interpolator(
                    NCPA::interpolation::interpolator_type_t type ) override {
                    _validate_interp_type( type );
                    _interp_type = type;
                    _dirty       = true;
                }

                NCPA::interpolation::interpolator_type_t interpolator_type()
                    const noexcept {
                    return _interp_type;
                }

                void set_extrapolator(
                    NCPA::interpolation::extrapolator_type type ) override {
                    _extrap_types.fill( type );
                    _strict = ( type
                                == NCPA::interpolation::extrapolator_type::
                                    FORBIDDEN );
                    if (!_dirty && _interp) {
                        _interp.set_extrapolator( type );
                    }
                }

                void set_extrapolator(
                    size_t dim,
                    NCPA::interpolation::extrapolator_type type ) override {
                    _validate_axis( dim );
                    _extrap_types[ dim ] = type;
                    if (!_dirty && _interp) {
                        _interp.set_extrapolator( dim, type );
                    }
                }

                void set_strict( bool tf ) override {
                    _strict = tf;
                    auto et = tf
                                ? NCPA::interpolation::extrapolator_type::
                                      FORBIDDEN
                                : NCPA::interpolation::extrapolator_type::
                                      CONSTANT;
                    _extrap_types.fill( et );
                    if (!_dirty && _interp) {
                        _interp.set_extrapolator( et );
                    }
                }

                double eval_f( const double *coords,
                               size_t ncoords ) const override {
                    _validate_coord_count( ncoords );
                    _ensure_ready();
                    if constexpr (N == 1) {
                        return _interp.eval_f( coords[ 0 ] );
                    } else if constexpr (N == 2) {
                        return _interp.eval_f( coords[ 0 ], coords[ 1 ] );
                    } else {
                        return _interp.eval_f( coords[ 0 ], coords[ 1 ],
                                               coords[ 2 ] );
                    }
                }

                double eval_df( const double *coords, size_t ncoords,
                                size_t wrt ) const override {
                    _validate_coord_count( ncoords );
                    _validate_axis( wrt );
                    _ensure_ready();
                    if constexpr (N == 1) {
                        return _interp.eval_df( coords[ 0 ], wrt );
                    } else if constexpr (N == 2) {
                        return _interp.eval_df( coords[ 0 ], coords[ 1 ], wrt );
                    } else {
                        return _interp.eval_df( coords[ 0 ], coords[ 1 ],
                                                coords[ 2 ], wrt );
                    }
                }

                double eval_ddf( const double *coords, size_t ncoords,
                                 size_t wrt1, size_t wrt2 ) const override {
                    _validate_coord_count( ncoords );
                    _validate_axis( wrt1 );
                    _validate_axis( wrt2 );
                    _ensure_ready();
                    if constexpr (N == 1) {
                        return _interp.eval_ddf( coords[ 0 ], wrt1, wrt2 );
                    } else if constexpr (N == 2) {
                        return _interp.eval_ddf( coords[ 0 ], coords[ 1 ], wrt1,
                                                 wrt2 );
                    } else {
                        return _interp.eval_ddf( coords[ 0 ], coords[ 1 ],
                                                 coords[ 2 ], wrt1, wrt2 );
                    }
                }

                void resample( size_t dim,
                               const axis_units_t& new_axis ) override {
                    _validate_axis( dim );
                    if (new_axis.get().empty()) {
                        throw std::invalid_argument(
                            "GridProperty::resample: new axis is empty" );
                    }
                    _ensure_ready();

                    // Convert query points into the CURRENT axis units before
                    // evaluating the old spline so units always match.
                    axis_units_t query_axis = new_axis;
                    if (_axes[ dim ].has_units() && query_axis.has_units()) {
                        query_axis.convert_units( *_axes[ dim ].get_units() );
                    }
                    const auto& q = query_axis.get();

                    auto new_shape   = _values.get().shape();
                    new_shape[ dim ] = q.size();
                    NCPA::arrays::SmartArray<N, double> new_vals( new_shape );

                    if constexpr (N == 1) {
                        for (size_t i = 0; i < q.size(); ++i) {
                            new_vals.at( i ) = _interp.eval_f( q[ i ] );
                        }
                    } else if constexpr (N == 2) {
                        for (size_t i = 0; i < new_shape[ 0 ]; ++i) {
                            double x0 = ( dim == 0 ) ? q[ i ]
                                                     : _axes[ 0 ].get()[ i ];
                            for (size_t j = 0; j < new_shape[ 1 ]; ++j) {
                                double x1 = ( dim == 1 )
                                              ? q[ j ]
                                              : _axes[ 1 ].get()[ j ];
                                new_vals.at( i, j )
                                    = _interp.eval_f( x0, x1 );
                            }
                        }
                    } else {
                        for (size_t i = 0; i < new_shape[ 0 ]; ++i) {
                            double x0 = ( dim == 0 ) ? q[ i ]
                                                     : _axes[ 0 ].get()[ i ];
                            for (size_t j = 0; j < new_shape[ 1 ]; ++j) {
                                double x1 = ( dim == 1 )
                                              ? q[ j ]
                                              : _axes[ 1 ].get()[ j ];
                                for (size_t k = 0; k < new_shape[ 2 ]; ++k) {
                                    double x2 = ( dim == 2 )
                                                  ? q[ k ]
                                                  : _axes[ 2 ].get()[ k ];
                                    new_vals.at( i, j, k )
                                        = _interp.eval_f( x0, x1, x2 );
                                }
                            }
                        }
                    }

                    // Keep stored axis in original units if new_axis was
                    // unitless; otherwise adopt new_axis (preserving its units)
                    if (!new_axis.has_units() && _axes[ dim ].has_units()) {
                        _axes[ dim ] = axis_units_t( new_axis.get(),
                                                     _axes[ dim ].get_units(),
                                                     _axes[ dim ].strict() );
                    } else {
                        _axes[ dim ] = new_axis;
                    }
                    _values.set( std::move( new_vals ) );
                    _dirty = true;
                }

                void resample( size_t dim, double new_step ) override {
                    _validate_axis( dim );
                    if (new_step <= 0.0) {
                        throw std::invalid_argument(
                            "GridProperty::resample: step must be positive" );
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
                                         _axes[ dim ].get_units(),
                                         _axes[ dim ].strict() );
                    this->resample( dim, new_ax );
                }

            private:
                static NCPA::arrays::SmartArray<1, double> _make_1d_grid(
                    const std::vector<double>& v ) {
                    NCPA::arrays::SmartArray<1, double> arr( v.size() );
                    arr = v;
                    return arr;
                }
                void _validate_interp_type(
                    NCPA::interpolation::interpolator_type_t type ) const {
                    if (NCPA::interpolation::dimensions( type ) != N) {
                        std::ostringstream oss;
                        oss << "GridProperty<" << N
                            << ">: interpolator type has dimensionality "
                            << NCPA::interpolation::dimensions( type );
                        throw std::invalid_argument( oss.str() );
                    }
                }

                void _validate_shapes() const {
                    const auto shape = _values.get().shape();
                    for (size_t d = 0; d < N; ++d) {
                        if (_axes[ d ].get().size() != shape[ d ]) {
                            std::ostringstream oss;
                            oss << "GridProperty<" << N << ">: axis " << d
                                << " length (" << _axes[ d ].get().size()
                                << ") does not match values shape ("
                                << shape[ d ] << ")";
                            throw std::invalid_argument( oss.str() );
                        }
                    }
                }

                void _ensure_ready() const {
                    if (!_dirty && _interp) {
                        return;
                    }
                    _interp
                        = NCPA::interpolation::Interpolator<double>( _interp_type );
                    if constexpr (N == 1) {
                        _interp.fill( _axes[ 0 ].get(), _values.get() );
                    } else if constexpr (N == 2) {
                        _interp.fill( _axes[ 0 ].get(), _axes[ 1 ].get(),
                                      _values.get() );
                    } else {
                        _interp.fill( _axes[ 0 ].get(), _axes[ 1 ].get(),
                                      _axes[ 2 ].get(), _values.get() );
                    }
                    for (size_t d = 0; d < N; ++d) {
                        _interp.set_extrapolator( d, _extrap_types[ d ] );
                    }
                    _interp.ready();
                    _dirty = false;
                }

                std::array<axis_units_t, N> _axes;
                grid_units_t<N> _values;
                NCPA::interpolation::interpolator_type_t _interp_type;
                std::array<NCPA::interpolation::extrapolator_type, N>
                    _extrap_types;
                mutable NCPA::interpolation::Interpolator<double> _interp;
                mutable bool _dirty = true;
        };

    }  // namespace atmos
}  // namespace NCPA

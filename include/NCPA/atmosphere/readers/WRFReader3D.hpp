/**
 * @file NCPA/atmosphere/readers/WRFReader3D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 8, 2026
 * @version 1.0.0
 * @brief `Configurable` reader for 3-D WRF NetCDF atmospheric output files.
 *
 * Defines `NCPA::atmos::WRFVariable<N>` for loading and destaggering
 * NetCDF variables from Weather Research and Forecasting (WRF) model output,
 * and `NCPA::atmos::WRFReader3D` for converting WRF geopotential, pressure,
 * potential temperature, wind, and coordinate fields onto a uniform-altitude
 * 3-D `NCPA::atmos::Atmosphere` with axes `("lon", "lat", "z")`.
 *
 * Registered configuration parameters:
 * - `"filename"` (`std::string`): Path to the 3-D WRF NetCDF file.
 * - `"dz"` (`double`, default `-1.0` m): Uniform vertical output spacing
 *   (negative values auto-detect the minimum bottom-level grid spacing).
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere/readers/WRFReader3D.hpp"
 *
 * #if NCPA_ENABLE_NETCDF
 * NCPA::atmos::WRFReader3D reader( "wrfout_d01.nc" );
 * reader.set_parameter( "dz", 100.0, NCPA::units::METERS );
 * NCPA::atmos::Atmosphere atm = reader.read();
 * double t = atm.eval_f( "T", -89.5, 34.4, 1000.0 );
 * #endif
 * @endcode
 */
#pragma once

#include "NCPA/extern.hpp"
#if NCPA_ENABLE_NETCDF
#  include "NCPA/arrays.hpp"
#  include "NCPA/atmosphere/Atmosphere.hpp"
#  include "NCPA/atmosphere/calculations.hpp"
#  include "NCPA/atmosphere/declarations.hpp"
#  include "NCPA/atmosphere/readers/AtmosphereReaderBase.hpp"
#  include "NCPA/atmosphere/readers/wrf_variables.hpp"
#  include "NCPA/strings.hpp"
#  include "NCPA/units.hpp"

#  include <algorithm>
#  include <cmath>
#  include <cstddef>
#  include <functional>
#  include <memory>
#  include <netcdf>
#  include <sstream>
#  include <stdexcept>
#  include <string>
#  include <string_view>
#  include <unordered_map>
#  include <utility>
#  include <vector>

namespace NCPA {
    namespace atmos {

        /**
         * @brief Helper container for reading and destaggering an `N`-D
         *        variable from a WRF NetCDF dataset.
         *
         * Handles the leading singleton `Time` dimension present in WRF
         * output files, records any staggered spatial dimension (ending in
         * `"_stag"`), parses the NetCDF `"units"` attribute when recognized
         * by `NCPA::units::Units` (falling back to `nullptr` otherwise), and
         * supports midpoint destaggering along the staggered axis.
         *
         * @tparam N Number of spatial dimensions (excluding `Time`).
         */
        template<size_t N>
        class WRFVariable {
            public:
                /// @brief Underlying `N`-D array storage type.
                using grid_base       = NCPA::arrays::SmartArray<N, double>;
                /// @brief Unit-tagged `N`-D grid type.
                using grid_type       = NCPA::units::WithUnits<grid_base>;
                /// @brief Fixed-size shape array type for `N` dimensions.
                using grid_shape_type = typename grid_base::shape_type;

                /**
                 * @brief Constructs a `WRFVariable` handle for a named NetCDF
                 *        variable.
                 * @param name NetCDF variable name (e.g., `"PH"`, `"T"`,
                 *        `"XLAT"`).
                 */
                explicit WRFVariable( std::string_view name ) :
                    _name { name } {}

                /**
                 * @brief Reads the variable data, spatial shape, stagger
                 *        index, and optional units from an open NetCDF file.
                 * @param ncfile Open `netCDF::NcFile` containing the variable.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If the variable does not exist in
                 *         @p ncfile.
                 * @throws std::invalid_argument If `Time` has 0 or more than
                 *         1 slice, or if the number of spatial dimensions does
                 *         not equal @p N.
                 */
                WRFVariable& read( const netCDF::NcFile& ncfile ) {
                    _stagger_index        = -1;
                    netCDF::NcVar block   = ncfile.getVar( _name );
                    if (block.isNull()) {
                        throw std::out_of_range( "No data in file for varname "
                                                 + _name );
                    }

                    std::vector<netCDF::NcDim> ncdims = block.getDims();
                    size_t n                          = 0;
                    grid_shape_type shape {};
                    for (const auto& dim : ncdims) {
                        if (dim.getName() == "Time") {
                            if (dim.getSize() == 0) {
                                throw std::invalid_argument(
                                    "Empty Time dimension not supported" );
                            }
                            if (dim.getSize() > 1) {
                                throw std::invalid_argument(
                                    "Multiple times not supported" );
                            }
                        } else {
                            if (n >= N) {
                                throw std::invalid_argument(
                                    "WRFVariable::read(): variable '" + _name
                                    + "' has more than " + std::to_string( N )
                                    + " spatial dimensions" );
                            }
                            shape[ n ] = dim.getSize();
                            if (NCPA::strings::ends_with( dim.getName(),
                                                          "_stag" )) {
                                _stagger_index = static_cast<int>( n );
                            }
                            ++n;
                        }
                    }
                    if (n != N) {
                        throw std::invalid_argument(
                            "WRFVariable::read(): variable '" + _name
                            + "' expected " + std::to_string( N )
                            + " spatial dimensions, got "
                            + std::to_string( n ) );
                    }
                    _data.get().resize( shape );
                    if (_data.get().size() > 0) {
                        block.getVar( std::addressof( *_data.get().begin() ) );
                    }

                    std::string units_str;
                    auto units_attr = block.getAtt( "units" );
                    if (!units_attr.isNull()) {
                        units_attr.getValues( units_str );
                        try {
                            _data.set_units(
                                NCPA::units::Units::from_string( units_str ) );
                        } catch (const std::out_of_range&) {
                            _data.set_units( nullptr );
                        }
                    } else {
                        _data.set_units( nullptr );
                    }
                    return *this;
                }

                /**
                 * @brief Releases the underlying array storage and resets
                 *        stagger metadata.
                 * @return Reference to `*this`.
                 */
                WRFVariable& clear() {
                    _data.get().clear();
                    _stagger_index = -1;
                    return *this;
                }

                /**
                 * @brief Destaggers the variable in place by averaging
                 *        adjacent grid points along the staggered dimension.
                 *
                 * If the variable is not staggered (`_stagger_index < 0`),
                 * this method is a no-op.
                 *
                 * @return Reference to `*this`.
                 * @throws std::out_of_range If the staggered dimension has
                 *         fewer than 2 elements.
                 */
                WRFVariable& destagger() {
                    if (_stagger_index < 0) {
                        return *this;
                    }
                    const size_t dim = static_cast<size_t>( _stagger_index );
                    auto shape       = _data.get().shape();
                    if (shape[ dim ] < 2) {
                        throw std::out_of_range(
                            "Can't destagger a zero or singleton dimension" );
                    }
                    shape[ dim ]--;
                    const grid_base& in = _data.get();
                    grid_base out( shape );
                    NCPA::arrays::Odometer<grid_shape_type> odometer( shape );
                    grid_shape_type inds {}, stag_inds {};
                    while (odometer) {
                        inds      = odometer.tap();
                        stag_inds = inds;
                        stag_inds[ dim ]++;
                        out.at( inds )
                            = 0.5 * ( in.at( stag_inds ) + in.at( inds ) );
                    }
                    std::swap( _data.get(), out );
                    _stagger_index = -1;
                    return *this;
                }

                /**
                 * @brief Returns the NetCDF variable name.
                 * @return Variable name string.
                 */
                std::string name() const { return _name; }

                /**
                 * @brief Returns the current spatial shape of the variable.
                 * @return Fixed-size array of dimension extents.
                 */
                grid_shape_type shape() const { return _data.get().shape(); }

                /**
                 * @brief Returns a const reference to the unit-tagged grid
                 *        data.
                 * @return Const reference to the stored `grid_type`.
                 */
                const grid_type& data() const { return _data; }

            private:
                std::string _name  = "";
                int _stagger_index = -1;
                grid_type _data;
        };

        /**
         * @brief `Configurable` reader for 3-D WRF NetCDF atmospheric output
         *        files.
         *
         * Registers the `"filename"` and `"dz"` parameters, reads and
         * destaggers WRF geopotential (`PH`, `PHB`), pressure (`P`, `PB`),
         * potential temperature perturbation (`T`), horizontal wind (`U`, `V`),
         * and latitude/longitude (`XLAT`, `XLONG`) fields, vertically
         * interpolates all profiles onto a uniform altitude grid, derives
         * density (`RHO`) via `tp2d()`, and returns a 3-D `Atmosphere` with
         * axes `("lon", "lat", "z")`.
         */
        class WRFReader3D
            : public NCPA::Cloneable<WRFReader3D, abstract_atmosphere_reader> {
            public:
                /// @brief Unit-tagged `N`-D grid type used for WRF fields.
                template<size_t N>
                using grid_type = typename WRFVariable<N>::grid_type;

                /// @brief Fixed-size shape array type for `N`-D WRF fields.
                template<size_t N>
                using grid_shape_type =
                    typename WRFVariable<N>::grid_shape_type;

                using abstract_atmosphere_reader::read;

                /**
                 * @brief Default constructor registering `"filename"` and
                 *        `"dz"` configuration parameters.
                 */
                WRFReader3D() {
                    this->add_parameter(
                        NCPA::config::Parameter( "filename", std::string {} )
                            .set_description(
                                "Path to 3-D WRF NetCDF atmosphere file" ) );
                    this->add_parameter(
                        NCPA::config::Parameter( "dz", -1.0,
                                                 NCPA::units::METERS )
                            .set_description(
                                "Vertical output grid spacing (< 0 to "
                                "auto-detect minimum bottom-level spacing)" ) );
                }

                /**
                 * @brief Constructs a 3-D WRF reader pre-configured with a
                 *        file path and optional vertical spacing.
                 * @param filename Path to the 3-D WRF NetCDF file.
                 * @param dz Vertical output grid spacing (negative to
                 *        auto-detect).
                 * @param dz_units Physical units for @p dz (defaults to
                 *        `NCPA::units::METERS`).
                 */
                explicit WRFReader3D(
                    const std::string& filename, double dz = -1.0,
                    const NCPA::units::Unit *dz_units = &NCPA::units::METERS ) :
                    WRFReader3D() {
                    this->set_parameter( "filename", filename );
                    this->set_parameter( "dz", dz, dz_units );
                }

                /**
                 * @brief Reads a 3-D `Atmosphere` from the configured WRF
                 *        NetCDF `"filename"` and resamples vertically using
                 *        `"dz"`.
                 * @return Populated 3-D `Atmosphere` with axes
                 *         `("lon", "lat", "z")` and properties `"P"`, `"T"`,
                 *         `"U"`, `"V"`, and `"RHO"`.
                 * @throws std::invalid_argument If `"filename"` is empty,
                 *         `"dz"` is zero, or grid dimensions are invalid.
                 * @throws std::runtime_error If vertical altitude bounds are
                 *         non-increasing or NetCDF reading fails.
                 */
                Atmosphere read() const override {
                    const std::string filename
                        = this->get_parameter<std::string>( "filename" );
                    if (filename.empty()) {
                        throw std::invalid_argument(
                            "WRFReader3D::read(): 'filename' parameter is "
                            "empty" );
                    }

                    Atmosphere wrfatmos( { "lon", "lat", "z" } );

                    netCDF::NcFile ncfile( filename.c_str(),
                                           netCDF::NcFile::read );

                    WRFVariable<3> wrfPH( WRF::varname_ph );
                    WRFVariable<3> wrfPHB( WRF::varname_phb );
                    WRFVariable<3> wrfP( WRF::varname_p );
                    WRFVariable<3> wrfPB( WRF::varname_pb );
                    WRFVariable<3> wrfT( WRF::varname_t );
                    WRFVariable<3> wrfU( WRF::varname_u );
                    WRFVariable<3> wrfV( WRF::varname_v );
                    WRFVariable<2> wrfXLAT( WRF::varname_xlat );
                    WRFVariable<2> wrfXLONG( WRF::varname_xlong );

                    grid_type<3> Z, P, T, U, V;

                    // calculate Z from PH and PHB
                    wrfPH.read( ncfile ).destagger();
                    wrfPHB.read( ncfile ).destagger();
                    Z = _compute_z( wrfPH, wrfPHB );
                    wrfPH.clear();
                    wrfPHB.clear();

                    // calculate P from P and PB
                    wrfP.read( ncfile ).destagger();
                    wrfPB.read( ncfile ).destagger();
                    P = _compute_p( wrfP, wrfPB );
                    wrfP.clear();
                    wrfPB.clear();

                    // calculate T from T and precomputed P
                    wrfT.read( ncfile ).destagger();
                    T = _compute_t( wrfT, P );
                    wrfT.clear();

                    // extract U and V
                    wrfU.read( ncfile ).destagger();
                    wrfV.read( ncfile ).destagger();
                    U = _compute_u( wrfU );
                    V = _compute_v( wrfV );
                    wrfU.clear();
                    wrfV.clear();

                    wrfXLAT.read( ncfile );
                    wrfXLONG.read( ncfile );

                    // interpolating:
                    // Have: Z(k,j,i), LAT(j,i), LON(j,i), X(k,j,i)
                    // Want: Z'(k'), LAT'(j), LON'(i), X'(i,j,k')
                    // first compute Z'
                    const size_t nx = U.get().dim( 2 );
                    const size_t ny = U.get().dim( 1 );
                    const size_t nz = U.get().dim( 0 );
                    if (nz < 2) {
                        throw std::invalid_argument(
                            "WRFReader3D::read(): at least 2 vertical levels "
                            "are required" );
                    }
                    NCPA::units::WithUnits<double> dz
                        = this->get_parameter_with_units<double>( "dz" );
                    if (dz.get() == 0.0) {
                        throw std::invalid_argument(
                            "WRFReader3D::read(): 'dz' parameter must be "
                            "non-zero" );
                    }
                    if (dz.get() < 0.0) {
                        // find smallest bottom-level dz
                        std::vector<double> dz_vec( nx * ny );
                        auto Z1 = Z.get().slice( 0, 1 );
                        auto Z0 = Z.get().slice( 0, 0 );
                        std::transform( Z1.begin(), Z1.end(), Z0.begin(),
                                        dz_vec.begin(), std::minus<>() );
                        const double min_dz = NCPA::math::min( dz_vec );
                        if (min_dz <= 0.0) {
                            throw std::runtime_error(
                                "WRFReader3D::read(): computed non-positive "
                                "vertical spacing from Z" );
                        }
                        dz.set( min_dz, NCPA::units::METERS );
                    } else if (dz.has_units()) {
                        dz.convert_units( NCPA::units::METERS );
                    } else {
                        dz.set_units( NCPA::units::METERS );
                    }

                    const double zfloor
                        = NCPA::math::max( Z.get().slice( 0, 0 ) );
                    const double zceil
                        = NCPA::math::min( Z.get().slice( 0, nz - 1 ) );
                    if (zceil <= zfloor) {
                        throw std::runtime_error(
                            "WRFReader3D::read(): common vertical domain is "
                            "empty (zceil <= zfloor)" );
                    }

                    const double dz_val = dz.get();
                    NCPA::units::WithUnits<std::vector<double>> Zprime;
                    Zprime.get().reserve(
                        static_cast<size_t>( ( zceil - zfloor ) / dz_val )
                        + 2 );
                    Zprime.set_units( NCPA::units::METERS );
                    Zprime.get().emplace_back( zfloor );
                    while (Zprime.get().back() + dz_val <= zceil) {
                        Zprime.get().emplace_back( Zprime.get().back()
                                                   + dz_val );
                    }
                    const size_t nzprime = Zprime.get().size();

                    // get LAT' and LON'. For now assume Mercator projection
                    NCPA::units::WithUnits<std::vector<double>> LATprime,
                        LONprime;
                    LATprime.set_units( NCPA::units::HAVERSINE_DEGREES );
                    LONprime.set_units( NCPA::units::HAVERSINE_DEGREES );
                    LATprime.get().resize( ny );
                    LONprime.get().resize( nx );
                    for (size_t i = 0; i < nx; ++i) {
                        LONprime.get().at( i )
                            = wrfXLONG.data().get().at( 0, i );
                    }
                    for (size_t j = 0; j < ny; ++j) {
                        LATprime.get().at( j )
                            = wrfXLAT.data().get().at( j, 0 );
                    }

                    // vertically interpolate to Zprime
                    grid_type<3> Pprime, Tprime, Uprime, Vprime;
                    Pprime.set_units( P.get_units() )
                        .get()
                        .resize( nx, ny, nzprime );
                    Tprime.set_units( T.get_units() )
                        .get()
                        .resize( nx, ny, nzprime );
                    Uprime.set_units( U.get_units() )
                        .get()
                        .resize( nx, ny, nzprime );
                    Vprime.set_units( V.get_units() )
                        .get()
                        .resize( nx, ny, nzprime );

                    const auto interp_1d = default_interpolator_type( 1 );
                    const auto interp_3d = default_interpolator_type( 3 );

                    auto Pspline
                        = NCPA::interpolation::NewInterpolatorFactory::build<
                            double>( interp_1d );
                    auto Tspline
                        = NCPA::interpolation::NewInterpolatorFactory::build<
                            double>( interp_1d );
                    auto Uspline
                        = NCPA::interpolation::NewInterpolatorFactory::build<
                            double>( interp_1d );
                    auto Vspline
                        = NCPA::interpolation::NewInterpolatorFactory::build<
                            double>( interp_1d );

                    for (size_t i = 0; i < nx; ++i) {
                        for (size_t j = 0; j < ny; ++j) {
                            auto z_col = Z.get().slice( 2, i ).slice( 1, j );
                            Pspline->fill(
                                z_col, P.get().slice( 2, i ).slice( 1, j ) );
                            Tspline->fill(
                                z_col, T.get().slice( 2, i ).slice( 1, j ) );
                            Uspline->fill(
                                z_col, U.get().slice( 2, i ).slice( 1, j ) );
                            Vspline->fill(
                                z_col, V.get().slice( 2, i ).slice( 1, j ) );
                            Pspline->ready();
                            Tspline->ready();
                            Uspline->ready();
                            Vspline->ready();
                            for (size_t k = 0; k < nzprime; ++k) {
                                const double zk = Zprime.get().at( k );
                                Pprime.get().at( i, j, k )
                                    = Pspline->eval_f( zk );
                                Tprime.get().at( i, j, k )
                                    = Tspline->eval_f( zk );
                                Uprime.get().at( i, j, k )
                                    = Uspline->eval_f( zk );
                                Vprime.get().at( i, j, k )
                                    = Vspline->eval_f( zk );
                            }
                        }
                    }
                    grid_type<3> RHOprime = tp2d( Tprime, Pprime );

                    wrfatmos.set_axis( 0, LONprime );
                    wrfatmos.set_axis( 1, LATprime );
                    wrfatmos.set_axis( 2, Zprime );
                    wrfatmos.add_property(
                        "P", AtmosphericProperty( LONprime, LATprime, Zprime,
                                                  std::move( Pprime ),
                                                  interp_3d ) );
                    wrfatmos.add_property(
                        "T", AtmosphericProperty( LONprime, LATprime, Zprime,
                                                  std::move( Tprime ),
                                                  interp_3d ) );
                    wrfatmos.add_property(
                        "U", AtmosphericProperty( LONprime, LATprime, Zprime,
                                                  std::move( Uprime ),
                                                  interp_3d ) );
                    wrfatmos.add_property(
                        "V", AtmosphericProperty( LONprime, LATprime, Zprime,
                                                  std::move( Vprime ),
                                                  interp_3d ) );
                    wrfatmos.add_property(
                        "RHO", AtmosphericProperty( LONprime, LATprime, Zprime,
                                                    std::move( RHOprime ),
                                                    interp_3d ) );

                    return wrfatmos;
                }

            private:
                static grid_type<3> _compute_z( const WRFVariable<3>& PH,
                                                const WRFVariable<3>& PHB ) {
                    if (PH.shape() != PHB.shape()) {
                        throw std::invalid_argument(
                            "PH and PHB are different shapes" );
                    }
                    grid_type<3> Z;
                    Z.get().reshape( PH.shape() );
                    auto z_it   = Z.get().begin();
                    auto ph_it  = PH.data().begin();
                    auto phb_it = PHB.data().begin();
                    constexpr double g = 9.81;
                    while (ph_it != PH.data().end()) {
                        *( z_it++ ) = ( *( ph_it++ ) + *( phb_it++ ) ) / g;
                    }
                    Z.set_units( &NCPA::units::METERS );
                    return Z;
                }

                static grid_type<3> _compute_p( const WRFVariable<3>& P,
                                                const WRFVariable<3>& PB ) {
                    if (P.shape() != PB.shape()) {
                        throw std::invalid_argument(
                            "P and PB sizes do not match" );
                    }
                    grid_type<3> p_out;
                    p_out.get().reshape( P.shape() );
                    std::transform( P.data().begin(), P.data().end(),
                                    PB.data().begin(), p_out.get().begin(),
                                    std::plus<>() );
                    p_out.set_units( P.data().has_units()
                                         ? P.data().get_units()
                                         : &NCPA::units::PASCALS );
                    return p_out;
                }

                static grid_type<3> _compute_t( const WRFVariable<3>& wrfT,
                                                const grid_type<3>& P ) {
                    if (wrfT.shape() != P.get().shape()) {
                        throw std::invalid_argument(
                            "T and P shapes do not match" );
                    }
                    constexpr double kappa = 0.2854;
                    constexpr double p0    = 1.0e5;

                    // Convert to Pa if not already in Pa
                    const bool already_pa
                        = ( P.has_units()
                            && P.get_units()->equals( NCPA::units::PASCALS ) );
                    grid_type<3> P_pa_storage;
                    const grid_type<3>& P_pa
                        = already_pa ? P
                                     : ( P_pa_storage
                                         = P.as( NCPA::units::PASCALS ) );

                    grid_type<3> T;
                    T.get().reshape( P_pa.get().shape() );
                    T.set_units( NCPA::units::KELVIN );
                    NCPA::arrays::Odometer<grid_shape_type<3>> odom(
                        T.get().shape() );
                    while (odom) {
                        auto inds = odom.tap();
                        T.get().at( inds )
                            = ( wrfT.data().get().at( inds ) + 300.0 )
                            * std::pow( P_pa.get().at( inds ) / p0, kappa );
                    }
                    return T;
                }

                static grid_type<3> _compute_t( const WRFVariable<3>& wrfT,
                                                const WRFVariable<3>& wrfP,
                                                const WRFVariable<3>& wrfPB ) {
                    return _compute_t( wrfT, _compute_p( wrfP, wrfPB ) );
                }

                static grid_type<3> _compute_u( const WRFVariable<3>& wrfU ) {
                    return wrfU.data();
                }

                static grid_type<3> _compute_v( const WRFVariable<3>& wrfV ) {
                    return wrfV.data();
                }
        };
    }  // namespace atmos
}  // namespace NCPA
#endif

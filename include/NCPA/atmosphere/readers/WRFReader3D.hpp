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
#  include <fstream>
#  include <istream>
#  include <memory>
#  include <netcdf>
#  include <sstream>
#  include <stdexcept>
#  include <string>
#  include <string_view>
#  include <unordered_map>
#  include <vector>

namespace NCPA {
    namespace atmos {
        using namespace netCDF;
        using namespace NCPA::interpolation;
        using NCPA::arrays::SmartArray;
        using NCPA::units::WithUnits;

        template<size_t N>
        using grid_base = SmartArray<N, double>;

        template<size_t N>
        using grid_type = WithUnits<grid_base<N>>;

        template<size_t N>
        using grid_shape_type = grid_base<N>::shape_type;

        struct WRFDimension {
            std::string name;
            size_t size;
        };

        template<size_t N>
        class WRFVariable {
            public:
                WRFVariable( std::string name ) : _name{name} {}

                void read( const NcFile& ncfile ) {
                    NcVar block = ncfile.getVar( _name );
                    if (block.isNull()) {
                        throw std::out_of_range( "No data in file for varname "
                                                 + _name );
                    }

                    std::vector<NcDim> ncdims = block.getDims();
                    int n = 0;
                    grid_shape_type<N> shape;
                    for (auto& dim : ncdims) {
                        if (dim.getName() == "Time") {
                            if (dim.getSize() > 1) {
                                throw std::invalid_argument("Multiple times not supported");
                            }
                        } else {
                            // _dimensions[n].name = dim.getName();
                            // _dimensions[n].size = dim.getSize();
                            shape[n] = dim.getSize();
                        }
                        ++n;
                    }
                    _data.resize( shape );
                    block.getVar( _data.get().data() );

                    std::string units_str;
                    auto units_attr = block.getAtt("units");
                    if (!units_attr.isNull()) {
                        units_attr.getValues( units_str );
                        _data.set_units( NCPA::units::Units::from_string( units_str ) );
                    } else {
                        _data.set_units( nullptr );
                    }
                }

                void destagger() {
                    if (_stagger_index < 0) return;
                    size_t dim = _stagger_index;
                    auto shape = _data.shape();
                    if (shape[dim] < 2) {
                        throw std::out_of_range( "Can't destagger a zero or singleton dimension");
                    }
                    shape[ dim ]--;
                    grid_base<N> out( shape );
                    NCPA::arrays::Odometer<grid_shape_type<N>> odometer( shape );
                    grid_shape_type<N> inds, stag_inds;
                    while (odometer) {
                        inds      = odometer.tap();
                        stag_inds = inds;
                        stag_inds[ dim ]++;
                        out( inds ) = 0.5 * ( in( stag_inds ) + in( inds ) );
                    }
                    // _dimensions[dim].size--;
                    std::swap( _data, out );
                }

                std::string name() const { return _name; }
                grid_shape_type<N> shape() const { return _data.get().shape(); }
                // std::array<WRFDimension,N> dimensions() const { return _dimensions; }


                private:
                std::string _name = "";
                // std::array<WRFDimension,N> _dimensions;
                int _stagger_index = -1;
                grid_type<N> _data;
        };

        /**
         * @brief `Configurable` reader for 3-D WRF NetCDF atmospheric
         *        profile files.
         *
         * Registers the `"filename"` and optional `"header_filename"`
         * parameters and produces a 1-D `Atmosphere` whose axis label matches
         * the column-1 header key (typically `"Z"`).
         */
        class WRFReader3D : public abstract_atmosphere_reader {
            public:
                // constructors etc
                using abstract_atmosphere_reader::read;
                using dimension_map
                    = std::unordered_map<std::string_view, size_t>;

                Atmosphere read() const override {
                    const std::string filename
                        = this->get_parameter<std::string>( "filename" );
                    if (filename.empty()) {
                        throw std::invalid_argument(
                            "NCPAPropReader1D::read(): 'filename' parameter "
                            "is "
                            "empty" );
                    }

                    Atmosphere wrfatmos( { "lon", "lat", "z" } );

                    WithUnits<std::vector<double>> zvec
                        = this->get_parameter_with_units<std::vector<double>>(
                            "z" );

                    NcFile ncfile( filename.data(), NcFile::read );

                    // read dimensions
                    dimension_map dimsizes;
                    for (auto& dim : ncfile.getDims()) {
                        for (auto _dim : _dimensions) {
                            if (dim.first == _dim) {
                                dimsizes[ _dim ] = dim.second.getSize();
                            }
                        }
                    }

                    // read lat and lon values
                    grid_base<2> XLAT = _read_data_block<2>(
                        ncfile, std::string( WRF::varname_xlat ), dimsizes );
                    grid_base<2> XLONG = _read_data_block<2>(
                        ncfile, std::string( WRF::varname_xlong ), dimsizes );
                    

                    // calculate Z from PH and PHB
                    std::vector<NcDim> ncdims
                        = ncfile.getVar( std::string( WRF::varname_ph ) )
                              .getDims();
                    size_t ph_z_dim = _dimension_number( ncdims, 'z' );

                    grid_type<3> Z = _compute_z( ncfile, dimsizes );
                    size_t nz_orig = Z.get().dim( ph_z_dim );
                    WithUnits<std::vector<double>> z_orig(
                        std::vector<double>( nz_orig ), Z.get_units() );
                    std::vector<size_t> inds( Z.get().rank(), 0 );
                    for (auto i = 0; i < nz_orig; ++i) {
                        inds[ ph_z_dim ]     = i;
                        z_orig.get().at( i ) = Z.get().at( inds );
                    }

                    // pressure
                    grid_type<3> P, T, U, V, RHO;
                    {
                        ncdims = ncfile.getVar( std::string( WRF::varname_p ) )
                                     .getDims();
                        // WithUnits<SmartVector<double>> Pwrf
                        //     = _compute_p( ncfile, dimsizes );
                        P      = _interpolate_to_z(
                            _compute_p( ncfile, dimsizes ),
                            _dimension_number( ncdims, 'x' ),
                            _dimension_number( ncdims, 'y' ),
                            _dimension_number( ncdims, 'z' ), z_orig.get(),
                            zvec.get() );
                    }

                    // temperature
                    {
                        ncdims = ncfile.getVar( std::string( WRF::varname_t ) )
                                     .getDims();
                        // WithUnits<SmartVector<double>> Twrf
                        //     = _compute_t( ncfile, dimsizes, P );
                        T      = _interpolate_to_z(
                            _compute_t( ncfile, dimsizes, P ),
                            _dimension_number( ncdims, 'x' ),
                            _dimension_number( ncdims, 'y' ),
                            _dimension_number( ncdims, 'z' ), z_orig.get(),
                            zvec.get() );
                    }

                    // U winds
                    {
                        ncdims = ncfile.getVar( std::string( WRF::varname_u ) )
                                     .getDims();
                        // WithUnits<SmartVector<double>> Uwrf
                        //     = _compute_u( ncfile, dimsizes );
                        U      = _interpolate_to_z(
                            _compute_u( ncfile, dimsizes ),
                            _dimension_number( ncdims, 'x' ),
                            _dimension_number( ncdims, 'y' ),
                            _dimension_number( ncdims, 'z' ), z_orig.get(),
                            zvec.get() );
                    }

                    // V winds
                    {
                        ncdims = ncfile.getVar( std::string( WRF::varname_v ) )
                                     .getDims();
                        // WithUnits<SmartVector<double>> Vwrf
                        //     = _compute_v( ncfile, dimsizes );
                        V      = _interpolate_to_z(
                            _compute_v( ncfile, dimsizes ),
                            _dimension_number( ncdims, 'x' ),
                            _dimension_number( ncdims, 'y' ),
                            _dimension_number( ncdims, 'z' ), z_orig.get(),
                            zvec.get() );
                    }

                    RHO = tp2d( T, P );
                }

            private:
                // NcFile _ncfile;
                // std::vector<std::string_view> _dimensions,
                //     _staggered_dimensions;

                

                

                static grid_type<3> _interpolate_to_z(
                    const grid_type<3>& param, size_t x_axis, size_t y_axis,
                    size_t z_axis, const std::vector<double>& z_in,
                    const std::vector<double>& z_out ) {
                    grid_shape_type<3> shape    = param.get().shape();
                    grid_shape_type<3> newshape = shape;
                    newshape.at( z_axis )       = z_out.size();
                    grid_type<3> interpolated;
                    interpolated.get().resize( newshape );
                    interpolated.set_units( param.get_units() );

                    // start looping
                    size_t nx = shape.at( x_axis );
                    size_t ny = shape.at( y_axis );
                    std::vector<size_t> out_inds( shape.size(), 0 );

                    auto spline = NewInterpolatorFactory::build<double>(
                        interpolator_type_t::LANL_CUBIC );
                    spline->set_extrapolator( extrapolator_type::CONSTANT );
                    spline->init( z_in.size() );
                    for (size_t i = 0; i < nx; ++i) {
                        for (size_t j = 0; j < ny; ++j) {
                            auto paramview = param.get()
                                                 .slice( nx, i )
                                                 .slice( ny, j )
                                                 .flatten();
                            if (paramview.size() != z_in.size()) {
                                throw std::invalid_argument(
                                    "Input Z and parameter lengths do not "
                                    "match" );
                            }

                            spline->fill( z_in, paramview );
                            spline->ready();
                            out_inds[ x_axis ] = i;
                            out_inds[ y_axis ] = j;
                            for (size_t k = 0; k < z_out.size(); ++k) {
                                out_inds[ z_axis ] = k;
                                interpolated.get().at( out_inds )
                                    = spline->eval_f( z_out[ k ] );
                            }
                        }
                    }
                    return interpolated;
                }

                static grid_type<3> _compute_t( const NcFile& ncfile,
                                                const dimension_map& dimsizes,
                                                grid_type<3>& p ) {
                    // should already be in Pa but just in case
                    p.convert_units( NCPA::units::PASCALS );

                    // should already be in K but just in case
                    grid_type<3> Tpt = _read_svwu(
                        ncfile, std::string( WRF::varname_t ), dimsizes );
                    Tpt.convert_units( NCPA::units::KELVIN );

                    double kappa = 0.2854;
                    double p0    = 1.0e5;
                    grid_type<3> T;
                    T.get().resize( Tpt.get().shape() );
                    T.set_units( NCPA::units::KELVIN );
                    NCPA::arrays::Odometer<grid_shape_type<3>> odom(
                        Tpt.get().shape() );
                    while (odom) {
                        auto inds = odom.tap();
                        T.get().at( inds )
                            = ( Tpt.get().at( inds ) + 300.0 )
                            * std::pow( p.get().at( inds ) / p0, kappa );
                    }
                    return T;
                }

                static grid_type<3> _compute_p(
                    const NcFile& ncfile, const dimension_map& dimsizes ) {
                    // P and PB don't need destaggering
                    grid_type<3> p = _read_svwu(
                        ncfile, std::string( WRF::varname_p ), dimsizes );
                    grid_type<3> pb = _read_svwu(
                        ncfile, std::string( WRF::varname_pb ), dimsizes );
                    if (p.get().shape() != pb.get().shape()) {
                        throw std::invalid_argument(
                            "P and PB sizes do not match" );
                    }
                    std::transform( p.get().begin(), p.get().end(),
                                    pb.get().begin(), p.get().begin(),
                                    std::plus<>() );
                    return p;
                }

                static grid_type<3> _compute_u(
                    const NcFile& ncfile, const dimension_map& dimsizes ) {
                    return _read_svwu<3>(
                        ncfile, std::string( WRF::varname_u ), dimsizes,
                        _dimension_number(
                            ncfile.getVar( std::string( WRF::varname_u ) )
                                .getDims(),
                            'x' ) );
                }

                static grid_type<3> _compute_v(
                    const NcFile& ncfile, const dimension_map& dimsizes ) {
                    return _read_svwu<3>(
                        ncfile, std::string( WRF::varname_v ), dimsizes,
                        _dimension_number(
                            ncfile.getVar( std::string( WRF::varname_v ) )
                                .getDims(),
                            'y' ) );
                }

                static grid_type<3> _compute_z(
                    const NcFile& ncfile, const dimension_map& dimsizes ) {
                    grid_base<3> ph = _destagger<3>(
                        _read_data_block<3>(
                            ncfile, std::string( WRF::varname_ph ), dimsizes ),
                        _dimension_number(
                            ncfile.getVar( std::string( WRF::varname_ph ) )
                                .getDims(),
                            'z' ) );
                    grid_base<3> phb = _destagger<3>(
                        _read_data_block<3>( ncfile,
                                             std::string( WRF::varname_phb ),
                                             dimsizes ),
                        _dimension_number(
                            ncfile.getVar( std::string( WRF::varname_phb ) )
                                .getDims(),
                            'z' ) );
                    if (ph.shape() != phb.shape()) {
                        throw std::invalid_argument(
                            "PH and PHB sizes do not match" );
                    }

                    grid_type<3> Z;
                    Z.get().resize( ph.shape() );
                    auto z_it   = Z.get().begin();
                    auto ph_it  = ph.begin();
                    auto phb_it = phb.begin();
                    double g    = 9.81;
                    while (ph_it != ph.end()) {
                        *( z_it++ ) = ( *( ph_it++ ) + *( phb_it++ ) ) / g;
                    }
                    Z.set_units( &NCPA::units::METERS );
                }

                template<size_t N>
                static grid_base<N> _destagger( const grid_base<N>& in,
                                                size_t dim ) {
                    auto shape = in.shape();
                    shape[ dim ]--;
                    grid_base<N> out( shape );
                    NCPA::arrays::Odometer odometer( shape );
                    std::vector<size_t> inds, stag_inds;
                    while (odometer) {
                        inds      = odometer.tap();
                        stag_inds = inds;
                        stag_inds[ dim ]++;
                        out( inds ) = 0.5 * ( in( stag_inds ) + in( inds ) );
                    }
                    return out;
                }

                static size_t _dimension_number(
                    const std::vector<NcDim>& dims, char axis ) {
                    std::string ax, ax_stag;
                    switch (axis) {
                        case 'x':
                        case 'X':
                            ax      = WRF::dimname_x;
                            ax_stag = WRF::dimname_x_staggered;
                            break;
                        case 'y':
                        case 'Y':
                            ax      = WRF::dimname_y;
                            ax_stag = WRF::dimname_y_staggered;
                            break;
                        case 'z':
                        case 'Z':
                            ax      = WRF::dimname_z;
                            ax_stag = WRF::dimname_z_staggered;
                            break;
                        default:
                            throw std::out_of_range( "Unrecognized dimension "
                                                     + axis );
                    }
                    for (size_t i = 0; i < dims.size(); ++i) {
                        if (dims.at( i ).getName() == ax
                            || dims.at( i ).getName() == ax_stag) {
                            return i;
                        }
                    }
                    throw std::out_of_range( "Axes " + ax + " and " + ax_stag
                                             + " not found in dimensions" );
                }

                static const NCPA::units::Unit *_get_units(
                    const NcFile& ncfile, std::string_view varname ) {
                    auto attrset = ncfile.getAtts( std::string( varname ) );
                    if (attrset.empty()) {
                        return nullptr;
                    } else {
                        std::string units_name;
                        attrset.begin()->getValues( units_name );
                        return NCPA::units::Units::from_string( units_name );
                    }
                }

                void _init_dimensions() {
                    _dimensions = std::vector<std::string_view> {
                        WRF::dimname_x,           WRF::dimname_y,
                        WRF::dimname_z,           WRF::dimname_x_staggered,
                        WRF::dimname_y_staggered, WRF::dimname_z_staggered
                    };
                    _staggered_dimensions = std::vector<std::string_view> {
                        WRF::dimname_x_staggered, WRF::dimname_y_staggered,
                        WRF::dimname_z_staggered
                    };
                }

                static grid_type<3> _read_svwu(
                    const NcFile& ncfile, const std::string& varname,
                    const std::unordered_map<std::string_view, size_t>&
                        dimensions ) {
                    return grid_type<3>(
                        _read_data_block<3>( ncfile, varname, dimensions ),
                        _get_units( ncfile, varname ) );
                }

                template<size_t N>
                static grid_type<N> _read_svwu(
                    const NcFile& ncfile, const std::string& varname,
                    const std::unordered_map<std::string_view, size_t>&
                        dimensions,
                    size_t staggerdim ) {
                    return grid_type<N>(
                        _destagger<N>(
                            _read_data_block( ncfile, varname, dimensions ),
                            staggerdim ),
                        _get_units( ncfile, varname ) );
                }

                template<size_t N>
                static grid_base<N> _read_data_block(
                    const NcFile& ncfile, const std::string& varname,
                    const std::unordered_map<std::string_view, size_t>&
                        dimensions ) {
                    NcVar block = ncfile.getVar( varname.data() );
                    if (block.isNull()) {
                        throw std::out_of_range( "No data in file for varname "
                                                 + varname );
                    }
                    grid_shape_type<N> dims;
                    std::vector<NcDim> ncdims = block.getDims();
                    size_t curdim             = 0;
                    for (auto& dim : block.getDims()) {
                        if (dim.getName() == "Time") {
                            if (dim.getSize() > 1) {
                                throw std::invalid_argument(
                                    "Multiple Time values unsupported" );
                            }
                        } else {
                            dims[ curdim ] = dimensions.at( dim.getName() );
                        }
                        ++curdim;
                    }

                    grid_base<N> data( dims );
                    block.getVar( data.data() );
                    return data;
                }
        };
    }  // namespace atmos
}  // namespace NCPA
#endif

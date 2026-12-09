#include "NCPA/atmosphere/readers/WRFReader3D.hpp"
#include "NCPA/gtest.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <sstream>
#include <string>
#include <vector>

#if NCPA_ENABLE_NETCDF

using namespace NCPA::atmos;

namespace {

    // Creates a synthetic non-square (nx=4, ny=3, nz=5) WRF-formatted NetCDF
    // file with staggered PH/PHB/U/V, standard WRF unit strings ("m2 s-2",
    // "Pa", "K", "m s-1", "degree_north", "degree_east"), and analytic fields
    // so interpolated outputs can be checked against exact values.
    std::string write_synthetic_wrf_file( const std::string& path ) {
        constexpr size_t nx = 4;
        constexpr size_t ny = 3;
        constexpr size_t nz = 5;
        constexpr double g  = 9.81;

        netCDF::NcFile nc( path, netCDF::NcFile::replace );
        auto d_time   = nc.addDim( "Time", 1 );
        auto d_z      = nc.addDim( "bottom_top", nz );
        auto d_z_stag = nc.addDim( "bottom_top_stag", nz + 1 );
        auto d_y      = nc.addDim( "south_north", ny );
        auto d_y_stag = nc.addDim( "south_north_stag", ny + 1 );
        auto d_x      = nc.addDim( "west_east", nx );
        auto d_x_stag = nc.addDim( "west_east_stag", nx + 1 );

        // PH and PHB (staggered in Z): z_stag(k) = 500 * k -> destaggered z(k) = 500 * (k + 0.5)
        // Z = (PH + PHB) / g, split 10% PH + 90% PHB
        std::vector<double> ph_vals( ( nz + 1 ) * ny * nx );
        std::vector<double> phb_vals( ( nz + 1 ) * ny * nx );
        for (size_t k = 0; k <= nz; ++k) {
            const double z_stag = 500.0 * static_cast<double>( k );
            for (size_t j = 0; j < ny; ++j) {
                for (size_t i = 0; i < nx; ++i) {
                    const size_t idx = ( k * ny + j ) * nx + i;
                    ph_vals[ idx ]   = 0.1 * g * z_stag;
                    phb_vals[ idx ]  = 0.9 * g * z_stag;
                }
            }
        }
        auto v_ph = nc.addVar( "PH", netCDF::ncDouble,
                               { d_time, d_z_stag, d_y, d_x } );
        v_ph.putAtt( "units", "m2 s-2" );  // intentionally unknown to Units
        v_ph.putVar( ph_vals.data() );

        auto v_phb = nc.addVar( "PHB", netCDF::ncDouble,
                                { d_time, d_z_stag, d_y, d_x } );
        v_phb.putAtt( "units", "m2 s-2" );
        v_phb.putVar( phb_vals.data() );

        // P and PB (unstaggered): P_total = 100000 - 10 * z (Pa), linear in z
        std::vector<double> p_vals( nz * ny * nx );
        std::vector<double> pb_vals( nz * ny * nx );
        std::vector<double> t_vals( nz * ny * nx );
        constexpr double kappa = 0.2854;
        constexpr double p0    = 1.0e5;
        for (size_t k = 0; k < nz; ++k) {
            const double z = 500.0 * ( static_cast<double>( k ) + 0.5 );
            for (size_t j = 0; j < ny; ++j) {
                for (size_t i = 0; i < nx; ++i) {
                    const size_t idx = ( k * ny + j ) * nx + i;
                    const double p_tot = 100000.0 - 10.0 * z;
                    p_vals[ idx ]      = 1000.0;
                    pb_vals[ idx ]     = p_tot - 1000.0;
                    // Choose perturbation potential temperature so physical T = 290 K everywhere
                    const double theta = 290.0 / std::pow( p_tot / p0, kappa );
                    t_vals[ idx ]      = theta - 300.0;
                }
            }
        }
        auto v_p = nc.addVar( "P", netCDF::ncDouble,
                              { d_time, d_z, d_y, d_x } );
        v_p.putAtt( "units", "Pa" );
        v_p.putVar( p_vals.data() );

        auto v_pb = nc.addVar( "PB", netCDF::ncDouble,
                               { d_time, d_z, d_y, d_x } );
        v_pb.putAtt( "units", "Pa" );
        v_pb.putVar( pb_vals.data() );

        auto v_t = nc.addVar( "T", netCDF::ncDouble,
                              { d_time, d_z, d_y, d_x } );
        v_t.putAtt( "units", "K" );
        v_t.putVar( t_vals.data() );

        // U staggered in X: constant 12.5 m/s -> destaggered 12.5 m/s
        std::vector<double> u_vals( nz * ny * ( nx + 1 ), 12.5 );
        auto v_u = nc.addVar( "U", netCDF::ncDouble,
                              { d_time, d_z, d_y, d_x_stag } );
        v_u.putAtt( "units", "m s-1" );
        v_u.putVar( u_vals.data() );

        // V staggered in Y: constant -7.25 m/s -> destaggered -7.25 m/s
        std::vector<double> v_vals( nz * ( ny + 1 ) * nx, -7.25 );
        auto v_v = nc.addVar( "V", netCDF::ncDouble,
                              { d_time, d_z, d_y_stag, d_x } );
        v_v.putAtt( "units", "m s-1" );
        v_v.putVar( v_vals.data() );

        // XLAT (ny x nx) and XLONG (ny x nx)
        std::vector<double> xlat_vals( ny * nx );
        std::vector<double> xlong_vals( ny * nx );
        for (size_t j = 0; j < ny; ++j) {
            for (size_t i = 0; i < nx; ++i) {
                xlat_vals[ j * nx + i ]  = 34.0 + 0.5 * static_cast<double>( j );
                xlong_vals[ j * nx + i ] = -90.0 + 0.5 * static_cast<double>( i );
            }
        }
        auto v_lat = nc.addVar( "XLAT", netCDF::ncDouble,
                                { d_time, d_y, d_x } );
        v_lat.putAtt( "units", "degree_north" );
        v_lat.putVar( xlat_vals.data() );

        auto v_lon = nc.addVar( "XLONG", netCDF::ncDouble,
                                { d_time, d_y, d_x } );
        v_lon.putAtt( "units", "degree_east" );
        v_lon.putVar( xlong_vals.data() );

        return path;
    }

}  // namespace

class WRFReader3DTest : public ::testing::Test {
    protected:
        void SetUp() override {
            nc_path = "/tmp/ncpalib_test_wrf3d.nc";
            write_synthetic_wrf_file( nc_path );
        }

        void TearDown() override {
            std::error_code ec;
            std::filesystem::remove( nc_path, ec );
        }

        std::string nc_path;
};

TEST_F( WRFReader3DTest, ReadsSyntheticNonSquareWRFFileAndInterpolatesCorrectly ) {
    WRFReader3D reader( nc_path );
    Atmosphere atm = reader.read();

    EXPECT_EQ( atm.dimensions(), 3u );
    EXPECT_EQ( atm.axis_label( 0 ), "lon" );
    EXPECT_EQ( atm.axis_label( 1 ), "lat" );
    EXPECT_EQ( atm.axis_label( 2 ), "z" );

    // Non-square horizontal grid (nx=4, ny=3)
    EXPECT_EQ( atm.size( 0 ), 4u );
    EXPECT_EQ( atm.size( 1 ), 3u );
    // zfloor=250 m, zceil=2250 m, auto dz=500 m -> {250, 750, 1250, 1750, 2250}
    EXPECT_EQ( atm.size( 2 ), 5u );

    // Verify axis units are HAVERSINE_DEGREES for lon/lat and METERS for z
    ASSERT_NE( atm.get_axis_units( 0 ), nullptr );
    ASSERT_NE( atm.get_axis_units( 1 ), nullptr );
    ASSERT_NE( atm.get_axis_units( 2 ), nullptr );
    EXPECT_TRUE( atm.get_axis_units( 0 )->equals( NCPA::units::HAVERSINE_DEGREES ) );
    EXPECT_TRUE( atm.get_axis_units( 1 )->equals( NCPA::units::HAVERSINE_DEGREES ) );
    EXPECT_TRUE( atm.get_axis_units( 2 )->equals( NCPA::units::METERS ) );

    // Evaluate at an interior point: lon=-89.25, lat=34.5, z=1000.0 m
    const double expected_p = 100000.0 - 10.0 * 1000.0;
    const double expected_t = 290.0;
    const double expected_rho
        = expected_p / ( NCPA::atmos::constants::R() * expected_t );
    EXPECT_NEAR( atm.eval_f( "P", -89.25, 34.5, 1000.0 ), expected_p, 1e-4 );
    EXPECT_NEAR( atm.eval_f( "T", -89.25, 34.5, 1000.0 ), expected_t, 1e-4 );
    EXPECT_NEAR( atm.eval_f( "U", -89.25, 34.5, 1000.0 ), 12.5, 1e-6 );
    EXPECT_NEAR( atm.eval_f( "V", -89.25, 34.5, 1000.0 ), -7.25, 1e-6 );
    EXPECT_NEAR( atm.eval_f( "RHO", -89.25, 34.5, 1000.0 ), expected_rho,
                 1e-6 );
}

TEST_F( WRFReader3DTest, ExplicitDzWithKilometerUnitsWorks ) {
    WRFReader3D reader( nc_path, 0.25, &NCPA::units::KILOMETERS );
    Atmosphere atm = reader.read();
    // zfloor=250 m, zceil=2250 m, dz=250 m -> 9 levels
    EXPECT_EQ( atm.size( 2 ), 9u );
    EXPECT_NEAR( atm.eval_f( "T", -89.5, 34.25, 1500.0 ), 290.0, 1e-4 );
}

TEST_F( WRFReader3DTest, ValidationAndCloningWork ) {
    WRFReader3D empty_reader;
    EXPECT_THROW( (void)empty_reader.read(), std::invalid_argument );

    WRFReader3D zero_dz( nc_path, 0.0 );
    EXPECT_THROW( (void)zero_dz.read(), std::invalid_argument );

    std::istringstream iss( "not a netcdf file" );
    EXPECT_THROW( (void)empty_reader.read( iss ), NCPA::NotImplementedError );

    WRFReader3D configured( nc_path, 250.0 );
    auto copy = configured.clone();
    ASSERT_NE( copy, nullptr );
    EXPECT_EQ( copy->get_parameter<std::string>( "filename" ), nc_path );
    auto def = configured.default_clone();
    ASSERT_NE( def, nullptr );
    EXPECT_TRUE( def->get_parameter<std::string>( "filename" ).empty() );
}

#endif

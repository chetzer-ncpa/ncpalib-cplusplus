#include "NCPA/atmosphere.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/units.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

#include <gtest/gtest-spi.h>

using namespace testing;
using namespace std;
using namespace NCPA::atmos;
using namespace NCPA::units;
using namespace NCPA::arrays;

typedef double test_t;

#define _TEST_EQ_       EXPECT_DOUBLE_EQ
#define _TEST_ARRAY_EQ_ EXPECT_ARRAY_DOUBLE_EQ
#define _TEST_TITLE_    NCPAAtmosphereLibraryTest

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {  // define stuff here
            AtmosphereReader1D reader
                = AtmosphereFactory::build( reader_1d_t::NCPAPROP );
            test_atmos                  = reader.read( filename1d );
            AtmosphereReader2D reader2d = AtmosphereFactory::build(
                reader_2d_t::NCPAPROP_PIECEWISE_STRATIFIED );
            test_2datmos = reader2d.read( filename2d );


            first5[ "Z" ] = vector<double> { 0.0, 0.1, 0.2, 0.3, 0.4 };
            first5[ "T" ]
                = vector<double> { 2.881495e+02, 2.875774e+02, 2.870075e+02,
                                   2.864399e+02, 2.858728e+02 };
            first5[ "U" ]
                = vector<double> { 4.709510e-04, 4.897540e-04, 5.092760e-04,
                                   5.295410e-04, 5.505760e-04 };
            first5[ "V" ] = vector<double> { 0, 0, 0, 0, 0 };

            vector<double> upto5 { 0, 1, 2, 3, 4 };
            VectorWithUnits<double> km5( upto5, KILOMETERS );
            Vector2DWithUnits<double> kmgrid( 5, 5, KILOMETERS );
            for (auto it = kmgrid.begin(); it != kmgrid.end(); ++it) {
                *it = upto5;
            }

            prop2d
                = AtmosphereFactory::build( atmospheric_property_2d_t::GRID );
            prop2d.set( km5, km5, kmgrid );

            strat.add_property( "U", prop2d );
            grid.add_property( "U", prop2d );

            stratwrap
                = AtmosphereFactory::build( atmosphere_2d_t::STRATIFIED );
            stratwrap.add_property( "U", prop2d );

        }  // void TearDown() override {}

        // declare stuff here
        Atmosphere1D test_atmos, test_atmos2;
        Atmosphere2D test_2datmos;
        Atmosphere3D test_3datmos;
        const test_t zero      = NCPA::math::zero<test_t>(),
                     one       = NCPA::math::one<test_t>();
        std::string filename1d = "testdata/test_atmosphere_1d.ncpaprop";
        std::string filename2d = "testdata/test_atmosphere_2d.ncpaprop";
        std::string filename3d = "testdata/test_atmosphere_3d.ncpaprop";
        map<string, vector<double>> first5;

        AtmosphericProperty2D prop2d;
        stratified_atmosphere_2d strat;
        grid_atmosphere_2d grid;
        Atmosphere2D stratwrap, gridwrap;
};

TEST_F( _TEST_TITLE_, DefaultConstructorWorks ) {
    EXPECT_FALSE( test_atmos2 );
}

TEST_F( _TEST_TITLE_, BuilderReturnsValidAtmosphere ) {
    EXPECT_TRUE( test_atmos );
}

TEST_F( _TEST_TITLE_, AtmosphereHasCorrectScalarProperties ) {
    EXPECT_DOUBLE_EQ( test_atmos.get( "Z0" ), 0.0 );
    EXPECT_TRUE( test_atmos.get_units( "Z0" )->equals( NCPA::units::METERS ) );
}

TEST_F( _TEST_TITLE_, AtmosphereHasCorrectNumberOfPoints ) {
    EXPECT_EQ( test_atmos.get_property( "U" ).size(), 2001 );
}

TEST_F( _TEST_TITLE_, AtmosphereThrowsLogicErrorIfNotInitialized ) {
    EXPECT_THROW( { test_atmos2.get_keys(); }, std::logic_error );
}

TEST_F( _TEST_TITLE_, DependentValuesAreCorrect ) {
    EXPECT_TRUE( test_atmos.get_units( "T" )->equals( NCPA::units::KELVIN ) );
    EXPECT_TRUE( test_atmos.get_units( "U" )->equals(
        NCPA::units::METERS_PER_SECOND ) );
    EXPECT_TRUE( test_atmos.get_units( "V" )->equals(
        NCPA::units::METERS_PER_SECOND ) );
    for (size_t i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( test_atmos.get( "T", first5[ "Z" ][ i ] ),
                          first5[ "T" ][ i ] );
        EXPECT_DOUBLE_EQ( test_atmos.get( "U", first5[ "Z" ][ i ] ),
                          first5[ "U" ][ i ] );
        EXPECT_DOUBLE_EQ( test_atmos.get( "V", first5[ "Z" ][ i ] ),
                          first5[ "V" ][ i ] );
    }
}

TEST_F( _TEST_TITLE_, UnitsCanBeConverted ) {
    test_atmos.convert_units( "U", &NCPA::units::KILOMETERS_PER_SECOND );
    for (size_t i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( test_atmos.get( "U", first5[ "Z" ][ i ] ),
                          first5[ "U" ][ i ] * 0.001 );
    }
    EXPECT_TRUE( test_atmos.get_units( "U" )->equals(
        NCPA::units::KILOMETERS_PER_SECOND ) );
}

TEST_F( _TEST_TITLE_, ResampleWorksWithDZ ) {
    test_atmos.resample( 0.0499999 );
    EXPECT_EQ( test_atmos.get_property( "U" ).size(), 4001 );
}

TEST_F( _TEST_TITLE_, ResampleWorksWithZ ) {
    vector_u_t new_z( vector<double>( 4000 ), "km" );
    for (size_t i = 0; i < 4000; i++) {
        double di  = (double)i;
        new_z[ i ] = di * 0.05;
    }
    test_atmos.resample( new_z );
    EXPECT_EQ( test_atmos.get_property( "U" ).size(), 4000 );
}

TEST_F( _TEST_TITLE_, AssignmentOperatorWorks ) {
    test_atmos2 = test_atmos;
    EXPECT_TRUE( test_atmos2.get_units( "T" )->equals(
        *test_atmos2.get_units( "T" ) ) );
    EXPECT_TRUE( test_atmos2.get_units( "U" )->equals(
        *test_atmos2.get_units( "U" ) ) );
    EXPECT_TRUE( test_atmos2.get_units( "V" )->equals(
        *test_atmos2.get_units( "V" ) ) );
    for (size_t i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( test_atmos2.get( "T", first5[ "Z" ][ i ] ),
                          test_atmos.get( "T", first5[ "Z" ][ i ] ) );
        EXPECT_DOUBLE_EQ( test_atmos2.get( "U", first5[ "Z" ][ i ] ),
                          test_atmos.get( "U", first5[ "Z" ][ i ] ) );
        EXPECT_DOUBLE_EQ( test_atmos2.get( "V", first5[ "Z" ][ i ] ),
                          test_atmos.get( "V", first5[ "Z" ][ i ] ) );
    }
}

TEST_F( _TEST_TITLE_, NewInterpolatorIsUsedCorrectly ) {
    double dz   = 0.1;
    double half = dz * 0.5;
    test_atmos.set_interpolator(
        NCPA::interpolation::interpolator_1d_type_t::LANL_LINEAR );
    for (double z = dz; z < 100.0; z += dz) {
        EXPECT_NEAR(
            test_atmos.get( "T", z - half ),
            0.5 * ( test_atmos.get( "T", z ) + test_atmos.get( "T", z - dz ) ),
            0.5 );
    }
}

TEST_F( _TEST_TITLE_, CopyPropertyWorks ) {
    test_atmos.add_property( "NEW_U", test_atmos.get_property( "U" ) );
    double dz = 0.1;
    for (double z = dz; z < 100.0; z += dz) {
        EXPECT_NEAR( test_atmos.get( "U", z ), test_atmos.get( "NEW_U", z ),
                     1e-10 );
    }
}

TEST_F( _TEST_TITLE_, InvalidKeyCausesException ) {
    EXPECT_THROW( { test_atmos.get( "G", 0.5 ); }, std::range_error );
}

TEST_F( _TEST_TITLE_, TemperatureToSoundSpeedCalculationIsCorrect ) {
    vector<double> t { 273, 283, 293, 303, 313 };
    vector<double> cx;
    for (auto it = t.begin(); it != t.end(); ++it) {
        cx.push_back( sqrt( 1.4 * 287 * *it ) );
    }
    vector_u_t tv( t, NCPA::units::Units::from_string( "K" ) );
    vector_u_t cv = t2c( tv );
    for (auto i = 0; i < cv.size(); i++) {
        EXPECT_DOUBLE_EQ( cv.get( i ), cx[ i ] );
    }
}

TEST_F( _TEST_TITLE_,
        MultidimensionalTemperatureToSoundSpeedCalculationIsCorrect ) {
    vector<double> t { 273, 283, 293, 303, 313 };
    NCPA::arrays::ndvector<3, double> t3( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> cx( { 3, 4, 5 } );
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                t3[ i ][ j ][ k ] = t[ k ];
                cx[ i ][ j ][ k ] = sqrt( 1.4 * 287.0 * t[ k ] );
            }
        }
    }
    // vector_u_t tv( t, NCPA::units::Units::from_string( "K" ) );
    NCPA::arrays::ndvector<3, double> cv
        = t2c( t3, NCPA::units::Units::from_string( "K" ) );
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                EXPECT_DOUBLE_EQ( cv[ i ][ j ][ k ], cx[ i ][ j ][ k ] );
            }
        }
    }
}

TEST_F( _TEST_TITLE_, PressureAndDensityToSoundSpeedIsCorrect ) {
    EXPECT_DOUBLE_EQ(
        pd2c( scalar_u_t( 1.0, "atm" ), scalar_u_t( 1.225, "kg/m3" ) ).get(),
        std::sqrt( 101325.0 * 1.4 / 1.225 ) );
}

TEST_F( _TEST_TITLE_,
        MultidimensionalPressureAndDensityToSoundSpeedIsCorrect ) {
    NCPA::arrays::ndvector<3, double> p3( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> d3( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> c3( { 3, 4, 5 } );
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                p3[ i ][ j ][ k ] = 1.0;
                d3[ i ][ j ][ k ] = 1.225;
                c3[ i ][ j ][ k ] = std::sqrt( 101325.0 * 1.4 / 1.225 );
            }
        }
    }
    NCPA::arrays::ndvector<3, double> cv
        = pd2c( p3, NCPA::units::Units::from_string( "atm" ), d3,
                NCPA::units::Units::from_string( "kg/m3" ) );
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                EXPECT_DOUBLE_EQ( cv[ i ][ j ][ k ], c3[ i ][ j ][ k ] );
            }
        }
    }
}

TEST_F( _TEST_TITLE_, WindVectorsToSpeedAndDirectionAreCorrect ) {
    scalar_u_t u( 0.0, "m/s" ), v( 0.0, "m/s" );
    EXPECT_DOUBLE_EQ( uv2ws( u, v ).get(), 0.0 );
    u = 2.0;
    EXPECT_DOUBLE_EQ( uv2ws( u, v ).get(), 2.0 );
    EXPECT_DOUBLE_EQ( uv2wd( u, v ).get(), 90.0 );
    v = 2.0;
    EXPECT_DOUBLE_EQ( uv2ws( u, v ).get(), sqrt( 8.0 ) );
    EXPECT_DOUBLE_EQ( uv2wd( u, v ).get(), 45.0 );
    u = -2.0;
    EXPECT_DOUBLE_EQ( uv2ws( u, v ).get(), sqrt( 8.0 ) );
    EXPECT_DOUBLE_EQ( uv2wd( u, v ).get(), 315.0 );
}

TEST_F( _TEST_TITLE_,
        MultidimensionalWindVectorsToSpeedAndDirectionAreCorrect ) {
    NCPA::arrays::ndvector<3, double> u3( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> v3( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> ws3( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wd3( { 3, 4, 5 } );
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                u3[ i ][ j ][ k ]  = -2.0;
                v3[ i ][ j ][ k ]  = 2.0;
                ws3[ i ][ j ][ k ] = sqrt( 8.0 );
                wd3[ i ][ j ][ k ] = 315.0;
            }
        }
    }
    NCPA::arrays::ndvector<3, double> wsv
        = uv2ws( u3, NCPA::units::Units::from_string( "m/s" ), v3,
                 NCPA::units::Units::from_string( "m/s" ) );
    NCPA::arrays::ndvector<3, double> wdv
        = uv2wd( u3, NCPA::units::Units::from_string( "m/s" ), v3,
                 NCPA::units::Units::from_string( "m/s" ) );
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                EXPECT_DOUBLE_EQ( ws3[ i ][ j ][ k ], wsv[ i ][ j ][ k ] );
                EXPECT_DOUBLE_EQ( wd3[ i ][ j ][ k ], wdv[ i ][ j ][ k ] );
            }
        }
    }
}

TEST_F( _TEST_TITLE_, WindSpeedAndDirectionToComponentIsCorrect ) {
    scalar_u_t ws( sqrt( 8.0 ), "m/s" ), wd( 45.0, "deg" );
    EXPECT_DOUBLE_EQ( w2wc( ws, wd, 45.0 ).get(), sqrt( 8.0 ) );
    EXPECT_DOUBLE_EQ( w2wc( ws, wd, 0.0 ).get(), 2.0 );
    EXPECT_DOUBLE_EQ( w2wc( ws, wd, 90.0 ).get(), 2.0 );
    EXPECT_NEAR( w2wc( ws, wd, 135.0 ).get(), 0.0, 1e-12 );
    EXPECT_DOUBLE_EQ( w2wc( ws, wd, 180.0 ).get(), -2.0 );
    EXPECT_DOUBLE_EQ( w2wc( ws, wd, 225.0 ).get(), -sqrt( 8.0 ) );
    EXPECT_DOUBLE_EQ( w2wc( ws, wd, 270.0 ).get(), -2.0 );
    EXPECT_NEAR( w2wc( ws, wd, 315.0 ).get(), 0.0, 1e-12 );
}

TEST_F( _TEST_TITLE_, MultidimensionalWindVectorsToComponentIsCorrect ) {
    NCPA::arrays::ndvector<3, double> ws3( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wd3( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wc3_000( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wc3_045( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wc3_090( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wc3_135( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wc3_180( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wc3_225( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wc3_270( { 3, 4, 5 } );
    NCPA::arrays::ndvector<3, double> wc3_315( { 3, 4, 5 } );
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                ws3[ i ][ j ][ k ]     = sqrt( 8.0 );
                wd3[ i ][ j ][ k ]     = 45.0;
                wc3_000[ i ][ j ][ k ] = 2.0;
                wc3_045[ i ][ j ][ k ] = sqrt( 8.0 );
                wc3_090[ i ][ j ][ k ] = 2.0;
                wc3_135[ i ][ j ][ k ] = 0.0;
                wc3_180[ i ][ j ][ k ] = -2.0;
                wc3_225[ i ][ j ][ k ] = -sqrt( 8.0 );
                wc3_270[ i ][ j ][ k ] = -2.0;
                wc3_315[ i ][ j ][ k ] = 0.0;
            }
        }
    }
    NCPA::arrays::ndvector<3, double> wcv_000
        = w2wc( ws3, NCPA::units::Units::from_string( "m/s" ), wd3,
                NCPA::units::Units::from_string( "deg" ), 0.0 );
    NCPA::arrays::ndvector<3, double> wcv_045
        = w2wc( ws3, NCPA::units::Units::from_string( "m/s" ), wd3,
                NCPA::units::Units::from_string( "deg" ), 45.0 );
    NCPA::arrays::ndvector<3, double> wcv_090
        = w2wc( ws3, NCPA::units::Units::from_string( "m/s" ), wd3,
                NCPA::units::Units::from_string( "deg" ), 90.0 );
    NCPA::arrays::ndvector<3, double> wcv_135
        = w2wc( ws3, NCPA::units::Units::from_string( "m/s" ), wd3,
                NCPA::units::Units::from_string( "deg" ), 135.0 );
    NCPA::arrays::ndvector<3, double> wcv_180
        = w2wc( ws3, NCPA::units::Units::from_string( "m/s" ), wd3,
                NCPA::units::Units::from_string( "deg" ), 180.0 );
    NCPA::arrays::ndvector<3, double> wcv_225
        = w2wc( ws3, NCPA::units::Units::from_string( "m/s" ), wd3,
                NCPA::units::Units::from_string( "deg" ), 225.0 );
    NCPA::arrays::ndvector<3, double> wcv_270
        = w2wc( ws3, NCPA::units::Units::from_string( "m/s" ), wd3,
                NCPA::units::Units::from_string( "deg" ), 270.0 );
    NCPA::arrays::ndvector<3, double> wcv_315
        = w2wc( ws3, NCPA::units::Units::from_string( "m/s" ), wd3,
                NCPA::units::Units::from_string( "deg" ), 315.0 );

    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                EXPECT_DOUBLE_EQ( wc3_000[ i ][ j ][ k ],
                                  wcv_000[ i ][ j ][ k ] );
                EXPECT_DOUBLE_EQ( wc3_045[ i ][ j ][ k ],
                                  wcv_045[ i ][ j ][ k ] );
                EXPECT_DOUBLE_EQ( wc3_090[ i ][ j ][ k ],
                                  wcv_090[ i ][ j ][ k ] );
                EXPECT_NEAR( wc3_135[ i ][ j ][ k ], wcv_135[ i ][ j ][ k ],
                             1e-12 );
                EXPECT_DOUBLE_EQ( wc3_180[ i ][ j ][ k ],
                                  wcv_180[ i ][ j ][ k ] );
                EXPECT_DOUBLE_EQ( wc3_225[ i ][ j ][ k ],
                                  wcv_225[ i ][ j ][ k ] );
                EXPECT_DOUBLE_EQ( wc3_270[ i ][ j ][ k ],
                                  wcv_270[ i ][ j ][ k ] );
                EXPECT_NEAR( wc3_315[ i ][ j ][ k ], wcv_315[ i ][ j ][ k ],
                             1e-12 );
            }
        }
    }
}

TEST_F( _TEST_TITLE_, Property2DReportsCorrectly ) {
    EXPECT_DOUBLE_EQ( prop2d.get( 0.0, 0.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( prop2d.get( 1.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( prop2d.get( 1.1, 1.1 ), 1.0 );
    EXPECT_DOUBLE_EQ( prop2d.get( 1.6, 1.6 ), 2.0 );
    prop2d.set_interpolator(
        NCPA::interpolation::interpolator_2d_type_t::LANL_NATURAL );
    EXPECT_DOUBLE_EQ( prop2d.get( 1.6, 1.6 ), 1.6 );
    EXPECT_DOUBLE_EQ( prop2d.get_first_derivative( 1.6, 1.6, 0 ), 0.0 );
    EXPECT_DOUBLE_EQ( prop2d.get_first_derivative( 1.6, 1.6, 1 ), 1.0 );
    EXPECT_DOUBLE_EQ( prop2d.get_second_derivative( 1.6, 1.6, 0, 0 ), 0.0 );
    EXPECT_DOUBLE_EQ( prop2d.get_second_derivative( 1.6, 1.6, 1, 0 ), 0.0 );
    EXPECT_DOUBLE_EQ( prop2d.get_second_derivative( 1.6, 1.6, 1, 1 ), 0.0 );
}

TEST_F( _TEST_TITLE_, Property2DConvertsUnitsCorrectly ) {
    prop2d.convert_units( METERS );
    EXPECT_DOUBLE_EQ( prop2d.get( 1.0, 1.0 ), 1000.0 );
}

TEST_F( _TEST_TITLE_, Property2DConvertsAxisUnitsCorrectly ) {
    prop2d.convert_axis_units( 0, METERS );
    EXPECT_DOUBLE_EQ( prop2d.get( 1.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( prop2d.get( 1499.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( prop2d.get( 1501.0, 1.0 ), 1.0 );
    prop2d.convert_axis_units( 1, METERS );
    EXPECT_DOUBLE_EQ( prop2d.get( 1.0, 1.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( prop2d.get( 1499.0, 1499.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( prop2d.get( 1501.0, 1501.0 ), 2.0 );
}

TEST_F( _TEST_TITLE_, Property2DResampleWorksCorrectly ) {
    EXPECT_EQ( prop2d.size( 0 ), 5 );
    EXPECT_EQ( prop2d.size( 1 ), 5 );
    vector_u_t new_r( 4000, prop2d.get_axis_units( 0 ) );
    for (size_t i = 0; i < 4000; ++i) {
        new_r[ i ] = (double)i * 0.001;
    }
    vector_u_t new_z = prop2d.axis( 1 );
    prop2d.resample( new_r, new_z );
    EXPECT_EQ( prop2d.size( 0 ), 4000 );
    EXPECT_EQ( prop2d.size( 1 ), 5 );
}

TEST_F( _TEST_TITLE_, Stratified2DWorksAsExpected ) {
    // strat.set_interpolator(
    // NCPA::interpolation::interpolator_1d_type_t::LANL_LINEAR );
    EXPECT_DOUBLE_EQ( strat.get( "U", 0.0, 0.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.1, 1.1 ), 1.1 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.6, 1.6 ), 1.6 );
    strat.set_interpolator(
        NCPA::interpolation::interpolator_1d_type_t::NEAREST_NEIGHBOR );
    EXPECT_DOUBLE_EQ( strat.get( "U", 0.0, 0.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.1, 1.1 ), 1.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.6, 1.6 ), 2.0 );
}

TEST_F( _TEST_TITLE_, Stratified2DWrapperWorksAsExpected ) {
    EXPECT_DOUBLE_EQ( stratwrap.get( "U", 0.0, 0.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( stratwrap.get( "U", 1.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( stratwrap.get( "U", 1.1, 1.1 ), 1.1 );
    EXPECT_DOUBLE_EQ( stratwrap.get( "U", 1.6, 1.6 ), 1.6 );
    stratwrap.set_interpolator(
        NCPA::interpolation::interpolator_1d_type_t::NEAREST_NEIGHBOR );
    EXPECT_DOUBLE_EQ( stratwrap.get( "U", 0.0, 0.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( stratwrap.get( "U", 1.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( stratwrap.get( "U", 1.1, 1.1 ), 1.0 );
    EXPECT_DOUBLE_EQ( stratwrap.get( "U", 1.6, 1.6 ), 2.0 );
}

TEST_F( _TEST_TITLE_, Stratified2DCanBeBuiltFrom1D ) {
    stratwrap.set( test_atmos );
    // cout << "Set OK" << std::endl;
    EXPECT_DOUBLE_EQ( stratwrap.get( "Z0" ), 0.0 );
    // cout << "get OK," << std::endl;
    EXPECT_TRUE( stratwrap.get_units( "Z0" )->equals( NCPA::units::METERS ) );
    // cout << "getz OK" << std::endl;
    EXPECT_TRUE( stratwrap.get_units( "T" )->equals( NCPA::units::KELVIN ) );
    // cout << "gett OK" << std::endl;
    EXPECT_TRUE(
        stratwrap.get_units( "U" )->equals( NCPA::units::METERS_PER_SECOND ) );
    // cout << "getu OK" << std::endl;
    EXPECT_TRUE(
        stratwrap.get_units( "V" )->equals( NCPA::units::METERS_PER_SECOND ) );
    // cout << "getv OK" << std::endl;
    for (size_t i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( stratwrap.get( "T", 0.0, first5[ "Z" ][ i ] ),
                          first5[ "T" ][ i ] );
        EXPECT_DOUBLE_EQ( stratwrap.get( "U", 0.0, first5[ "Z" ][ i ] ),
                          first5[ "U" ][ i ] );
        EXPECT_DOUBLE_EQ( stratwrap.get( "V", 0.0, first5[ "Z" ][ i ] ),
                          first5[ "V" ][ i ] );
    }
}

TEST_F( _TEST_TITLE_, Grid2DWorksAsExpected ) {
    grid.set_interpolator(
        NCPA::interpolation::interpolator_1d_type_t::LANL_LINEAR );
    EXPECT_DOUBLE_EQ( strat.get( "U", 0.0, 0.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.1, 1.1 ), 1.1 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.6, 1.6 ), 1.6 );
    strat.set_interpolator(
        NCPA::interpolation::interpolator_1d_type_t::NEAREST_NEIGHBOR );
    EXPECT_DOUBLE_EQ( strat.get( "U", 0.0, 0.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.0, 1.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.1, 1.1 ), 1.0 );
    EXPECT_DOUBLE_EQ( strat.get( "U", 1.6, 1.6 ), 2.0 );
}

TEST_F( _TEST_TITLE_, LocallyStratified2DReadProperly ) {
    EXPECT_FALSE( test_2datmos.same( 100.0, 300.0 ) );
    EXPECT_DOUBLE_EQ( test_2datmos.get( "U", 100.0, 2.1 ), 8.808512e-04 );
    EXPECT_DOUBLE_EQ( test_2datmos.get( "U", 400.0, 52.2 ), 40.99138 );
    EXPECT_DOUBLE_EQ( test_2datmos.get_first_derivative( "U", 400.0, 52.2, 0 ),
                      0.0 );
    EXPECT_FALSE( test_2datmos.get_first_derivative( "U", 400.0, 52.2, 1 )
                  == 0.0 );
    EXPECT_DOUBLE_EQ(
        test_2datmos.get_second_derivative( "U", 400.0, 52.2, 0, 1 ), 0.0 );
    EXPECT_DOUBLE_EQ(
        test_2datmos.get_second_derivative( "U", 400.0, 52.2, 0, 0 ), 0.0 );
    EXPECT_DOUBLE_EQ(
        test_2datmos.get_second_derivative( "U", 400.0, 52.2, 1, 0 ), 0.0 );
    EXPECT_FALSE( test_2datmos.get_second_derivative( "U", 400.0, 52.2, 1, 1 )
                  == 0.0 );
}

TEST_F( _TEST_TITLE_, Atmosphere3DReadsProperly ) {
    AtmosphereReader3D reader3d
        = AtmosphereFactory::build( reader_3d_t::NCPAPROP );
    reader3d.set_axis_units( 1, &NCPA::units::RADIANS );
    test_3datmos = reader3d.read( filename3d );
    EXPECT_FALSE( test_3datmos.same( 100.0, -0.1, 300.0, 0.1 ) );

    // test atmosphere is stratified in theta
    EXPECT_DOUBLE_EQ( test_3datmos.get( "U", 100.0, 0.0, 2.1 ),
                      test_3datmos.get( "U", 100.0, 0.1, 2.1 ) );

    EXPECT_DOUBLE_EQ( test_3datmos.get( "U", 0.0, 0.0, 2.1 ), 8.808512e-04 );
    // EXPECT_DOUBLE_EQ( test_3datmos.get( "U", 400.0, 0.2, 52.2 ), 40.99138 );
}

TEST_F( _TEST_TITLE_, StratifiedAtmosphere3DReadsProperly ) {
    AtmosphereReader3D reader3d = AtmosphereFactory::build( reader_3d_t::NCPAPROP_STRATIFIED );
    test_3datmos = reader3d.read( filename1d );
    EXPECT_TRUE( test_3datmos.same( 100.0, -0.1, 300.0, 0.1 ) );

    EXPECT_DOUBLE_EQ( test_3datmos.get( "U", 100.0, 0.0, 2.1 ),
                      test_atmos.get( "U", 2.1 ) );
}

// =============================================================================
// Modern unified Atmosphere, AtmosphericProperty, and Configurable Reader tests
// =============================================================================

TEST_F( _TEST_TITLE_, ModernCalculationsFixesWork ) {
    using NCPA::units::WithUnits;
    auto rho = tp2d( WithUnits<double>( 288.15, "K" ),
                     WithUnits<double>( 101325.0, "Pa" ) );
    ASSERT_TRUE( rho.has_units() );
    EXPECT_TRUE( rho.get_units()->equals(
        NCPA::units::Units::from_string( "kg/m3" ) ) );
    EXPECT_NEAR( rho.get(), 101325.0 / ( 287.0 * 288.15 ), 1e-12 );

    auto c_t  = t2c( WithUnits<double>( 288.15, "K" ) );
    auto c_pd = pd2c( WithUnits<double>( 101325.0, "Pa" ), rho );
    EXPECT_NEAR( c_t.get(), c_pd.get(), 1e-10 );
    EXPECT_NEAR( c2t( c_t ).get(), 288.15, 1e-10 );

    WithUnits<std::vector<double>> u( std::vector<double> { 3.0, 6.0 }, "m/s" );
    WithUnits<std::vector<double>> v( std::vector<double> { 4.0, 8.0 }, "m/s" );
    auto ws_km = uv2ws( u, v, NCPA::units::Units::from_string( "km/s" ) );
    EXPECT_TRUE( ws_km.get_units()->equals(
        NCPA::units::Units::from_string( "km/s" ) ) );
    EXPECT_NEAR( ws_km.get()[ 0 ], 0.005, 1e-12 );
    EXPECT_NEAR( ws_km.get()[ 1 ], 0.010, 1e-12 );

    auto wd    = uv2wd( u, v );
    auto wc_km = w2wc( ws_km, wd, 90.0,
                       NCPA::units::Units::from_string( "km/s" ) );
    EXPECT_TRUE( wc_km.get_units()->equals(
        NCPA::units::Units::from_string( "km/s" ) ) );
    EXPECT_NEAR( wc_km.get()[ 0 ], 0.003, 1e-12 );

    for (double zkm : { 10.0, 50.0, 120.0 }) {
        auto a = attenuation_sutherland_bass(
            WithUnits<double>( zkm, "km" ), WithUnits<double>( 250.0, "K" ),
            WithUnits<double>( 100.0, "Pa" ),
            WithUnits<double>( 0.0014, "kg/m3" ), 0.5 );
        EXPECT_TRUE( std::isfinite( a.get() ) && a.get() > 0.0 );
    }
}

TEST_F( _TEST_TITLE_, UnifiedAtmosphereMixedDimPropertiesWork ) {
    using NCPA::arrays::SmartArray;
    using NCPA::units::WithUnits;

    Atmosphere atm( { "x", "y", "z" } );
    axis_units_t ax( std::vector<double> { 0.0, 1.0, 2.0, 3.0 }, "km" );
    axis_units_t ay( std::vector<double> { 0.0, 1.0, 2.0, 3.0 }, "km" );
    axis_units_t az( std::vector<double> { 0.0, 1.0, 2.0, 3.0 }, "km" );
    atm.set_axis( "x", ax ).set_axis( "y", ay ).set_axis( "z", az );

    atm.add_property( "GAMMA", 1.4 );
    axis_units_t p_vals( std::vector<double> { 1000.0, 900.0, 800.0, 700.0 },
                         "mbar" );
    atm.add_property(
        "P",
        AtmosphericProperty( az, p_vals,
                             NCPA::interpolation::interpolator_type_t::LANL_LINEAR ),
        { "z" } );

    SmartArray<2, double> z0_arr( 4, 4 );
    for (size_t i = 0; i < 4; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            z0_arr.at( i, j ) = 10.0 * i + 20.0 * j;
        }
    }
    atm.add_property( "Z0",
                      AtmosphericProperty( ax, ay, grid_units_t<2>( z0_arr, "m" ) ),
                      { "x", "y" } );

    SmartArray<3, double> u_arr( 4, 4, 4 );
    for (size_t i = 0; i < 4; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            for (size_t k = 0; k < 4; ++k) {
                u_arr.at( i, j, k ) = 2.0 * i + 3.0 * j + 4.0 * k;
            }
        }
    }
    atm.add_property( "U", grid_units_t<3>( u_arr, "m/s" ) );

    EXPECT_EQ( atm.get_keys().size(), 4u );
    EXPECT_EQ( atm.get_scalar_keys().size(), 1u );
    EXPECT_EQ( atm.get_vector_keys().size(), 3u );
    EXPECT_FALSE( atm.is_stratified() );

    EXPECT_DOUBLE_EQ( atm.eval_f( "GAMMA" ), 1.4 );
    EXPECT_DOUBLE_EQ( atm.get( "GAMMA", 1.5, 1.5, 1.5 ), 1.4 );
    EXPECT_NEAR( atm.eval_f( "P", 1.5, 2.5, 1.5 ), 850.0, 1e-12 );
    EXPECT_DOUBLE_EQ( atm.eval_df( "P", 1.5, 2.5, 1.5, "x" ), 0.0 );
    EXPECT_NEAR( atm.eval_df( "P", 1.5, 2.5, 1.5, "z" ), -100.0, 1e-12 );
    EXPECT_NEAR( atm.get( "Z0", 1.5, 2.5 ), 65.0, 1e-10 );
    EXPECT_DOUBLE_EQ( atm.eval_df( "Z0", 1.5, 2.5, 1.5, "z" ), 0.0 );
    EXPECT_NEAR( atm.eval_f( "U", 1.5, 2.5, 1.5 ), 16.5, 1e-10 );
    EXPECT_NEAR( atm.get_first_derivative( "U", 1.5, 2.5, 1.5, "z" ), 4.0,
                 1e-10 );

    atm.convert_axis_units( "z", "m" );
    EXPECT_NEAR( atm.eval_f( "P", 1.5, 2.5, 1500.0 ), 850.0, 1e-12 );
    atm.copy_property( "P", "P2" );
    EXPECT_TRUE( atm.contains_key( "P2" ) );
    atm.remove_property( "P2" );
    EXPECT_FALSE( atm.contains_key( "P2" ) );
}

TEST_F( _TEST_TITLE_, ConfigurableReadersRead1DAnd2DFormats ) {
    using NCPA::units::WithUnits;

    auto r1 = AtmosphereReaderFactory::build( reader_type_t::NCPAPROP_1D );
    r1.set_parameter( "filename", filename1d );
    Atmosphere a1 = r1.read();
    EXPECT_EQ( a1.dimensions(), 1u );
    EXPECT_EQ( a1.axis_label( 0 ), "Z" );
    EXPECT_EQ( a1.size( 0 ), 2001u );
    EXPECT_NEAR( a1.eval_f( "T", WithUnits<double>( 1000.0, "m" ) ), 282.5091,
                 1e-4 );
    EXPECT_TRUE( a1.is_stratified() );

    auto r2 = AtmosphereReaderFactory::build( reader_type_t::NCPAPROP_2D );
    r2.set_parameter( "filename", filename2d )
        .set_parameter( "range_units", std::string( "km" ) )
        .set_parameter( "mode", std::string( "piecewise_stratified" ) );
    Atmosphere a2_pw = r2.read();
    EXPECT_EQ( a2_pw.dimensions(), 2u );
    EXPECT_TRUE( a2_pw.same( 0.0, 100.0 ) );
    EXPECT_FALSE( a2_pw.same( 100.0, 200.0 ) );
    EXPECT_TRUE( a2_pw.same( 200.0, 400.0 ) );
    EXPECT_DOUBLE_EQ( a2_pw.eval_df( "T", 200.0, 1.0, "R" ), 0.0 );

    r2.set_parameter( "mode", reader_mode_t::GRID );
    Atmosphere a2_grid = r2.read();
    EXPECT_FALSE( a2_grid.is_stratified() );
    EXPECT_NEAR( a2_grid.eval_f( "T", 0.0, 0.0 ), 288.2, 1e-3 );

    r2.set_parameter( "mode", reader_mode_t::STRATIFIED );
    Atmosphere a2_strat = r2.read();
    EXPECT_TRUE( a2_strat.is_stratified() );
    EXPECT_DOUBLE_EQ( a2_strat.eval_f( "T", 0.0, 1.0 ),
                      a2_strat.eval_f( "T", 500.0, 1.0 ) );
}

TEST_F( _TEST_TITLE_, AtmosphereReadersUseCloneableFramework ) {
    static_assert(
        std::is_base_of_v<NCPA::CloneBase<abstract_atmosphere_reader>,
                          abstract_atmosphere_reader> );
    static_assert(
        NCPA::can_clone_to_v<NCPAPropReader1D, abstract_atmosphere_reader> );
    static_assert(
        NCPA::can_clone_to_v<NCPAPropReader2D, abstract_atmosphere_reader> );

    // 1-D reader: clone() preserves configured parameters; default_clone() resets them
    NCPAPropReader1D r1( filename1d );
    reader_ptr_t r1_copy = r1.clone();
    ASSERT_NE( r1_copy, nullptr );
    EXPECT_EQ( r1_copy->get_parameter<std::string>( "filename" ), filename1d );
    r1_copy->set_parameter( "filename", std::string( "other.ncpaprop" ) );
    EXPECT_EQ( r1.get_parameter<std::string>( "filename" ), filename1d );

    reader_ptr_t r1_default = r1.default_clone();
    ASSERT_NE( r1_default, nullptr );
    EXPECT_TRUE( r1_default->get_parameter<std::string>( "filename" ).empty() );
    EXPECT_TRUE( r1_default->has_parameter( "header_filename" ) );

    // 2-D reader: clone() preserves mode/range_units/filename; default_clone() restores defaults
    NCPAPropReader2D r2( filename2d, reader_mode_t::PIECEWISE_STRATIFIED, "m" );
    reader_ptr_t r2_copy = r2.clone();
    ASSERT_NE( r2_copy, nullptr );
    EXPECT_EQ( r2_copy->get_parameter<std::string>( "filename" ), filename2d );
    EXPECT_EQ( r2_copy->get_parameter<reader_mode_t>( "mode" ),
               reader_mode_t::PIECEWISE_STRATIFIED );
    EXPECT_EQ( r2_copy->get_parameter<std::string>( "range_units" ), "m" );

    reader_ptr_t r2_default = r2.default_clone();
    ASSERT_NE( r2_default, nullptr );
    EXPECT_TRUE( r2_default->get_parameter<std::string>( "filename" ).empty() );
    EXPECT_EQ( r2_default->get_parameter<reader_mode_t>( "mode" ),
               reader_mode_t::GRID );
    EXPECT_EQ( r2_default->get_parameter<std::string>( "range_units" ), "km" );

    // Value-semantics AtmosphereReader wrapper deep copy via polymorphic clone()
    AtmosphereReader wrapped( r1.clone() );
    AtmosphereReader wrapped_copy( wrapped );
    wrapped_copy.set_parameter( "filename", std::string( "changed.ncpaprop" ) );
    EXPECT_EQ( wrapped.get_parameter<std::string>( "filename" ), filename1d );
    Atmosphere atm = wrapped.read();
    EXPECT_EQ( atm.dimensions(), 1u );
}

TEST_F( _TEST_TITLE_, AtmosphericPropertiesUseCloneableFramework ) {
    static_assert(
        std::is_base_of_v<NCPA::CloneBase<AtmosphericPropertyBase>,
                          AtmosphericPropertyBase> );
    static_assert(
        NCPA::can_clone_to_v<ScalarProperty, AtmosphericPropertyBase> );
    static_assert(
        NCPA::can_clone_to_v<GridProperty<1>, AtmosphericPropertyBase> );
    static_assert(
        NCPA::can_clone_to_v<GridProperty<2>, AtmosphericPropertyBase> );
    static_assert(
        NCPA::can_clone_to_v<GridProperty<3>, AtmosphericPropertyBase> );
    static_assert( NCPA::can_clone_to_v<PiecewiseStratifiedProperty,
                                        AtmosphericPropertyBase> );

    // ScalarProperty: clone() deep-copies value/units; default_clone() creates zero unitless scalar
    ScalarProperty sp( 150.0, "m" );
    property_ptr_t sp_copy = sp.clone();
    ASSERT_NE( sp_copy, nullptr );
    EXPECT_EQ( sp_copy->dimensions(), 0u );
    EXPECT_DOUBLE_EQ( sp_copy->eval_f( nullptr, 0 ), 150.0 );
    sp_copy->convert_units( NCPA::units::KILOMETERS );
    EXPECT_DOUBLE_EQ( sp.eval_f( nullptr, 0 ), 150.0 );
    EXPECT_DOUBLE_EQ( sp_copy->eval_f( nullptr, 0 ), 0.15 );

    property_ptr_t sp_def = sp.default_clone();
    ASSERT_NE( sp_def, nullptr );
    EXPECT_EQ( sp_def->dimensions(), 0u );
    EXPECT_EQ( sp_def->get_units(), nullptr );
    EXPECT_DOUBLE_EQ( sp_def->eval_f( nullptr, 0 ), 0.0 );

    // GridProperty<1>: clone() preserves grid/values; default_clone() creates empty 1-D grid
    axis_units_t z( { 0.0, 1.0, 2.0 }, "km" );
    axis_units_t t( { 300.0, 290.0, 280.0 }, "K" );
    GridProperty<1> gp( z, t );
    property_ptr_t gp_copy = gp.clone();
    ASSERT_NE( gp_copy, nullptr );
    double c1 = 1.5;
    EXPECT_EQ( gp_copy->dimensions(), 1u );
    EXPECT_NEAR( gp_copy->eval_f( &c1, 1 ), 285.0, 1e-9 );
    gp_copy->convert_units( NCPA::units::CELSIUS );
    EXPECT_NEAR( gp.eval_f( &c1, 1 ), 285.0, 1e-9 );
    EXPECT_NEAR( gp_copy->eval_f( &c1, 1 ), 285.0 - 273.15, 1e-9 );

    property_ptr_t gp_def = gp.default_clone();
    ASSERT_NE( gp_def, nullptr );
    EXPECT_EQ( gp_def->dimensions(), 1u );
    EXPECT_EQ( gp_def->size( 0 ), 0u );

    // PiecewiseStratifiedProperty: clone() deep-copies profiles; default_clone() creates empty 2-D property
    axis_units_t r( { 0.0, 100.0 }, "km" );
    std::vector<AtmosphericProperty> profs;
    profs.emplace_back( std::make_unique<GridProperty<1>>( z, t ) );
    axis_units_t t2( { 280.0, 270.0, 260.0 }, "K" );
    profs.emplace_back( std::make_unique<GridProperty<1>>( z, t2 ) );
    PiecewiseStratifiedProperty pw( r, std::move( profs ) );

    property_ptr_t pw_copy = pw.clone();
    ASSERT_NE( pw_copy, nullptr );
    double c2[ 2 ] = { 80.0, 1.0 };
    EXPECT_EQ( pw_copy->dimensions(), 2u );
    EXPECT_NEAR( pw_copy->eval_f( c2, 2 ), 270.0, 1e-9 );

    property_ptr_t pw_def = pw.default_clone();
    ASSERT_NE( pw_def, nullptr );
    EXPECT_EQ( pw_def->dimensions(), 2u );
    EXPECT_THROW( { (void)pw_def->size( 0 ); }, std::logic_error );
}

TEST_F( _TEST_TITLE_, AtmosphereSampleHelpersWork ) {
    using namespace NCPA::atmos;

    // 1-D atmosphere: fast-path sampling, pd2c -> add_property, scalar & custom axis
    Atmosphere atm1d( std::vector<std::string> { "z" } );
    axis_units_t z( { 0.0, 1.0, 2.0 }, "km" );
    axis_units_t p( { 101325.0, 89875.0, 79495.0 }, "Pa" );
    axis_units_t rho( { 1.225, 1.1117, 1.0065 }, "kg/m3" );
    atm1d.set_axis( "z", z );
    atm1d.add_property( "P", p );
    atm1d.add_property( "RHO", rho );
    atm1d.add_property( "Z0", 120.0, "m" );

    auto p_samp   = atm1d.sample<1>( "P" );
    auto rho_samp = atm1d.sample<1>( "RHO" );
    ASSERT_EQ( p_samp.get().shape(), ( std::array<size_t, 1> { 3 } ) );
    EXPECT_TRUE( p_samp.get_units()->equals( NCPA::units::PASCALS ) );
    EXPECT_DOUBLE_EQ( p_samp.get().at( 0 ), 101325.0 );
    EXPECT_DOUBLE_EQ( p_samp.get().at( 2 ), 79495.0 );

    atm1d.add_property(
        "C0", pd2c( atm1d.sample<1>( "P" ), atm1d.sample<1>( "RHO" ) ) );
    EXPECT_TRUE( atm1d.contains_key( "C0" ) );
    EXPECT_NEAR( atm1d.eval_f( "C0", 0.0 ),
                 std::sqrt( constants::GAMMA() * 101325.0 / 1.225 ), 1e-6 );

    auto z0_samp = atm1d.sample<1>( "Z0" );
    ASSERT_EQ( z0_samp.get().shape(), ( std::array<size_t, 1> { 3 } ) );
    EXPECT_TRUE( z0_samp.get_units()->equals( NCPA::units::METERS ) );
    EXPECT_DOUBLE_EQ( z0_samp.get().at( 1 ), 120.0 );

    axis_units_t z_m( { 0.0, 500.0, 1500.0, 2000.0 }, "m" );
    auto p_custom = atm1d.sample( "P", z_m );
    ASSERT_EQ( p_custom.get().shape(), ( std::array<size_t, 1> { 4 } ) );
    EXPECT_NEAR( p_custom.get().at( 0 ), 101325.0, 1e-6 );
    EXPECT_NEAR( p_custom.get().at( 1 ), atm1d.eval_f( "P", 0.5 ), 1e-9 );
    EXPECT_NEAR( p_custom.get().at( 2 ), atm1d.eval_f( "P", 1.5 ), 1e-9 );
    EXPECT_NEAR( p_custom.get().at( 3 ), 79495.0, 1e-6 );

    Atmosphere atm2d( std::vector<std::string> { "r", "z" } );
    axis_units_t r( { 0.0, 50.0 }, "km" );
    atm2d.set_axis( "r", r ).set_axis( "z", z );
    atm2d.add_property( "P", AtmosphericProperty( z, p ), { "z" } );
    NCPA::arrays::SmartArray<2, double> t2d_arr(
        std::array<size_t, 2> { 2, 3 } );
    t2d_arr.at( 0, 0 ) = 288.0;
    t2d_arr.at( 0, 1 ) = 281.5;
    t2d_arr.at( 0, 2 ) = 275.0;
    t2d_arr.at( 1, 0 ) = 290.0;
    t2d_arr.at( 1, 1 ) = 283.5;
    t2d_arr.at( 1, 2 ) = 277.0;
    atm2d.add_property( "T", grid_units_t<2>( t2d_arr, "K" ) );

    auto p2d = atm2d.sample<2>( "P" );
    ASSERT_EQ( p2d.get().shape(), ( std::array<size_t, 2> { 2, 3 } ) );
    EXPECT_DOUBLE_EQ( p2d.get().at( 0, 1 ), 89875.0 );
    EXPECT_DOUBLE_EQ( p2d.get().at( 1, 1 ), 89875.0 );

    auto t2d = atm2d.sample<2>( "T" );
    ASSERT_EQ( t2d.get().shape(), ( std::array<size_t, 2> { 2, 3 } ) );
    EXPECT_DOUBLE_EQ( t2d.get().at( 1, 2 ), 277.0 );

    axis_units_t r_sub( { 25000.0 }, "m" );
    auto t2d_custom = atm2d.sample( "T", r_sub, z_m );
    ASSERT_EQ( t2d_custom.get().shape(), ( std::array<size_t, 2> { 1, 4 } ) );
    EXPECT_NEAR( t2d_custom.get().at( 0, 0 ), atm2d.eval_f( "T", 25.0, 0.0 ),
                 1e-9 );

    Atmosphere atm3d( std::vector<std::string> { "x", "y", "z" } );
    axis_units_t x( { 0.0, 10.0 }, "km" );
    axis_units_t y( { 0.0, 20.0 }, "km" );
    atm3d.set_axis( "x", x ).set_axis( "y", y ).set_axis( "z", z );
    atm3d.add_property( "P", AtmosphericProperty( z, p ), { "z" } );
    auto p3d = atm3d.sample<3>( "P" );
    ASSERT_EQ( p3d.get().shape(), ( std::array<size_t, 3> { 2, 2, 3 } ) );
    EXPECT_DOUBLE_EQ( p3d.get().at( 1, 1, 2 ), 79495.0 );

    EXPECT_THROW( (void)atm1d.sample<2>( "P" ), std::invalid_argument );
    EXPECT_THROW( (void)atm1d.sample<1>( "NO_SUCH_KEY" ), std::out_of_range );
    EXPECT_THROW( (void)atm1d.sample( "P", axis_units_t( {}, "km" ) ),
                  std::invalid_argument );

    Atmosphere atm_empty( std::vector<std::string> { "z" } );
    atm_empty.add_property( "Z0", 10.0, "m" );
    EXPECT_THROW( (void)atm_empty.sample<1>( "Z0" ), std::logic_error );
}

TEST_F( _TEST_TITLE_, AtmosphereSampleAxisHelpersWork ) {
    using namespace NCPA::atmos;

    Atmosphere atm1d( std::vector<std::string> { "Z" } );
    axis_units_t z( { 0.0, 5.0, 10.0 }, "km" );
    axis_units_t t( { 288.15, 255.65, 223.25 }, "K" );
    axis_units_t p( { 101325.0, 54020.0, 26500.0 }, "Pa" );
    axis_units_t rho( { 1.225, 0.7364, 0.4135 }, "kg/m3" );
    atm1d.set_axis( "Z", z );
    atm1d.add_property( "T", t );
    atm1d.add_property( "P", p );
    atm1d.add_property( "RHO", rho );

    auto z1_def = atm1d.sample_axis<1>();
    auto z1_idx = atm1d.sample_axis<1>( 0 );
    auto z1_lbl = atm1d.sample_axis<1>( "Z" );
    ASSERT_EQ( z1_def.get().shape(), ( std::array<size_t, 1> { 3 } ) );
    EXPECT_TRUE( z1_lbl.get_units()->equals( NCPA::units::KILOMETERS ) );
    EXPECT_DOUBLE_EQ( z1_idx.get().at( 1 ), 5.0 );
    EXPECT_DOUBLE_EQ( z1_lbl.get().at( 2 ), 10.0 );

    atm1d.add_property(
        "ALPHA",
        attenuation_sutherland_bass( atm1d.sample_axis<1>( "Z" ),
                                     atm1d.sample<1>( "T" ),
                                     atm1d.sample<1>( "P" ),
                                     atm1d.sample<1>( "RHO" ), 1.0 ) );
    EXPECT_TRUE( atm1d.contains_key( "ALPHA" ) );
    auto alpha_ref = attenuation_sutherland_bass(
        NCPA::units::WithUnits<double>( 10.0, "km" ),
        NCPA::units::WithUnits<double>( 223.25, "K" ),
        NCPA::units::WithUnits<double>( 26500.0, "Pa" ),
        NCPA::units::WithUnits<double>( 0.4135, "kg/m3" ), 1.0 );
    EXPECT_NEAR( atm1d.eval_f( "ALPHA", 10.0 ), alpha_ref.get(), 1e-12 );

    Atmosphere atm2d( std::vector<std::string> { "R", "Z" } );
    axis_units_t r( { 0.0, 50.0 }, "km" );
    atm2d.set_axis( "R", r ).set_axis( "Z", z );
    atm2d.add_property( "T", AtmosphericProperty( z, t ), { "Z" } );
    atm2d.add_property( "P", AtmosphericProperty( z, p ), { "Z" } );
    atm2d.add_property( "RHO", AtmosphericProperty( z, rho ), { "Z" } );

    auto r2 = atm2d.sample_axis<2>( "R" );
    auto z2 = atm2d.sample_axis<2>( "Z" );
    ASSERT_EQ( r2.get().shape(), ( std::array<size_t, 2> { 2, 3 } ) );
    ASSERT_EQ( z2.get().shape(), ( std::array<size_t, 2> { 2, 3 } ) );
    EXPECT_DOUBLE_EQ( r2.get().at( 0, 2 ), 0.0 );
    EXPECT_DOUBLE_EQ( r2.get().at( 1, 0 ), 50.0 );
    EXPECT_DOUBLE_EQ( z2.get().at( 0, 2 ), 10.0 );
    EXPECT_DOUBLE_EQ( z2.get().at( 1, 1 ), 5.0 );

    atm2d.add_property(
        "ALPHA",
        attenuation_sutherland_bass( atm2d.sample_axis<2>( "Z" ),
                                     atm2d.sample<2>( "T" ),
                                     atm2d.sample<2>( "P" ),
                                     atm2d.sample<2>( "RHO" ), 1.0 ) );
    EXPECT_NEAR( atm2d.eval_f( "ALPHA", 50.0, 10.0 ), alpha_ref.get(), 1e-12 );

    Atmosphere atm3d( std::vector<std::string> { "X", "Y", "Z" } );
    axis_units_t x( { 0.0, 10.0 }, "km" );
    axis_units_t y( { 0.0, 20.0 }, "km" );
    atm3d.set_axis( "X", x ).set_axis( "Y", y ).set_axis( "Z", z );
    auto x3 = atm3d.sample_axis<3>( 0 );
    auto y3 = atm3d.sample_axis<3>( "Y" );
    auto z3 = atm3d.sample_axis<3>( "Z" );
    ASSERT_EQ( z3.get().shape(), ( std::array<size_t, 3> { 2, 2, 3 } ) );
    EXPECT_DOUBLE_EQ( x3.get().at( 1, 0, 2 ), 10.0 );
    EXPECT_DOUBLE_EQ( y3.get().at( 0, 1, 0 ), 20.0 );
    EXPECT_DOUBLE_EQ( z3.get().at( 1, 1, 2 ), 10.0 );

    EXPECT_THROW( (void)atm1d.sample_axis<2>( 0 ), std::invalid_argument );
    EXPECT_THROW( (void)atm1d.sample_axis<1>( 1 ), std::out_of_range );
    EXPECT_THROW( (void)atm1d.sample_axis<1>( "NO_SUCH_AXIS" ),
                  std::out_of_range );

    Atmosphere atm_empty( std::vector<std::string> { "Z" } );
    EXPECT_THROW( (void)atm_empty.sample_axis<1>( "Z" ), std::logic_error );
}

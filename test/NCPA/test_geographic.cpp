#include "NCPA/geographic.hpp"
#include "NCPA/gtest.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <complex>
#include <limits>
#include <utility>

using namespace std;
using namespace NCPA::geographic;
using namespace testing;

TEST( NCPAGeographicLibraryTest, ConstantEarthRadiusReturnsExpected ) {
    EXPECT_DOUBLE_EQ( earthradius(), 6371.009 );
}

TEST( NCPAGeographicLibraryTest, LatitudeEarthRadiusIsSymmetricAndAccurate ) {
    EXPECT_NEAR( earthradius( 0.0 ), 6378.137, 1e-6 );
    EXPECT_NEAR( earthradius( 90.0 ), 6356.7523, 1e-4 );
    EXPECT_NEAR( earthradius( -90.0 ), 6356.7523, 1e-4 );
    EXPECT_DOUBLE_EQ( earthradius( 45.0 ), earthradius( -45.0 ) );
}

TEST( NCPAGeographicLibraryTest, DmsStringHandlesNegativeFractionalDegrees ) {
    EXPECT_EQ( dms_str( -0.5 ), "-0d30'00.000\"" );
    EXPECT_EQ( dms_str( 34.5 ), "34d30'00.000\"" );
}

TEST( NCPAGeographicLibraryTest, IntersectionReturnsExpectedPoint ) {
    double lat3 = 0.0, lon3 = 0.0;
    intersection( 0.0, 0.0, 45.0, 0.0, 10.0, 315.0, lat3, lon3 );
    EXPECT_NEAR( lon3, 5.0, 1e-6 );
    EXPECT_GT( lat3, 4.9 );
}

TEST( NCPAGeographicLibraryTest, AzimuthAndMathAngleConversion ) {
    EXPECT_DOUBLE_EQ( math2az( 0.0 ), 90.0 );
    EXPECT_DOUBLE_EQ( math2az( 90.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( math2az( -300.0 ), 30.0 );
    EXPECT_DOUBLE_EQ( az2math( 90.0 ), 0.0 );
}
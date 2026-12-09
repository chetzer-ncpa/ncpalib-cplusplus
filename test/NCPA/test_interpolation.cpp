#include "NCPA/arrays.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/math.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <fstream>
#include <vector>

#include <gtest/gtest-spi.h>

#if NCPA_ENABLE_GSL
#  include "gsl/gsl_interp.h"
#  include "gsl/gsl_spline.h"
#  include "gsl/gsl_version.h"
#endif

using namespace testing;
using namespace NCPA::interpolation;
using namespace std;

#define _TEST_TITLE_ NCPAInterpolationLibraryTest

template<typename T>
T eval_cubic( double x, vector<T> coeffs ) {
    T f;
    for (auto e = 0; e < coeffs.size(); e++) {
        f += coeffs[ e ] * std::pow( x, (double)e );
    }
    return f;
}

template<typename T>
vector<T> make_cubic( vector<double>& x, vector<T>& coeffs ) {
    vector<T> out( x.size() );
    for (auto i = 0; i < x.size(); i++) {
        out[ i ] = eval_cubic( x[ i ], coeffs );
    }
    return out;
}

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {  // define stuff here
            x_lin  = { 0, 1, 2, 3, 4, 5 };
            f_lin  = { -1, 1, -1, 1, -1, 1 };
            cf_lin = NCPA::math::real2complex( f_lin, f_lin );

            x_cub      = NCPA::math::linspace( -5.0, 5.0, 101 );
            cub_coeffs = { 2.5, -3.1, -0.45, 1.239 };
            f_cub      = make_cubic( x_cub, cub_coeffs );
            ccub_coeffs
                = { NCPA::math::random_number<complex<double>>( -2.0, 2.0 ),
                    NCPA::math::random_number<complex<double>>( -2.0, 2.0 ),
                    NCPA::math::random_number<complex<double>>( -2.0, 2.0 ),
                    NCPA::math::random_number<complex<double>>( -2.0, 2.0 ) };
            cf_cub = make_cubic( x_cub, ccub_coeffs );

            cub_tol = 0.05;

            lanl_lin_spline_1d.fill( x_lin, f_lin );
            lanl_lin_spline_1d.ready();
            lanl_cub_spline_1d.fill( x_cub, f_cub );
            lanl_cub_spline_1d.ready();
            lanl_clin_spline_1d.fill( x_lin, cf_lin );
            lanl_clin_spline_1d.ready();
            lanl_ccub_spline_1d.fill( x_cub, cf_cub );
            lanl_ccub_spline_1d.ready();
#if NCPA_ENABLE_GSL
            gsl_lin_spline_1d
                = GSL::gsl_spline_1d<double, double>( gsl_interp_linear );
            gsl_lin_spline_1d.fill( x_lin, f_lin );
            gsl_lin_spline_1d.ready();

            gsl_clin_spline_1d = GSL::gsl_spline_1d<double, complex<double>>(
                gsl_interp_linear );
            gsl_clin_spline_1d.fill( x_lin, cf_lin );
            gsl_clin_spline_1d.ready();
#endif

            x2 = { 0, 1, 2, 3, 4 };
            y2 = { 0, 1, 2, 3, 4 };
            z2 = { 0, 1, 2, 3, 4 };
            f2d_x.resize2d( 5, 5 );
            f2d_y.resize2d( 5, 5 );
            f3d.resize3d( 5, 5, 5 );

            for (size_t i = 0; i < 5; i++) {
                double di = (double)i;
                vector<double> xrow { di, di, di, di, di };
                f2d_x[ i ] = xrow;
                f2d_y[ i ] = x2;
                for (size_t j = 0; j < 5; j++) {
                    f3d[ i ][ j ] = z2;
                }
            }

            lanl_natural_2d.init( 5, 5 );
            lanl_natural_2d.fill( x2, y2, f2d_x );
            lanl_natural_2d.ready();
            lanl_bicubic_2d.init( 5, 5 );
            lanl_bicubic_2d.fill( x2, y2, f2d_x );
            lanl_bicubic_2d.ready();
            lanl_hybrid_3d.init( 5, 5, 5 );
            lanl_hybrid_3d.fill( x2, y2, z2, f3d );
            lanl_hybrid_3d.ready();


        }  // void TearDown() override {}

        // declare stuff here
        vector<double> x_lin, f_lin;
        vector<double> x_cub, f_cub, cub_coeffs;
        vector<complex<double>> cf_lin, ccub_coeffs, cf_cub;
        LANL::linear_spline_1d<double, double> lanl_lin_spline_1d;
        LANL::linear_spline_1d<double, complex<double>> lanl_clin_spline_1d;
        LANL::natural_cubic_spline_1d<double, double> lanl_cub_spline_1d;
        LANL::natural_cubic_spline_1d<double, complex<double>>
            lanl_ccub_spline_1d;
#if NCPA_ENABLE_GSL
        GSL::gsl_spline_1d<double, double> gsl_lin_spline_1d;
        GSL::gsl_spline_1d<double, complex<double>> gsl_clin_spline_1d;
#endif
        double cub_tol = 0.01, nat_tol = 0.001, hyb_tol = 0.01;

        NCPA::arrays::vector2d_t<double> f2d_x, f2d_y;
        NCPA::arrays::vector3d_t<double> f3d;
        vector<double> x2, y2, z2;
        LANL::natural_spline_2d<double, double> lanl_natural_2d;
        LANL::bicubic_spline_2d<double, double> lanl_bicubic_2d;
        LANL::hybrid_spline_3d<double, double> lanl_hybrid_3d;

        stratified_spline_2d<double, double> strat;

        Interpolator1D<double, double> wrapper;
        Interpolator1D<double, complex<double>> cwrapper;
        Interpolator2D<double, double> wrapper2;
};

TEST_F( _TEST_TITLE_, LANLLinearInterpolationIsCorrect ) {
    for (size_t i = 0; i < 6; i++) {
        EXPECT_DOUBLE_EQ( lanl_lin_spline_1d.eval_f( x_lin[ i ] ),
                          f_lin[ i ] );
    }
    for (double d = 0.5; d < 5.0; d += 1.0) {
        EXPECT_DOUBLE_EQ( lanl_lin_spline_1d.eval_f( d ), 0.0 );
    }
}

TEST_F( _TEST_TITLE_, LANLLinearInterpolationOfComplexValuesIsCorrect ) {
    for (size_t i = 0; i < 6; i++) {
        std::complex<double> cval = lanl_clin_spline_1d.eval_f( x_lin[ i ] );
        EXPECT_DOUBLE_EQ( cval.real(), cf_lin[ i ].real() );
        EXPECT_DOUBLE_EQ( cval.imag(), cf_lin[ i ].imag() );
    }
    for (double d = 0.5; d < 5.0; d += 1.0) {
        std::complex<double> cval = lanl_clin_spline_1d.eval_f( d );
        EXPECT_DOUBLE_EQ( cval.real(), 0.0 );
        EXPECT_DOUBLE_EQ( cval.imag(), 0.0 );
    }
}

TEST_F( _TEST_TITLE_, LANLCubicSplineInterpolationAgreesWithinTolerance ) {
    for (size_t i = 0; i < x_cub.size(); i++) {
        EXPECT_DOUBLE_EQ( lanl_cub_spline_1d.eval_f( x_cub[ i ] ),
                          f_cub[ i ] );
    }
    for (double d  = NCPA::math::min( x_cub ); d <= NCPA::math::max( x_cub );
         d        += 0.1) {
        double expected = eval_cubic( d, cub_coeffs ),
               actual   = lanl_cub_spline_1d.eval_f( d );
        EXPECT_NEAR( actual, expected, std::abs( expected * cub_tol ) );
    }
}

TEST_F( _TEST_TITLE_,
        LANLComplexCubicSplineInterpolationAgreesWithinTolerance ) {
    for (size_t i = 0; i < x_cub.size(); i++) {
        EXPECT_NEAR( lanl_ccub_spline_1d.eval_f( x_cub[ i ] ).real(),
                     cf_cub[ i ].real(), 1e-12 );
        EXPECT_NEAR( lanl_ccub_spline_1d.eval_f( x_cub[ i ] ).imag(),
                     cf_cub[ i ].imag(), 1e-12 );
    }
    // std::ofstream testout( "lanl_cubic_spline_output.dat", ios_base::out );
    for (double d  = NCPA::math::min( x_cub ); d <= NCPA::math::max( x_cub );
         d        += 0.1) {
        complex<double> expected = eval_cubic( d, ccub_coeffs ),
                        actual   = lanl_ccub_spline_1d.eval_f( d );
        // testout << d << " " << expected << " " << actual << endl;
        EXPECT_NEAR( actual.real(), expected.real(),
                     std::abs( expected.real() * cub_tol ) );
        EXPECT_NEAR( actual.imag(), expected.imag(),
                     std::abs( expected.imag() * cub_tol ) );
    }
}

TEST_F( _TEST_TITLE_, LANL2DIsCorrect ) {
    EXPECT_NEAR( lanl_natural_2d.eval_f( 2.5, 2.5 ), 2.5, nat_tol );
    EXPECT_NEAR( lanl_natural_2d.eval_f( 1.5, 3.5 ), 1.5, nat_tol );
    EXPECT_NEAR( lanl_bicubic_2d.eval_f( 2.5, 2.5 ), 2.5, nat_tol );
    EXPECT_NEAR( lanl_bicubic_2d.eval_f( 1.5, 3.5 ), 1.5, nat_tol );
    lanl_natural_2d.clear();
    lanl_natural_2d.init( 5, 5 );
    lanl_natural_2d.fill( x2, y2, f2d_y );
    lanl_natural_2d.ready();
    lanl_bicubic_2d.clear();
    lanl_bicubic_2d.init( 5, 5 );
    lanl_bicubic_2d.fill( x2, y2, f2d_y );
    lanl_bicubic_2d.ready();
    EXPECT_NEAR( lanl_natural_2d.eval_f( 2.5, 2.5 ), 2.5, cub_tol );
    EXPECT_NEAR( lanl_natural_2d.eval_f( 1.5, 3.3 ), 3.3, cub_tol );
    EXPECT_NEAR( lanl_bicubic_2d.eval_f( 2.5, 2.5 ), 2.5, cub_tol );
    EXPECT_NEAR( lanl_bicubic_2d.eval_f( 1.5, 3.9 ), 3.9, cub_tol );
}

TEST_F( _TEST_TITLE_, Stratified2DIsCorrect ) {
    // strat = InterpolatorFactory<double,double>::build(
    // interpolator_2d_type_t::LANL_LINEAR_Y );
    strat = stratified_spline_2d<double, double>(
        stratified_axis_type_t { 0, interpolator_1d_type_t::LANL_LINEAR } );
    strat.init( 1, 5 );
    strat.fill( x2, y2, f2d_y );
    strat.ready();
    EXPECT_NEAR( strat.eval_f( 2.5, 2.5 ), 2.5, nat_tol );
    EXPECT_NEAR( strat.eval_f( 1.5, 3.5 ), 3.5, nat_tol );
    EXPECT_NEAR( strat.eval_f( -3.0, 3.5 ), 3.5, nat_tol );
    EXPECT_THROW( { strat.eval_f( 1.5, 6.5 ); }, std::logic_error );
}

TEST_F( _TEST_TITLE_, LANL3DIsCorrect ) {
    EXPECT_NEAR( lanl_hybrid_3d.eval_f( 2.5, 2.5, 2.5 ), 2.5, hyb_tol );
    EXPECT_NEAR( lanl_hybrid_3d.eval_f( 1.5, 3.5, 1.5 ), 1.5, hyb_tol );
    EXPECT_NEAR( lanl_hybrid_3d.eval_f( 1.2, 2.3, 3.4 ), 3.4, hyb_tol );
    EXPECT_NEAR( lanl_hybrid_3d.eval_f( 3.9, 3.9, 3.9 ), 3.9, hyb_tol );
}

#if NCPA_ENABLE_GSL
TEST_F( _TEST_TITLE_, GSLLinearInterpolationIsCorrect ) {
    for (size_t i = 0; i < 6; i++) {
        EXPECT_DOUBLE_EQ( gsl_lin_spline_1d.eval_f( x_lin[ i ] ), f_lin[ i ] );
    }
    for (double d = 0.5; d < 5.0; d += 1.0) {
        EXPECT_DOUBLE_EQ( gsl_lin_spline_1d.eval_f( d ), 0.0 );
    }
}

TEST_F( _TEST_TITLE_, GSLLinearInterpolationOfComplexValuesIsCorrect ) {
    for (size_t i = 0; i < 6; i++) {
        std::complex<double> cval = gsl_clin_spline_1d.eval_f( x_lin[ i ] );
        EXPECT_DOUBLE_EQ( cval.real(), cf_lin[ i ].real() );
        EXPECT_DOUBLE_EQ( cval.imag(), cf_lin[ i ].imag() );
    }
    for (double d = 0.5; d < 5.0; d += 1.0) {
        std::complex<double> cval = gsl_clin_spline_1d.eval_f( d );
        EXPECT_DOUBLE_EQ( cval.real(), 0.0 );
        EXPECT_DOUBLE_EQ( cval.imag(), 0.0 );
    }
}
#endif

TEST_F( _TEST_TITLE_, InterpolatorWrapperWorksCorrectlyWithExtrapolation ) {
    wrapper = InterpolatorFactory<double, double>::build(
        interpolator_1d_type_t::LANL_LINEAR );
    wrapper.set_extrapolation( extrapolator_1d_type_t::LINEAR )
        .init( 6 )
        .fill( x_lin, f_lin )
        .ready();
    for (size_t i = 0; i < 6; i++) {
        EXPECT_DOUBLE_EQ( wrapper.eval_f( x_lin[ i ] ), f_lin[ i ] );
    }
    for (double d = 0.5; d < 5.0; d += 1.0) {
        EXPECT_DOUBLE_EQ( wrapper.eval_f( d ), 0.0 );
    }
    EXPECT_DOUBLE_EQ( wrapper.eval_f( -1.0 ), -3.0 );
    EXPECT_DOUBLE_EQ( wrapper.eval_f( 6.0 ), 3.0 );
}

TEST_F( _TEST_TITLE_,
        ComplexInterpolatorWrapperWorksCorrectlyWithExtrapolation ) {
    cwrapper = InterpolatorFactory<double, complex<double>>::build(
        interpolator_1d_type_t::LANL_LINEAR );
    cwrapper.set_extrapolation( extrapolator_1d_type_t::LINEAR )
        .init( 6 )
        .fill( x_lin, cf_lin )
        .ready();
    for (size_t i = 0; i < 6; i++) {
        std::complex<double> cval = cwrapper.eval_f( x_lin[ i ] );
        EXPECT_DOUBLE_EQ( cval.real(), cf_lin[ i ].real() );
        EXPECT_DOUBLE_EQ( cval.imag(), cf_lin[ i ].imag() );
    }
    for (double d = 0.5; d < 5.0; d += 1.0) {
        std::complex<double> cval = cwrapper.eval_f( d );
        EXPECT_DOUBLE_EQ( cval.real(), 0.0 );
        EXPECT_DOUBLE_EQ( cval.imag(), 0.0 );
    }
    EXPECT_DOUBLE_EQ( cwrapper.eval_f( -1.0 ).real(), -3.0 );
    EXPECT_DOUBLE_EQ( cwrapper.eval_f( 6.0 ).real(), 3.0 );
    EXPECT_DOUBLE_EQ( cwrapper.eval_f( -1.0 ).imag(), -3.0 );
    EXPECT_DOUBLE_EQ( cwrapper.eval_f( 6.0 ).imag(), 3.0 );
}

TEST_F( _TEST_TITLE_, Stratified2DWrapperIsCorrect ) {
    wrapper2 = InterpolatorFactory<double, double>::build(
        interpolator_2d_type_t::STRATIFIED,
        interpolator_1d_type_t::LANL_LINEAR, 0 );
    // strat = stratified_spline_2d<double,double>(
    // stratified_axis_type_t{0,interpolator_1d_type_t::LANL_LINEAR} );
    wrapper2.init( 1, 5 );
    wrapper2.fill( x2, y2, f2d_y );
    wrapper2.ready();
    EXPECT_NEAR( wrapper2.eval_f( 2.5, 2.5 ), 2.5, nat_tol );
    EXPECT_NEAR( wrapper2.eval_f( 1.5, 3.5 ), 3.5, nat_tol );
    
    EXPECT_NEAR( wrapper2.eval_f( -3.0, 3.5 ), 3.5, nat_tol );
    EXPECT_THROW( { wrapper2.eval_f( 1.5, 6.5 ); }, std::logic_error );
}

///////////////////////////////////////////////////
// New dimension-agnostic Interpolator API tests

TEST_F( _TEST_TITLE_, NewInterpolatorDefaultCopyIsSafe ) {
    Interpolator<double> empty_r;
    Interpolator<double> copy_r( empty_r );
    EXPECT_FALSE( static_cast<bool>( copy_r ) );
    EXPECT_EQ( copy_r.dimensions(), 0u );
    EXPECT_EQ( copy_r.size(), 0u );

    Interpolator<std::complex<double>> empty_c;
    Interpolator<std::complex<double>> copy_c( empty_c );
    EXPECT_FALSE( static_cast<bool>( copy_c ) );
    EXPECT_EQ( copy_c.dimensions(), 0u );
    EXPECT_EQ( copy_c.size(), 0u );
}

TEST_F( _TEST_TITLE_, NewInterpolatorDimensionsAndFactoryMatch ) {
    EXPECT_EQ( dimensions( interpolator_type_t::NEAREST_NEIGHBOR ), 1u );
    EXPECT_EQ( dimensions( interpolator_type_t::LANL_LINEAR ), 1u );
    EXPECT_EQ( dimensions( interpolator_type_t::LANL_CUBIC ), 1u );
    EXPECT_EQ( dimensions( interpolator_type_t::NEAREST_NEIGHBOR_2D ), 2u );
    EXPECT_EQ( dimensions( interpolator_type_t::LANL_NATURAL_2D ), 2u );
    EXPECT_EQ( dimensions( interpolator_type_t::LANL_BICUBIC_2D ), 2u );
    EXPECT_EQ( dimensions( interpolator_type_t::LANL_HYBRID_3D ), 3u );

    EXPECT_TRUE( NewInterpolatorFactory::can_build(
        interpolator_type_t::NEAREST_NEIGHBOR ) );
    EXPECT_TRUE( NewInterpolatorFactory::can_build(
        interpolator_type_t::NEAREST_NEIGHBOR_2D ) );
    EXPECT_TRUE( NewInterpolatorFactory::can_build(
        interpolator_type_t::LANL_LINEAR ) );
    EXPECT_TRUE( NewInterpolatorFactory::can_build(
        interpolator_type_t::LANL_CUBIC ) );
    EXPECT_TRUE( NewInterpolatorFactory::can_build(
        interpolator_type_t::LANL_NATURAL_2D ) );
    EXPECT_TRUE( NewInterpolatorFactory::can_build(
        interpolator_type_t::LANL_BICUBIC_2D ) );
    EXPECT_TRUE( NewInterpolatorFactory::can_build(
        interpolator_type_t::LANL_HYBRID_3D ) );
}

TEST_F( _TEST_TITLE_, NewInterpolatorNearestNeighbor1DAnd2DWork ) {
    Interpolator<double> nn( interpolator_type_t::NEAREST_NEIGHBOR );
    nn.fill( std::vector<double> { 0.0, 1.0, 2.0, 3.0 },
             std::vector<double> { 10.0, 20.0, 40.0, 70.0 } );
    nn.ready();
    EXPECT_DOUBLE_EQ( nn.eval_f( 0.4 ), 10.0 );
    EXPECT_DOUBLE_EQ( nn.eval_f( 0.6 ), 20.0 );
    EXPECT_DOUBLE_EQ( nn.eval_df( 1.5 ), 20.0 );
    EXPECT_DOUBLE_EQ( nn.eval_f( -5.0 ), 10.0 );
    EXPECT_DOUBLE_EQ( nn.eval_df( -5.0 ), 0.0 );

    Interpolator<double> nn2( interpolator_type_t::NEAREST_NEIGHBOR_2D );
    std::vector<double> x { 0.0, 1.0, 2.0 };
    std::vector<double> y { 0.0, 2.0, 4.0 };
    NCPA::arrays::SmartArray<2, double> f( 3, 3 );
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
            f.at( i, j ) = 10.0 * x[ i ] + y[ j ];
        }
    }
    nn2.fill( x, y, f );
    nn2.ready();
    EXPECT_EQ( nn2.dimensions(), 2u );
    EXPECT_DOUBLE_EQ( nn2.eval_f( 0.8, 3.5 ), 14.0 );
    EXPECT_DOUBLE_EQ( nn2.eval_f( -1.0, 10.0 ), 4.0 );
}

TEST_F( _TEST_TITLE_, NewInterpolatorLANL1DRealComplexAndExtrapolationWork ) {
    Interpolator<double> lin( interpolator_type_t::LANL_LINEAR );
    lin.fill( x_lin, f_lin );
    lin.ready();
    for (size_t i = 0; i < x_lin.size(); ++i) {
        EXPECT_DOUBLE_EQ( lin.eval_f( x_lin[ i ] ), f_lin[ i ] );
    }
    EXPECT_DOUBLE_EQ( lin.eval_f( 0.5 ), 0.0 );
    EXPECT_DOUBLE_EQ( lin.eval_df( 0.5 ), 2.0 );

    // Extrapolation modes
    lin.set_extrapolator( extrapolator_type::CONSTANT );
    EXPECT_DOUBLE_EQ( lin.eval_f( -2.0 ), -1.0 );
    EXPECT_DOUBLE_EQ( lin.eval_df( -2.0 ), 0.0 );
    lin.set_extrapolator( extrapolator_type::ZERO );
    EXPECT_DOUBLE_EQ( lin.eval_f( -2.0 ), 0.0 );
    EXPECT_DOUBLE_EQ( lin.eval_df( -2.0 ), 0.0 );
    lin.set_extrapolator( extrapolator_type::FORBIDDEN );
    EXPECT_THROW( { (void)lin.eval_f( -2.0 ); }, ExtrapolationForbidden );
    lin.set_extrapolator( extrapolator_type::PERIODIC );
    EXPECT_NEAR( lin.eval_f( 5.5 ), lin.eval_f( 0.5 ), 1e-12 );

    // Cubic 1D + float instantiation
    Interpolator<double> cub( interpolator_type_t::LANL_CUBIC );
    cub.fill( x_cub, f_cub );
    cub.ready();
    EXPECT_NEAR( cub.eval_f( 0.35 ), eval_cubic( 0.35, cub_coeffs ), 1e-3 );

    Interpolator<float> cubf( interpolator_type_t::LANL_CUBIC );
    cubf.fill( std::vector<float> { 0.0f, 1.0f, 2.0f, 3.0f },
               std::vector<float> { 0.0f, 2.0f, 4.0f, 6.0f } );
    EXPECT_NEAR( cubf.eval_f( 1.5f ), 3.0f, 1e-4f );

    // Complex 1D
    Interpolator<std::complex<double>> linc( interpolator_type_t::LANL_LINEAR );
    linc.fill( x_lin, cf_lin );
    linc.ready();
    auto cv = linc.eval_f( 0.5 );
    EXPECT_NEAR( cv.real(), 0.0, 1e-12 );
    EXPECT_NEAR( cv.imag(), 0.0, 1e-12 );
    Interpolator<std::complex<double>> linc_copy( linc );
    EXPECT_NEAR( linc_copy.eval_f( 1.0 ).real(), 1.0, 1e-12 );
    EXPECT_NEAR( linc_copy.eval_f( 1.0 ).imag(), 1.0, 1e-12 );
}

TEST_F( _TEST_TITLE_, NewInterpolatorLANL2DNaturalAndBicubicWork ) {
    // Rectangular nx=6 > ny=4 grid on NaturalSpline2D
    Interpolator<double> nat2( interpolator_type_t::LANL_NATURAL_2D );
    std::vector<double> xr { 0.0, 1.0, 2.0, 3.0, 4.0, 5.0 };
    std::vector<double> yr { 0.0, 1.0, 2.0, 3.0 };
    std::vector<std::vector<double>> fr( 6, std::vector<double>( 4 ) );
    for (size_t i = 0; i < 6; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            fr[ i ][ j ] = 2.0 * xr[ i ] + 3.0 * yr[ j ] + 1.0;
        }
    }
    nat2.fill( xr, yr, fr );
    EXPECT_NEAR( nat2.eval_f( 4.5, 2.5 ), 2.0 * 4.5 + 3.0 * 2.5 + 1.0, 1e-10 );
    EXPECT_NEAR( nat2.eval_df( 4.5, 2.5, 0 ), 2.0, 1e-10 );
    EXPECT_NEAR( nat2.eval_df( 4.5, 2.5, 1 ), 3.0, 1e-10 );
    // Partial clamping: x clamped -> df/dx == 0, df/dy == 3
    EXPECT_DOUBLE_EQ( nat2.eval_df( 10.0, 1.5, 0 ), 0.0 );
    EXPECT_NEAR( nat2.eval_df( 10.0, 1.5, 1 ), 3.0, 1e-10 );

    // Bicubic 2D: exact on bilinear surfaces including non-uniform grids
    Interpolator<double> bic2( interpolator_type_t::LANL_BICUBIC_2D );
    std::vector<double> xnu { 0.0, 0.3, 1.1, 2.5, 4.0 };
    std::vector<double> ynu { -1.0, 0.0, 0.7, 2.2, 5.0 };
    NCPA::arrays::SmartArray<2, double> fbilin( 5, 5 );
    for (size_t i = 0; i < 5; ++i) {
        for (size_t j = 0; j < 5; ++j) {
            fbilin.at( i, j )
                = 2.0 * xnu[ i ] + 3.0 * ynu[ j ] - 1.5 * xnu[ i ] * ynu[ j ]
                + 5.0;
        }
    }
    bic2.fill( xnu, ynu, fbilin );
    EXPECT_NEAR( bic2.eval_f( 1.8, 1.45 ),
                 2.0 * 1.8 + 3.0 * 1.45 - 1.5 * 1.8 * 1.45 + 5.0, 1e-12 );
    EXPECT_NEAR( bic2.eval_df( 1.8, 1.45, 0 ), 2.0 - 1.5 * 1.45, 1e-12 );
    EXPECT_NEAR( bic2.eval_df( 1.8, 1.45, 1 ), 3.0 - 1.5 * 1.8, 1e-12 );
    EXPECT_NEAR( bic2.eval_ddf( 1.8, 1.45, 0, 1 ), -1.5, 1e-12 );
    EXPECT_THROW(
        { (void)bic2.eval_dddf( 1.8, 1.45, 0, 0, 0 ); },
        UnsupportedDerivative );

    // Complex 2D
    Interpolator<std::complex<double>> nat2c(
        interpolator_type_t::LANL_NATURAL_2D );
    NCPA::arrays::SmartArray<2, std::complex<double>> fc( 5, 5 );
    for (size_t i = 0; i < 5; ++i) {
        for (size_t j = 0; j < 5; ++j) {
            fc.at( i, j ) = { 2.0 * x2[ i ], -3.0 * y2[ j ] };
        }
    }
    nat2c.fill( x2, y2, fc );
    auto cv2 = nat2c.eval_f( 1.5, 2.5 );
    EXPECT_NEAR( cv2.real(), 3.0, 1e-10 );
    EXPECT_NEAR( cv2.imag(), -7.5, 1e-10 );
}

TEST_F( _TEST_TITLE_, NewInterpolatorLANLHybrid3DWorks ) {
    Interpolator<double> h3( interpolator_type_t::LANL_HYBRID_3D );
    NCPA::arrays::SmartArray<3, double> f( 5, 5, 5 );
    for (size_t i = 0; i < 5; ++i) {
        for (size_t j = 0; j < 5; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                f.at( i, j, k )
                    = 2.0 * x2[ i ] + 3.0 * y2[ j ] + 4.0 * z2[ k ] + 1.0;
            }
        }
    }
    h3.fill( x2, y2, z2, f );
    h3.ready();
    EXPECT_EQ( h3.dimensions(), 3u );
    EXPECT_EQ( h3.size(), 125u );
    EXPECT_NEAR( h3.eval_f( 2.5, 2.5, 2.5 ),
                 2.0 * 2.5 + 3.0 * 2.5 + 4.0 * 2.5 + 1.0, 1e-10 );
    EXPECT_NEAR( h3.eval_df( 2.5, 2.5, 2.5, 0 ), 2.0, 1e-10 );
    EXPECT_NEAR( h3.eval_df( 2.5, 2.5, 2.5, 1 ), 3.0, 1e-10 );
    EXPECT_NEAR( h3.eval_df( 2.5, 2.5, 2.5, 2 ), 4.0, 1e-10 );
    EXPECT_THROW(
        { (void)h3.eval_dddf( 2.5, 2.5, 2.5, 0, 0, 0 ); },
        UnsupportedDerivative );

    // Asymmetric 3D surface verifying _dfdy_slopes is used for df/dy & d2f/dydz
    std::vector<double> xa( 9 ), ya( 9 ), za( 9 );
    for (size_t i = 0; i < 9; ++i) {
        xa[ i ] = 0.5 * i;
        ya[ i ] = 0.5 * i;
        za[ i ] = 0.25 * i;
    }
    NCPA::arrays::SmartArray<3, double> fa( 9, 9, 9 );
    for (size_t i = 0; i < 9; ++i) {
        for (size_t j = 0; j < 9; ++j) {
            for (size_t k = 0; k < 9; ++k) {
                fa.at( i, j, k ) = 100.0 * xa[ i ] * std::sin( za[ k ] )
                                 + ya[ j ] * std::cos( za[ k ] );
            }
        }
    }
    Interpolator<double> h3a( interpolator_type_t::LANL_HYBRID_3D );
    h3a.fill( xa, ya, za, fa );
    EXPECT_NEAR( h3a.eval_df( 1.7, 2.2, 0.875, 1 ), std::cos( 0.875 ), 1e-4 );
    EXPECT_NEAR( h3a.eval_ddf( 1.7, 2.2, 0.875, 1, 2 ), -std::sin( 0.875 ),
                 1e-3 );

    // Complex 3D
    Interpolator<std::complex<double>> h3c(
        interpolator_type_t::LANL_HYBRID_3D );
    NCPA::arrays::SmartArray<3, std::complex<double>> fc( 5, 5, 5 );
    for (size_t i = 0; i < 5; ++i) {
        for (size_t j = 0; j < 5; ++j) {
            for (size_t k = 0; k < 5; ++k) {
                fc.at( i, j, k ) = { x2[ i ] + y2[ j ], 2.0 * z2[ k ] };
            }
        }
    }
    h3c.fill( x2, y2, z2, fc );
    auto c3 = h3c.eval_f( 2.5, 1.5, 3.5 );
    EXPECT_NEAR( c3.real(), 4.0, 1e-10 );
    EXPECT_NEAR( c3.imag(), 7.0, 1e-10 );
}

#if NCPA_ENABLE_GSL
TEST_F( _TEST_TITLE_, NewInterpolatorGSLDeepCopyAndEvalWork ) {
    Interpolator<double> g( interpolator_type_t::GSL_CUBIC );
    g.fill( x_cub, f_cub );
    g.ready();
    Interpolator<double> g_copy( g );
    EXPECT_NEAR( g_copy.eval_f( 0.35 ), eval_cubic( 0.35, cub_coeffs ), 1e-3 );
    EXPECT_THROW( { (void)g_copy.eval_dddf( 0.35 ); }, UnsupportedDerivative );
}
#endif

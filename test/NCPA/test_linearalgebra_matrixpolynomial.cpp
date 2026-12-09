#include "NCPA/gtest.hpp"
#include "NCPA/linearalgebra.hpp"
#include "NCPA/math.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <stdexcept>
#include <vector>

#include <gtest/gtest-spi.h>

using namespace testing;
using namespace std;
using namespace NCPA::linear;

typedef double test_t;

#define _TEST_TITLE_ NCPALinearAlgebraLibraryMatrixPolynomialTest

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {
            densemat = MatrixFactory<test_t>::build( matrix_t::DENSE );
            bdmat    = MatrixFactory<test_t>::build( matrix_t::BAND_DIAGONAL );
            symmat   = MatrixFactory<test_t>::build( matrix_t::SYMMETRIC );
        }

        Matrix<test_t> densemat, bdmat, symmat;
        size_t order = 5;
};

static void setup_mat( Matrix<test_t>& mat, bool setsub = true ) {
    mat.resize( 8, 8 )
        .set_diagonal( { 1, 2, 3, 4, 5, 6, 7, 8 } )
        .set_diagonal( { 1, -1, 1, -1, 1, -1, 1 }, 1 );
    if (setsub) {
        mat.set_diagonal( { 2, 0, -2, 0, 2, 0, -2 }, -1 );
    }
}

static vector<Matrix<test_t>> make_polynomial_vector( const Matrix<test_t>& mat,
                                                      size_t order ) {
    vector<Matrix<test_t>> polyv( order );
    polyv[ 0 ] = mat;
    for (size_t i = 1; i < order; ++i) {
        polyv[ i ] = polyv[ i - 1 ] * polyv[ 0 ];
    }
    return polyv;
}

TEST_F( _TEST_TITLE_, DenseMatPolyWorks ) {
    setup_mat( densemat );
    auto control = make_polynomial_vector( densemat, order );
    MatrixPolynomial<test_t> poly( densemat, order );
    EXPECT_EQ( poly.order(), order );
    for (size_t i = 1; i <= order; ++i) {
        EXPECT_TRUE( poly.power( i ) == control[ i - 1 ] );
    }
    EXPECT_THROW( { (void)poly.power( 0 ); }, std::out_of_range );
}

TEST_F( _TEST_TITLE_, BandDiagonalMatPolyWorks ) {
    setup_mat( bdmat );
    auto control = make_polynomial_vector( bdmat, order );
    MatrixPolynomial<test_t> poly;
    poly.set_base( bdmat ).compute( order );
    EXPECT_EQ( poly.order(), order );
    for (size_t i = 1; i <= order; ++i) {
        EXPECT_TRUE( poly.power( i ) == control[ i - 1 ] );
    }
}

TEST_F( _TEST_TITLE_, SymmetricMatPolyWorks ) {
    setup_mat( symmat, false );
    auto control = make_polynomial_vector( symmat, order );
    MatrixPolynomial<test_t> poly( symmat, order );
    EXPECT_EQ( poly.order(), order );
    for (size_t i = 1; i <= order; ++i) {
        EXPECT_TRUE( poly.power( i ) == control[ i - 1 ] );
    }
}

TEST_F( _TEST_TITLE_, ScaleAndSumWorks ) {
    setup_mat( bdmat );
    MatrixPolynomial<test_t> poly( bdmat );
    vector<test_t> coeffs { 2.0, -1.5, 0.5, -0.25 };
    Matrix<test_t> got = poly.scale_and_sum( coeffs );
    Matrix<test_t> expected = bdmat;
    expected.identity().scale( coeffs[ 0 ] );
    Matrix<test_t> p = bdmat;
    for (size_t i = 1; i < coeffs.size(); ++i) {
        expected += p * coeffs[ i ];
        p *= bdmat;
    }
    EXPECT_TRUE( got == expected );
}

TEST_F( _TEST_TITLE_, BlockMatrixPolynomialWorks ) {
    BlockMatrix<test_t> bm( 2, 2, 3, 3, matrix_t::BAND_DIAGONAL );
    bm.identity().set( 0, 1, 1.5 ).set( 3, 4, -2.0 );
    BlockMatrixPolynomial<test_t> bpoly( bm, 3 );
    EXPECT_EQ( bpoly.order(), 3u );
    EXPECT_TRUE( bpoly.get( 1 ) == bm );
    EXPECT_TRUE( bpoly.get( 2 ) == ( bm * bm ) );
    EXPECT_TRUE( bpoly.get( 3 ) == ( bm * bm * bm ) );
    EXPECT_THROW( { (void)bpoly.get( 0 ); }, std::out_of_range );
}

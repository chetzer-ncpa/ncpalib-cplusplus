#include "NCPA/arrays.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/math.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <complex>
#include <iterator>
#include <list>
#include <numbers>
#include <sstream>

using namespace std;
using namespace NCPA::arrays;
using namespace testing;

#define _TEST_TITLE_ NCPAArraysLibraryTest

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {
            // cout << "Setting dims" << endl;
            dims = { 5, 4, 3 };
            // cout << "Setting d1" << endl;
            d1   = vector<double> { 4.2, 3.1, 2.0 };
            // cout << "Setting d2" << endl;
            d2   = { d1, d1 };
            // cout << "Setting d3" << endl;
            d3   = { d2, d2, d2 };
            // cout << "Done" << endl;
            sv.resize( dims );
            sa.resize( dims );

            for (auto i = 0; i < dims[ 0 ]; ++i) {
                for (auto j = 0; j < dims[ 1 ]; ++j) {
                    for (auto k = 0; k < dims[ 2 ]; ++k) {
                        sa( i, j, k ) = i * 100 + j * 10 + k;
                        sv( i, j, k ) = i * 100 + j * 10 + k;
                    }
                }
            }
        }

        ndvector<1, double> d1;
        ndvector<2, double> d2;
        ndvector<3, double> d3;
        details::_dimarray dims;

        SmartVector<int> sv;
        SmartArray<3, int> sa;
};

TEST_F( _TEST_TITLE_, ZerosCreatesArray ) {
    double *testArray    = zeros<double>( 5 );
    double shouldBe[ 5 ] = { 0.0, 0.0, 0.0, 0.0, 0.0 };
    ASSERT_ARRAY_EQ( 5, testArray, shouldBe );
    // for (auto i = 0; i < 10; i++) {
    // 	EXPECT_EQ( testArray[i], 0.0 );
    // }
    delete[] testArray;
}

TEST_F( _TEST_TITLE_, ZerosCreates2DArray ) {
    double **testArray = zeros<double>( 10, 5 );
    for (auto i = 0; i < 10; i++) {
        for (auto j = 0; j < 5; j++) {
            EXPECT_EQ( testArray[ i ][ j ], 0.0 );
        }
    }
}

TEST_F( _TEST_TITLE_, FreeArray2DFreesArrayWithoutError ) {
    double **testArray = zeros<double>( 10, 5 );
    free_array( testArray, 10, 5 );
    EXPECT_EQ( testArray, nullptr );
}

TEST_F( _TEST_TITLE_, ZerosCreates3DArray ) {
    double ***testArray = zeros<double>( 10, 5, 3 );
    for (auto i = 0; i < 10; i++) {
        for (auto j = 0; j < 5; j++) {
            for (auto k = 0; k < 3; k++) {
                EXPECT_EQ( testArray[ i ][ j ][ k ], 0.0 );
            }
        }
    }
}

TEST_F( _TEST_TITLE_, FreeArray3DFreesArrayWithoutError ) {
    double ***testArray = zeros<double>( 10, 5, 3 );
    free_array( testArray, 10, 5, 3 );
    ASSERT_EQ( testArray, nullptr );
}

TEST_F( _TEST_TITLE_, IndexVectorCreatesExpectedVectors ) {
    vector<int> testArray = index_vector<int>( 5 );
    for (int i = 0; i < 5; i++) {
        EXPECT_EQ( i, testArray[ i ] );
    }
    vector<double> testArray2 = index_vector<double>( 5 );
    for (int i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( (double)i, testArray2[ i ] );
    }
}

TEST_F( _TEST_TITLE_, IndexVectorCreatesExpectedVectorsWithOffset ) {
    int offset            = 2;
    vector<int> testArray = index_vector<int>( 5, offset );
    for (int i = 0; i < 5; i++) {
        EXPECT_EQ( i + offset, testArray[ i ] );
    }
    vector<double> testArray2 = index_vector<double>( 5, (double)offset );
    for (int i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( (double)( i + offset ), testArray2[ i ] );
    }
}

TEST_F( _TEST_TITLE_, CircShiftShiftsForward ) {
    vector<int> inds  = index_vector<int>( 5 );
    int *testArray    = &inds[ 0 ];
    int shouldBe[ 5 ] = { 2, 3, 4, 0, 1 };
    circshift( testArray, 5, 2, testArray );
    EXPECT_ARRAY_EQ( 5, testArray, shouldBe );
}

TEST_F( _TEST_TITLE_, CircShiftShiftsBackward ) {
    vector<int> inds  = index_vector<int>( 5 );
    int *testArray    = &inds[ 0 ];
    int shouldBe[ 5 ] = { 3, 4, 0, 1, 2 };
    circshift( testArray, 5, -2, testArray );
    EXPECT_ARRAY_EQ( 5, testArray, shouldBe );
}

TEST_F( _TEST_TITLE_, CircShiftZeroDoesNotShift ) {
    vector<int> inds  = index_vector<int>( 5 );
    int *testArray    = &inds[ 0 ];
    int shouldBe[ 5 ] = { 0, 1, 2, 3, 4 };
    circshift( testArray, 5, 0, testArray );
    EXPECT_ARRAY_EQ( 5, testArray, shouldBe );
}

TEST_F( _TEST_TITLE_, FillArray2DSetsValuesCorrectly ) {
    double **testArray = zeros<double>( 10, 5 );
    fill( testArray, 10, 5, 4.5 );
    for (auto i = 0; i < 10; i++) {
        for (auto j = 0; j < 5; j++) {
            EXPECT_DOUBLE_EQ( testArray[ i ][ j ], 4.5 );
        }
    }
    free_array( testArray, 10, 5 );
}

TEST_F( _TEST_TITLE_, FillArray3DSetsValuesCorrectly ) {
    double ***testArray = zeros<double>( 10, 5, 3 );
    fill( testArray, 10, 5, 3, 4.5 );
    for (auto i = 0; i < 10; i++) {
        for (auto j = 0; j < 5; j++) {
            for (auto k = 0; k < 3; k++) {
                EXPECT_DOUBLE_EQ( testArray[ i ][ j ][ k ], 4.5 );
            }
        }
    }
    free_array( testArray, 10, 5, 3 );
}

TEST_F( _TEST_TITLE_, ReverseReversesOrder ) {
    vector<double> testVector = index_vector<double>( 11 );
    double *testArray         = zeros<double>( 11 );
    std::copy( testVector.cbegin(), testVector.cend(), testArray );
    std::reverse( testVector.begin(), testVector.end() );
    NCPA::arrays::reverse( testArray, 11, testArray );
    EXPECT_ARRAY_DOUBLE_EQ( 11, testArray, testVector );
}

TEST_F( _TEST_TITLE_, ReverseReversesOrderPartially ) {
    vector<double> testVector = index_vector<double>( 11 );
    double *testArray         = zeros<double>( 11 );
    std::copy( testVector.cbegin(), testVector.cend(), testArray );
    std::reverse( testVector.begin(), testVector.begin() + 5 );
    NCPA::arrays::reverse( testArray, 5, testArray );
    EXPECT_ARRAY_DOUBLE_EQ( 11, testArray, testVector );
}

TEST_F( _TEST_TITLE_, AsArrayLinksToVector ) {
    std::vector<int> vi = { 0, 1, 2, 3, 4 };
    int *pi             = as_array( vi );
    for (auto i = 0; i < 5; i++) {
        ASSERT_EQ( pi[ i ], vi[ i ] );
    }
    vi[ 0 ] = 5;
    for (auto i = 0; i < 5; i++) {
        ASSERT_EQ( pi[ i ], vi[ i ] );
    }
}

TEST_F( _TEST_TITLE_, SortPermutationCreatedProperly ) {
    std::vector<int> unsorted { 1, 4, 2, -1, 5, -3, -3 };
    std::vector<size_t> perm_expected { 5, 6, 3, 0, 2, 1, 4 };
    auto perm = sort_permutation(
        unsorted, []( int const& a, int const& b ) { return a < b; } );
    EXPECT_ARRAY_EQ( perm.size(), perm, perm_expected );
}

TEST_F( _TEST_TITLE_, SortPermutationIncreasingCreatedProperly ) {
    std::vector<int> unsorted { 1, 4, 2, -1, 5, -3, -3 };
    std::vector<size_t> perm_expected { 5, 6, 3, 0, 2, 1, 4 };
    auto perm = sort_permutation_increasing( unsorted );
    EXPECT_ARRAY_EQ( perm.size(), perm, perm_expected );
}

TEST_F( _TEST_TITLE_, SortPermutationDecreasingCreatedProperly ) {
    std::vector<int> unsorted { 1, 4, 2, -1, 5, -3, -3 };
    std::vector<size_t> perm_expected { 4, 1, 2, 0, 3, 5, 6 };
    auto perm = sort_permutation_decreasing( unsorted );
    EXPECT_ARRAY_EQ( perm.size(), perm, perm_expected );
}

TEST_F( _TEST_TITLE_, SortPermutationAppliedProperly ) {
    std::vector<int> unsorted { 1, 4, 2, -1, 5, -3, -3 };
    std::vector<double> orig { 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
    std::vector<double> sorted_expected { 5.0, 6.0, 3.0, 0.0, 2.0, 1.0, 4.0 };
    auto perm = sort_permutation(
        unsorted, []( int const& a, int const& b ) { return a < b; } );
    auto sorted = apply_permutation( orig, perm );
    EXPECT_ARRAY_DOUBLE_EQ( perm.size(), sorted, sorted_expected );
}

TEST_F( _TEST_TITLE_, SortPermutationAppliedProperlyInPlace ) {
    std::vector<int> unsorted { 1, 4, 2, -1, 5, -3, -3 };
    std::vector<double> orig { 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
    std::vector<double> sorted_expected { 5.0, 6.0, 3.0, 0.0, 2.0, 1.0, 4.0 };
    auto perm = sort_permutation(
        unsorted, []( int const& a, int const& b ) { return a < b; } );
    apply_permutation_in_place( orig, perm );
    EXPECT_ARRAY_DOUBLE_EQ( perm.size(), orig, sorted_expected );
}

TEST_F( _TEST_TITLE_, DoubleSortPermutationCreatedProperly ) {
    std::vector<int> unsorted1 { 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 4, 4, 5 };
    std::vector<int> unsorted2 { 2, 1, 3, 4, 0, 0, 1, 2, 4, 3, 2, 2, 1 };
    std::vector<size_t> perm_expected { 1, 0, 2, 4,  5,  3, 6,
                                        7, 9, 8, 10, 11, 12 };
    auto perm = sort_permutation_increasing( unsorted1, unsorted2 );
    EXPECT_ARRAY_EQ( perm.size(), perm, perm_expected );
}

TEST_F( _TEST_TITLE_, DoubleSortPermutationDecreasingCreatedProperly ) {
    std::vector<int> unsorted1 { 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 4, 4, 5 };
    std::vector<int> unsorted2 { 2, 1, 3, 4, 0, 0, 1, 2, 4, 3, 2, 2, 1 };
    std::vector<size_t> perm_expected { 12, 10, 11, 8, 9, 7, 6,
                                        3,  4,  5,  2, 0, 1 };
    auto perm = sort_permutation_decreasing( unsorted1, unsorted2 );
    EXPECT_ARRAY_EQ( perm.size(), perm, perm_expected );
}

TEST_F( _TEST_TITLE_, AddVectorsWorksCorrectly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 8, 0.0, 1.0 );
    vector<double> z = add_vectors( x, y );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] + y[ i ], z[ i ] );
    }
    for (auto i = 5; i < 8; i++) {
        EXPECT_DOUBLE_EQ( y[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, AddVectorsCommutesForVectors ) {
    vector<double> x  = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y  = NCPA::math::random_numbers<double>( 8, 0.0, 1.0 );
    vector<double> z1 = add_vectors( x, y );
    vector<double> z2 = add_vectors( y, x );
    EXPECT_ARRAY_DOUBLE_EQ( 8, z1, z2 );
}

TEST_F( _TEST_TITLE_, AddArraysWorksCorrectly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double *z        = NCPA::arrays::zeros<double>( 5 );
    add_arrays( 5, &x[ 0 ], &y[ 0 ], z );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] + y[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, AddArraysCommutes ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double *z1       = NCPA::arrays::zeros<double>( 5 );
    double *z2       = NCPA::arrays::zeros<double>( 5 );
    add_arrays( 5, &x[ 0 ], &y[ 0 ], z1 );
    add_arrays( 5, &y[ 0 ], &x[ 0 ], z2 );
    EXPECT_ARRAY_DOUBLE_EQ( 5, z1, z2 );
}

TEST_F( _TEST_TITLE_, DivideVectorsWorksCorrectly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 8, 0.1, 1.0 );
    vector<double> z = divide_vectors( x, y );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] / y[ i ], z[ i ] );
    }
    for (auto i = 5; i < 8; i++) {
        EXPECT_DOUBLE_EQ( z[ i ], 0.0 );
    }
}

TEST_F( _TEST_TITLE_, DivideArraysWorksCorrectly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 5, 0.1, 1.0 );
    double *z        = NCPA::arrays::zeros<double>( 5 );
    divide_arrays( 5, &x[ 0 ], &y[ 0 ], z );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] / y[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, MultiplyVectorsWorksCorrectly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 8, -1.0, 1.0 );
    vector<double> z = multiply_vectors( x, y );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] * y[ i ], z[ i ] );
    }
    for (auto i = 5; i < 8; i++) {
        EXPECT_DOUBLE_EQ( z[ i ], 0.0 );
    }
}

TEST_F( _TEST_TITLE_, MultiplyArraysWorksCorrectly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 5, -1.0, 1.0 );
    double *z        = NCPA::arrays::zeros<double>( 5 );
    multiply_arrays( 5, &x[ 0 ], &y[ 0 ], z );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] * y[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, MultiplyVectorsCommutes ) {
    vector<double> x  = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y  = NCPA::math::random_numbers<double>( 8, 0.0, 1.0 );
    vector<double> z1 = multiply_vectors( x, y );
    vector<double> z2 = multiply_vectors( y, x );
    EXPECT_ARRAY_DOUBLE_EQ( 8, z1, z2 );
}

TEST_F( _TEST_TITLE_, MultiplyArraysCommutes ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double *z1       = NCPA::arrays::zeros<double>( 5 );
    double *z2       = NCPA::arrays::zeros<double>( 5 );
    multiply_arrays<double>( 5, &x[ 0 ], &y[ 0 ], z1 );
    multiply_arrays<double>( 5, &y[ 0 ], &x[ 0 ], z2 );
    EXPECT_ARRAY_DOUBLE_EQ( 5, z1, z2 );
}

TEST_F( _TEST_TITLE_, ScaleVectorWorksProperly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double scalar    = NCPA::math::random_number<double>( -3.0, 3.0 );
    vector<double> y = scale_vector( x, scalar );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( y[ i ], x[ i ] * scalar );
    }
}

TEST_F( _TEST_TITLE_, ScaleArrayWorksProperly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double scalar    = NCPA::math::random_number<double>( -3.0, 3.0 );
    double *y        = NCPA::arrays::zeros<double>( 5 );
    scale_array( 5, &x[ 0 ], scalar, y );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( y[ i ], x[ i ] * scalar );
    }
}

TEST_F( _TEST_TITLE_, ScaleArrayWorksProperlyInPlace ) {
    double *x         = NCPA::arrays::zeros<double>( 5 );
    vector<double> xv = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    std::copy( xv.cbegin(), xv.cend(), x );
    double scalar = NCPA::math::random_number<double>( -3.0, 3.0 );
    scale_array( 5, x, scalar );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ], xv[ i ] * scalar );
    }
}

TEST_F( _TEST_TITLE_, SubtractVectorsWorksCorrectly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 8, 0.0, 1.0 );
    vector<double> z = subtract_vectors( x, y );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] - y[ i ], z[ i ] );
    }
    for (auto i = 5; i < 8; i++) {
        EXPECT_DOUBLE_EQ( -y[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, SubtractArraysWorksCorrectly ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double *z        = NCPA::arrays::zeros<double>( 5 );
    subtract_arrays( 5, &x[ 0 ], &y[ 0 ], z );
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] - y[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, PlusOperatorWorksForVectors ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 8, 0.0, 1.0 );
    vector<double> z = x + y;
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] + y[ i ], z[ i ] );
    }
    for (auto i = 5; i < 8; i++) {
        EXPECT_DOUBLE_EQ( y[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, PlusOperatorWorksForVectorScalar ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double y         = 3.5;
    vector<double> z = x + y;
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] + y, z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, MinusOperatorWorksForVectors ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 8, 0.0, 1.0 );
    vector<double> z = x - y;
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] - y[ i ], z[ i ] );
    }
    for (auto i = 5; i < 8; i++) {
        EXPECT_DOUBLE_EQ( -y[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, MinusOperatorWorksForVectorScalar ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double y         = 3.5;
    vector<double> z = x - y;
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] - y, z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, NegationOperatorWorksForVector ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    vector<double> z = -x;
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( -x[ i ], z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, MultiplyOperatorWorksForVectors ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 ),
                   y = NCPA::math::random_numbers<double>( 8, 0.0, 1.0 );
    vector<double> z = x * y;
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] * y[ i ], z[ i ] );
    }
    for (auto i = 5; i < 8; i++) {
        EXPECT_DOUBLE_EQ( 0.0, z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, MultiplyOperatorWorksForVectorScalar ) {
    vector<double> x = NCPA::math::random_numbers<double>( 5, 0.0, 1.0 );
    double y         = 3.5;
    vector<double> z = x / y;
    for (auto i = 0; i < 5; i++) {
        EXPECT_DOUBLE_EQ( x[ i ] / y, z[ i ] );
    }
}

TEST_F( _TEST_TITLE_, _dimarrayAssigns ) {
    std::vector<size_t> testdims { 5, 4, 3 };
    for (auto i = 0; i < dims.size(); ++i) {
        EXPECT_EQ( dims.at( i ), testdims.at( i ) );
    }
    // EXPECT_TRUE( dims == ( std::vector<size_t> { 5, 4, 3 } ) );
}

TEST_F( _TEST_TITLE_, _dimarraySubdimsIsCorrect ) {
    auto sub = details::subdims( dims );
    EXPECT_EQ( sub.size(), 2 );
    for (size_t i = 0; i < 2; i++) {
        EXPECT_EQ( sub[ i ], dims[ i + 1 ] );
    }
    auto subsub = details::subdims( details::subdims( dims ) );
    EXPECT_EQ( subsub.size(), 1 );
    EXPECT_EQ( subsub[ 0 ], dims[ 2 ] );
}

TEST_F( _TEST_TITLE_, ZeroLengthVectorIsDouble ) {
    double d = 4.2;
    ndvector<0, double> d0( d );
    EXPECT_DOUBLE_EQ( d, d0 );
}

TEST_F( _TEST_TITLE_, Length1ArrayIsStdVector ) {
    std::vector<double> v { 4.2, 3.1, 2.0 };
    EXPECT_TRUE( v == d1 );
    EXPECT_TRUE( d1 == v );
}

TEST_F( _TEST_TITLE_, AssignmentOperatorWorksOnSize1 ) {
    std::vector<double> v  = d1;
    v[ 0 ]                *= 2.0;
    EXPECT_FALSE( v == d1 );
    EXPECT_FALSE( d1 == v );
    d1 = v;
    EXPECT_TRUE( v == d1 );
    EXPECT_TRUE( d1 == v );
}

TEST_F( _TEST_TITLE_, ShapeFunctionWorksOnSize1 ) {
    EXPECT_TRUE( d1.shape() == ( std::vector<size_t> { 3 } ) );
}

TEST_F( _TEST_TITLE_, SquareBracketsWorkOnSize1 ) {
    EXPECT_TRUE( d1[ 0 ] == 4.2 );
    EXPECT_TRUE( d1[ 1 ] == 3.1 );
    EXPECT_TRUE(( d1[ 2 ] == 2.0 ));
    d1[ 0 ] = 10.0;
    EXPECT_TRUE( d1[ 0 ] == 10.0 );
    d1[ 4 ] = 10.0;
    EXPECT_TRUE( d1[ 4 ] == 10.0 );
    EXPECT_EQ( d1.size(), 5 );
}

TEST_F( _TEST_TITLE_, ResizeWorksOnSize1 ) {
    d1.reshape( { 4 } );
    EXPECT_TRUE( d1[ 0 ] == 4.2 );
    EXPECT_TRUE( d1[ 1 ] == 3.1 );
    EXPECT_TRUE( d1[ 2 ] == 2.0 );
    EXPECT_TRUE( d1[ 3 ] == 0.0 );
    d1.reshape( { 2 } );
    EXPECT_EQ( d1.size(), 2 );
    EXPECT_TRUE( d1[ 0 ] == 4.2 );
    EXPECT_TRUE( d1[ 1 ] == 3.1 );
}

TEST_F( _TEST_TITLE_, ShapeFunctionWorksOnSize2 ) {
    EXPECT_TRUE( d2.shape() == ( std::vector<size_t> { 2, 3 } ) );
}

TEST_F( _TEST_TITLE_, Length2ArrayIsVectorOfVectors ) {
    std::vector<double> v { 4.2, 3.1, 2.0 };
    EXPECT_TRUE( v == d2[ 0 ] );
    EXPECT_TRUE( d2[ 1 ] == v );
}

TEST_F( _TEST_TITLE_, SquareBracketsWorkOnSize2 ) {
    EXPECT_TRUE( d2[ 0 ][ 0 ] == 4.2 );
    EXPECT_TRUE( d2[ 1 ][ 1 ] == 3.1 );
    EXPECT_TRUE( d2[ 0 ][ 2 ] == 2.0 );
    d2[ 0 ][ 0 ] = 10.0;
    EXPECT_TRUE( d2[ 0 ][ 0 ] == 10.0 );
}

TEST_F( _TEST_TITLE_, SquareBracketsWithArrayWorkOnSize2 ) {
    EXPECT_TRUE(( d2[ { 0, 0 } ] == 4.2 ));
    EXPECT_TRUE(( d2[ { 1, 1 } ] == 3.1 ));
    EXPECT_TRUE(( d2[ { 0, 2 } ] == 2.0 ));
    d2[ { 0, 0 } ] = 10.0;
    EXPECT_TRUE(( d2[ { 0, 0 } ] == 10.0 ));
}

TEST_F( _TEST_TITLE_, ReshapeWorksOnSize2 ) {
    d2.reshape( { 3, 3 } );
    EXPECT_TRUE( d2.shape() == ( std::vector<size_t> { 3, 3 } ) );
    EXPECT_TRUE(( d2[ { 0, 0 } ] == 4.2 ));
    EXPECT_TRUE(( d2[ { 1, 1 } ] == 3.1 ));
    EXPECT_TRUE(( d2[ { 2, 2 } ] == 0.0 ));
}

TEST_F( _TEST_TITLE_, ShapeFunctionWorksOnSize3 ) {
    EXPECT_TRUE( d3.shape() == ( std::vector<size_t> { 3, 2, 3 } ) );
}

TEST_F( _TEST_TITLE_, Length3ArrayIsVectorOfVectorOfVectorss ) {
    std::vector<double> v { 4.2, 3.1, 2.0 };
    EXPECT_TRUE( v == d3[ 0 ][ 0 ] );
    EXPECT_TRUE( d3[ 1 ][ 1 ] == v );
}

TEST_F( _TEST_TITLE_, SquareBracketsWorkOnSize3 ) {
    EXPECT_TRUE( d3[ 0 ][ 0 ][ 0 ] == 4.2 );
    EXPECT_TRUE( d3[ 1 ][ 1 ][ 1 ] == 3.1 );
    EXPECT_TRUE( d3[ 2 ][ 0 ][ 2 ] == 2.0 );
    d3[ 0 ][ 0 ][ 0 ] = 10.0;
    EXPECT_TRUE( d3[ 0 ][ 0 ][ 0 ] == 10.0 );
}

TEST_F( _TEST_TITLE_, SquareBracketsWithArrayWorksOnSize3 ) {
    EXPECT_TRUE(( d3[ { 0, 0, 0 } ] == 4.2 ));
    EXPECT_TRUE(( d3[ { 1, 1, 1 } ] == 3.1 ));
    EXPECT_TRUE(( d3[ { 2, 0, 2 } ] == 2.0 ));
    d3[ { 0, 0, 0 } ] = 10.0;
    EXPECT_TRUE(( d3[ { 0, 0, 0 } ] == 10.0 ));
}

TEST_F( _TEST_TITLE_, ReshapeWorksOnSize3 ) {
    d3.reshape( { 3, 3, 3 } );
    EXPECT_TRUE( d3.shape() == ( std::vector<size_t> { 3, 3, 3 } ) );
    EXPECT_TRUE(( d3[ { 0, 0, 0 } ] == 4.2 ));
    EXPECT_TRUE(( d3[ { 1, 1, 1 } ] == 3.1 ));
    EXPECT_TRUE(( d3[ { 2, 2, 2 } ] == 0.0 ));
    d3.reshape( { 1, 3, 3 } );
    EXPECT_TRUE(( d3[ { 0, 0, 0 } ] == 4.2 ));
}

TEST_F( _TEST_TITLE_, ConstructorWorksWithDimarray ) {
    d3 = ndvector<3, double>( dims );
    EXPECT_TRUE( d3.shape() == dims );
}

TEST_F( _TEST_TITLE_, ImplicitConversionCopyConstructorWorks ) {
    ndvector<1, float> fvec1( d1 );
    for (size_t i = 0; i < d1.size(); ++i) {
        EXPECT_FLOAT_EQ( fvec1[ i ], d1[ i ] );
    }

    ndvector<2, float> fvec2( d2 );
    for (size_t i = 0; i < d2.shape()[ 0 ]; ++i) {
        for (size_t j = 0; j < d2.shape()[ 1 ]; ++j) {
            EXPECT_FLOAT_EQ( fvec2[ i ][ j ], d2[ i ][ j ] );
        }
    }

    ndvector<3, float> fvec3( d3 );
    for (size_t i = 0; i < d3.shape()[ 0 ]; ++i) {
        for (size_t j = 0; j < d3.shape()[ 1 ]; ++j) {
            for (size_t k = 0; k < d3.shape()[ 2 ]; ++k) {
                EXPECT_FLOAT_EQ( fvec3[ i ][ j ][ k ], d3[ i ][ j ][ k ] );
            }
        }
    }

    ndvector<3, int> ivec3( d3 );
    for (size_t i = 0; i < d3.shape()[ 0 ]; ++i) {
        for (size_t j = 0; j < d3.shape()[ 1 ]; ++j) {
            for (size_t k = 0; k < d3.shape()[ 2 ]; ++k) {
                EXPECT_EQ( ivec3[ i ][ j ][ k ], (int)d3[ i ][ j ][ k ] );
            }
        }
    }
}

TEST_F( _TEST_TITLE_, CopyMethodWorks ) {
    ndvector<1, float> fvec1;
    ndvector<2, float> fvec2;
    ndvector<3, float> fvec3;
    ndvector<3, int> ivec3;

    fvec1.copy( d1 );
    for (size_t i = 0; i < d1.size(); ++i) {
        EXPECT_FLOAT_EQ( fvec1[ i ], d1[ i ] );
    }

    fvec2.copy( d2 );
    for (size_t i = 0; i < d2.shape()[ 0 ]; ++i) {
        for (size_t j = 0; j < d2.shape()[ 1 ]; ++j) {
            EXPECT_FLOAT_EQ( fvec2[ i ][ j ], d2[ i ][ j ] );
        }
    }

    fvec3.copy( d3 );
    for (size_t i = 0; i < d3.shape()[ 0 ]; ++i) {
        for (size_t j = 0; j < d3.shape()[ 1 ]; ++j) {
            for (size_t k = 0; k < d3.shape()[ 2 ]; ++k) {
                EXPECT_FLOAT_EQ( fvec3[ i ][ j ][ k ], d3[ i ][ j ][ k ] );
            }
        }
    }

    ivec3.copy( d3 );
    for (size_t i = 0; i < d3.shape()[ 0 ]; ++i) {
        for (size_t j = 0; j < d3.shape()[ 1 ]; ++j) {
            for (size_t k = 0; k < d3.shape()[ 2 ]; ++k) {
                EXPECT_EQ( ivec3[ i ][ j ][ k ], (int)d3[ i ][ j ][ k ] );
            }
        }
    }
}

template<typename T>
void check_values( T& container, details::_dimarray dims ) {
    for (auto i = 0; i < dims[ 0 ]; ++i) {
        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                EXPECT_EQ( container( i, j, k ), i * 100 + j * 10 + k );
            }
        }
    }
}

template<typename T>
void assert_values( T& container, details::_dimarray dims ) {
    for (auto i = 0; i < dims[ 0 ]; ++i) {
        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                ASSERT_EQ( container( i, j, k ), i * 100 + j * 10 + k );
            }
        }
    }
}

template<typename T>
void check_slices( T& container, details::_dimarray dims ) {
    for (auto i = 0; i < dims[ 0 ]; ++i) {
        auto sav = container.slice( 0, i );
        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                EXPECT_EQ( sav( j, k ), i * 100 + j * 10 + k );
            }
        }
    }

    for (auto j = 0; j < dims[ 1 ]; ++j) {
        auto sav = container.slice( 1, j );
        for (auto i = 0; i < dims[ 0 ]; ++i) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                EXPECT_EQ( sav( i, k ), i * 100 + j * 10 + k );
            }
        }
    }

    for (auto k = 0; k < dims[ 2 ]; ++k) {
        auto sav = container.slice( 2, k );
        for (auto i = 0; i < dims[ 0 ]; ++i) {
            for (auto j = 0; j < dims[ 1 ]; ++j) {
                EXPECT_EQ( sav( i, j ), i * 100 + j * 10 + k );
            }
        }
    }
}

template<typename T>
void check_iterators( T& container, details::_dimarray dims ) {
    auto it = container.begin();
    for (auto i = 0; i < dims[ 0 ]; ++i) {
        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                EXPECT_EQ( *( it++ ), i * 100 + j * 10 + k );
            }
        }
    }
}

template<typename T>
void check_iterators_negative( T& container, details::_dimarray dims ) {
    auto it = container.begin();
    for (auto i = 0; i < dims[ 0 ]; ++i) {
        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                EXPECT_EQ( *( it++ ), -( i * 100 + j * 10 + k ) );
            }
        }
    }
}

template<typename T>
void check_iterators_writeable( T& container, details::_dimarray dims ) {
    auto it = container.begin();
    for (auto i = 0; i < dims[ 0 ]; ++i) {
        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                *it *= -1;
                ++it;
            }
        }
    }

    check_iterators_negative( container, dims );
}

template<typename T>
void check_slices_writeable( T& container0, details::_dimarray dims ) {
    check_slices( container0, dims );

    for (auto i = 0; i < dims[ 0 ]; ++i) {
        auto container( container0 );
        assert_values( container, dims );
        auto sav = container.slice( 0, i );
        // cout << "Slicing at i=" << i << endl;
        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                sav( j, k ) *= -1;
                // cout << "container(" << i << "," << j << "," << k
                //      << ") = " << container( i, j, k ) << endl;
            }
        }

        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                // cout << "checking: container(" << i << "," << j << "," << k
                //      << ") = " << container( i, j, k ) << endl;
                EXPECT_EQ( container( i, j, k ), -( i * 100 + j * 10 + k ) );
            }
        }
        // cout << endl;
    }

    for (auto j = 0; j < dims[ 1 ]; ++j) {
        auto container( container0 );
        assert_values( container, dims );
        auto sav = container.slice( 1, j );
        for (auto i = 0; i < dims[ 0 ]; ++i) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                sav( i, k ) *= -1;
            }
        }
        for (auto i = 0; i < dims[ 0 ]; ++i) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                EXPECT_EQ( container( i, j, k ), -( i * 100 + j * 10 + k ) );
            }
        }
    }

    for (auto k = 0; k < dims[ 2 ]; ++k) {
        auto container = container0;
        assert_values( container, dims );
        auto sav = container.slice( 2, k );
        for (auto i = 0; i < dims[ 0 ]; ++i) {
            for (auto j = 0; j < dims[ 1 ]; ++j) {
                sav( i, j ) *= -1;
            }
        }

        for (auto i = 0; i < dims[ 0 ]; ++i) {
            for (auto j = 0; j < dims[ 1 ]; ++j) {
                EXPECT_EQ( container( i, j, k ), -( i * 100 + j * 10 + k ) );
            }
        }
    }
}

template<typename T>
void check_indexing( T& container, details::_dimarray dims ) {
    for (auto i = 0; i < dims[ 0 ]; ++i) {
        auto sav = container[ i ];
        for (auto j = 0; j < dims[ 1 ]; ++j) {
            for (auto k = 0; k < dims[ 2 ]; ++k) {
                EXPECT_EQ( sav( j, k ), i * 100 + j * 10 + k );
            }
        }
    }
}

TEST_F( _TEST_TITLE_, SmartArraySetCorrectly ) {
    check_values( sa, dims );
}

TEST_F( _TEST_TITLE_, SmartArraySlicesCorrectly ) {
    check_slices( sa, dims );
}

TEST_F( _TEST_TITLE_, SmartArraySlicesWriteable ) {
    check_slices_writeable( sa, dims );
}

TEST_F( _TEST_TITLE_, SmartArrayIndexesCorrectly ) {
    check_indexing( sa, dims );
}

TEST_F( _TEST_TITLE_, SmartArrayIteratorsReadCorrectly ) {
    check_iterators( sa, dims );
}

TEST_F( _TEST_TITLE_, SmartArrayIteratorsWriteCorrectly ) {
    check_iterators_writeable( sa, dims );
}

TEST_F( _TEST_TITLE_, SmartArrayResizesCorrectly ) {
    assert_values( sa, dims );
    sa.resize( 2, 3, 4 );
    EXPECT_EQ( sa.size(), 2*3*4 );
    for (auto val : sa) {
        EXPECT_EQ( val, 0 );
    }
}

TEST_F( _TEST_TITLE_, SmartVectorSetCorrectly ) {
    check_values( sv, dims );
}

TEST_F( _TEST_TITLE_, SmartVectorSlicesCorrectly ) {
    check_slices( sv, dims );
}

TEST_F( _TEST_TITLE_, SmartVectorIndexesCorrectly ) {
    check_indexing( sv, dims );
}

TEST_F( _TEST_TITLE_, SmartVectorIteratorsReadCorrectly ) {
    check_iterators( sv, dims );
}

TEST_F( _TEST_TITLE_, SmartVectorIteratorsWriteCorrectly ) {
    check_iterators_writeable( sv, dims );
}

TEST_F( _TEST_TITLE_, SmartVectorSlicesWriteable ) {
    check_slices_writeable( sv, dims );
}

TEST_F( _TEST_TITLE_, SmartVectorResizesCorrectly ) {
    assert_values( sv, dims );
    sv.resize( 2, 3, 4 );
    EXPECT_EQ( sv.size(), 2*3*4 );
    for (auto val : sv) {
        EXPECT_EQ( val, 0 );
    }
}

TEST_F( _TEST_TITLE_, SmartVectorCanRerank ) {
    assert_values( sa, dims );
    EXPECT_NO_THROW( { sv.resize(2,3); } );
    EXPECT_EQ( sv.size(), 2*3 );
    for (auto val : sv) {
        EXPECT_EQ( val, 0 );
    }
}

TEST_F( _TEST_TITLE_, SmartVectorCanSqueeze ) {
    SmartVector<int> large( 3, 1, 3 );
    int val = 1;
    for (auto& lval : large) {
        lval = val++;
    }
    ASSERT_EQ( large.size(), 9 );
    ASSERT_EQ( large.rank(), 3 );
    SmartVector<int> small = large.squeeze();
    EXPECT_EQ( small.rank(), 2 );
    EXPECT_EQ( small.size(), large.size() );

    auto lit = large.begin();
    auto sit = small.begin();
    while (lit != large.end() && sit != small.end()) {
        EXPECT_EQ( *(lit++), *(sit++) );
    }
}

namespace {
    template<typename View, typename = void>
    struct has_fill : std::false_type {};

    template<typename View>
    struct has_fill<View, std::void_t<decltype( std::declval<View&>().fill( 0 ) )>>
        : std::true_type {};

    template<typename View, typename = void>
    struct has_zero : std::false_type {};

    template<typename View>
    struct has_zero<View, std::void_t<decltype( std::declval<View&>().zero() )>>
        : std::true_type {};

    template<typename View, typename = void>
    struct has_clear : std::false_type {};

    template<typename View>
    struct has_clear<View, std::void_t<decltype( std::declval<View&>().clear() )>>
        : std::true_type {};
}  // namespace

TEST_F( _TEST_TITLE_, SmartVectorConstSliceIsReadOnlyAndWorks ) {
    const SmartVector<int>& csv = sv;
    auto cview                  = csv.slice( 0, 2 );
    static_assert(
        std::is_same_v<decltype( cview ), SmartVectorView<const int>>,
        "const SmartVector::slice must return SmartVectorView<const T>" );
    static_assert(
        std::is_same_v<decltype( cview( 0, 0 ) ), const int&>,
        "Const view element access must return const T&" );
    static_assert( !has_fill<decltype( cview )>::value,
                   "fill() must be disabled on SmartVectorView<const T>" );
    static_assert( !has_zero<decltype( cview )>::value,
                   "zero() must be disabled on SmartVectorView<const T>" );
    static_assert( !has_clear<decltype( cview )>::value,
                   "clear() must be disabled on SmartVectorView<const T>" );
    static_assert( has_fill<SmartVectorView<int>>::value,
                   "fill() must remain enabled on mutable SmartVectorView<T>" );

    // Verify values via slice(), operator[], nested slice(), and iteration
    for (size_t j = 0; j < dims[ 1 ]; ++j) {
        auto sub = cview.slice( 0, j );
        static_assert(
            std::is_same_v<decltype( sub ), SmartVectorView<const int>> );
        auto sub_idx = csv[ 2 ][ j ];
        static_assert(
            std::is_same_v<decltype( sub_idx ), SmartVectorView<const int>> );
        for (size_t k = 0; k < dims[ 2 ]; ++k) {
            int expected = 200 + static_cast<int>( j ) * 10
                         + static_cast<int>( k );
            EXPECT_EQ( cview( j, k ), expected );
            EXPECT_EQ( cview.get( j, k ), expected );
            EXPECT_EQ( sub( k ), expected );
            EXPECT_EQ( sub_idx( k ), expected );
        }
    }

    // Flatten, materialize into owning SmartVector / SmartArray, and convert
    // mutable view -> const view
    auto flat = cview.flatten();
    EXPECT_EQ( flat.size(), dims[ 1 ] * dims[ 2 ] );
    SmartVector<int> materialized_sv( cview );
    EXPECT_EQ( materialized_sv.shape(), cview.shape() );
    EXPECT_EQ( materialized_sv( 1, 2 ), cview( 1, 2 ) );
    SmartArray<2, int> materialized_sa( cview );
    EXPECT_EQ( materialized_sa( 1, 2 ), cview( 1, 2 ) );

    SmartVectorView<int> mview = sv.slice( 0, 2 );
    SmartVectorView<const int> converted( mview );
    EXPECT_EQ( converted( 1, 2 ), mview( 1, 2 ) );
    // Slicing a const-ref to a mutable view also yields a const view
    const SmartVectorView<int>& cmview = mview;
    auto from_const_mview              = cmview.slice( 0, 1 );
    static_assert( std::is_same_v<decltype( from_const_mview ),
                                  SmartVectorView<const int>> );
    EXPECT_EQ( from_const_mview( 2 ), mview( 1, 2 ) );
}

TEST_F( _TEST_TITLE_, SmartArrayConstSliceIsReadOnlyAndWorks ) {
    const SmartArray<3, int>& csa = sa;
    auto cview                    = csa.slice( 0, 2 );
    static_assert(
        std::is_same_v<decltype( cview ), SmartArrayView<2, const int>>,
        "const SmartArray::slice must return SmartArrayView<N-1, const T>" );
    static_assert(
        std::is_same_v<decltype( cview( 0, 0 ) ), const int&>,
        "Const array view element access must return const T&" );
    static_assert( !has_fill<decltype( cview )>::value,
                   "fill() must be disabled on SmartArrayView<N, const T>" );
    static_assert( !has_zero<decltype( cview )>::value,
                   "zero() must be disabled on SmartArrayView<N, const T>" );
    static_assert( !has_clear<decltype( cview )>::value,
                   "clear() must be disabled on SmartArrayView<N, const T>" );
    static_assert(
        has_fill<SmartArrayView<2, int>>::value,
        "fill() must remain enabled on mutable SmartArrayView<N, T>" );

    // Verify values via slice(), operator[], nested slice(), and 1-D indexing
    for (size_t j = 0; j < dims[ 1 ]; ++j) {
        auto sub = cview.slice( 0, j );
        static_assert(
            std::is_same_v<decltype( sub ), SmartArrayView<1, const int>> );
        auto sub_idx = csa[ 2 ][ j ];
        static_assert(
            std::is_same_v<decltype( sub_idx ), SmartArrayView<1, const int>> );
        for (size_t k = 0; k < dims[ 2 ]; ++k) {
            int expected = 200 + static_cast<int>( j ) * 10
                         + static_cast<int>( k );
            EXPECT_EQ( cview( j, k ), expected );
            EXPECT_EQ( cview.get( j, k ), expected );
            EXPECT_EQ( sub( k ), expected );
            EXPECT_EQ( sub_idx[ k ], expected );
        }
    }

    // Materialize into owning SmartArray / SmartVector and convert mutable ->
    // const view
    SmartArray<2, int> materialized_sa( cview );
    EXPECT_EQ( materialized_sa( 1, 2 ), cview( 1, 2 ) );
    SmartVector<int> materialized_sv( cview );
    EXPECT_EQ( materialized_sv( 1, 2 ), cview( 1, 2 ) );

    SmartArrayView<2, int> mview = sa.slice( 0, 2 );
    SmartArrayView<2, const int> converted( mview );
    EXPECT_EQ( converted( 1, 2 ), mview( 1, 2 ) );
    // Slicing a const-ref to a mutable view also yields a const view
    const SmartArrayView<2, int>& cmview = mview;
    auto from_const_mview                = cmview.slice( 0, 1 );
    static_assert( std::is_same_v<decltype( from_const_mview ),
                                  SmartArrayView<1, const int>> );
    EXPECT_EQ( from_const_mview[ 2 ], mview( 1, 2 ) );
}

TEST_F( _TEST_TITLE_, OdometerWorksWithStdVectorAndStdArray ) {
    // 1. Default-constructed vector odometer is not ready and done
    Odometer odo_def;
    static_assert(
        std::is_same_v<decltype( odo_def ), Odometer<std::vector<size_t>>> );
    EXPECT_FALSE( odo_def.ready() );
    EXPECT_TRUE( odo_def.done() );
    EXPECT_FALSE( static_cast<bool>( odo_def ) );

    // 2. Braced-init-list CTAD -> Odometer<std::vector<size_t>>
    Odometer odo_init( { 2, 3 } );
    static_assert(
        std::is_same_v<decltype( odo_init ), Odometer<std::vector<size_t>>> );
    ASSERT_TRUE( odo_init.ready() );
    std::vector<std::vector<size_t>> visited_vec;
    while (odo_init) {
        visited_vec.push_back( odo_init.tap() );
    }
    EXPECT_TRUE( odo_init.done() );
    EXPECT_EQ( visited_vec,
               ( std::vector<std::vector<size_t>> { { 0, 0 },
                                                    { 0, 1 },
                                                    { 0, 2 },
                                                    { 1, 0 },
                                                    { 1, 1 },
                                                    { 1, 2 } } ) );
    EXPECT_EQ( odo_init.max_reading(), ( std::vector<size_t> { 1, 2 } ) );

    // Re-setting limits with a different rank resizes _current cleanly
    odo_init.set_limits( { 2, 1, 2 } );
    ASSERT_TRUE( odo_init.ready() );
    EXPECT_EQ( odo_init.current(), ( std::vector<size_t> { 0, 0, 0 } ) );
    EXPECT_EQ( odo_init.tap(), ( std::vector<size_t> { 0, 0, 0 } ) );
    EXPECT_EQ( odo_init.tap(), ( std::vector<size_t> { 0, 0, 1 } ) );

    // 3. Default-constructed std::array odometer is zero-initialized & not ready
    Odometer<std::array<size_t, 3>> odo_arr_def;
    EXPECT_FALSE( odo_arr_def.ready() );
    EXPECT_TRUE( odo_arr_def.done() );
    EXPECT_EQ( odo_arr_def.current(), ( std::array<size_t, 3> { 0, 0, 0 } ) );

    // 4. CTAD from std::array (e.g., SmartArray::shape())
    std::array<size_t, 2> arr_limits { 2, 3 };
    Odometer odo_arr( arr_limits );
    static_assert(
        std::is_same_v<decltype( odo_arr ),
                       Odometer<std::array<size_t, 2>>> );
    ASSERT_TRUE( odo_arr.ready() );
    std::vector<std::array<size_t, 2>> visited_arr;
    while (odo_arr) {
        visited_arr.push_back( odo_arr.tap() );
    }
    EXPECT_TRUE( odo_arr.done() );
    EXPECT_EQ( visited_arr,
               ( std::vector<std::array<size_t, 2>> { { 0, 0 },
                                                      { 0, 1 },
                                                      { 0, 2 },
                                                      { 1, 0 },
                                                      { 1, 1 },
                                                      { 1, 2 } } ) );
    EXPECT_EQ( odo_arr.max_reading(), ( std::array<size_t, 2> { 1, 2 } ) );

    // Resetting a std::array odometer restarts from all zeros
    odo_arr.reset();
    ASSERT_TRUE( static_cast<bool>( odo_arr ) );
    EXPECT_EQ( odo_arr.current(), ( std::array<size_t, 2> { 0, 0 } ) );

    // Zero extent makes odometer not ready
    odo_arr.set_limits( { 2, 0 } );
    EXPECT_FALSE( odo_arr.ready() );
    EXPECT_TRUE( odo_arr.done() );
    EXPECT_EQ( odo_arr.max_reading(), ( std::array<size_t, 2> { 0, 0 } ) );

    // SmartArray::indices() and SmartVector::indices() both work via Odometer
    SmartArray<2, int> sa2( 2, 2 );
    auto sa_inds = sa2.indices();
    EXPECT_EQ( sa_inds, ( std::vector<std::array<size_t, 2>> {
                            { 0, 0 }, { 0, 1 }, { 1, 0 }, { 1, 1 } } ) );
    SmartVector<int> sv2( 2, 2 );
    auto sv_inds = sv2.indices();
    EXPECT_EQ( sv_inds, ( std::vector<std::vector<size_t>> {
                            { 0, 0 }, { 0, 1 }, { 1, 0 }, { 1, 1 } } ) );
}

namespace {
    template<typename T, typename It, typename = void>
    struct has_absorb : std::false_type {};

    template<typename T, typename It>
    struct has_absorb<
        T, It,
        std::void_t<decltype( std::declval<T&>().absorb(
            std::declval<It>(), std::declval<It>() ) )>> : std::true_type {};
}  // namespace

TEST_F( _TEST_TITLE_, AbsorbWorksOnArraysAndViews ) {
    static_assert(
        has_absorb<SmartArray<1, double>, std::vector<double>::iterator>::value );
    static_assert(
        has_absorb<SmartArrayView<1, double>,
                   std::vector<double>::iterator>::value );
    static_assert( !has_absorb<SmartArrayView<1, const double>,
                               std::vector<double>::iterator>::value );
    static_assert(
        has_absorb<SmartVector<double>, std::vector<double>::iterator>::value );
    static_assert(
        has_absorb<SmartVectorView<double>,
                   std::vector<double>::iterator>::value );
    static_assert( !has_absorb<SmartVectorView<const double>,
                               std::vector<double>::iterator>::value );

    SmartArray<1, double> a( 5 );
    a.fill( -1.0 );
    std::vector<double> src3 { 10.0, 20.0, 30.0 };
    a.absorb( src3.begin(), src3.end() );
    EXPECT_DOUBLE_EQ( a( 0 ), 10.0 );
    EXPECT_DOUBLE_EQ( a( 1 ), 20.0 );
    EXPECT_DOUBLE_EQ( a( 2 ), 30.0 );
    EXPECT_DOUBLE_EQ( a( 3 ), -1.0 );
    EXPECT_DOUBLE_EQ( a( 4 ), -1.0 );

    a.absorb( src3.begin(), src3.begin() );
    EXPECT_DOUBLE_EQ( a( 0 ), 10.0 );

    std::list<double> lst { 1.0, 2.0, 3.0, 4.0, 5.0 };
    a.absorb( lst.begin(), lst.end() );
    for (size_t i = 0; i < 5; ++i) {
        EXPECT_DOUBLE_EQ( a( i ), static_cast<double>( i + 1 ) );
    }

    std::istringstream iss( "7.5 8.5 9.5" );
    a.fill( 0.0 );
    a.absorb( std::istream_iterator<double>( iss ),
              std::istream_iterator<double>() );
    EXPECT_DOUBLE_EQ( a( 0 ), 7.5 );
    EXPECT_DOUBLE_EQ( a( 1 ), 8.5 );
    EXPECT_DOUBLE_EQ( a( 2 ), 9.5 );
    EXPECT_DOUBLE_EQ( a( 3 ), 0.0 );

    std::istringstream iss_big( "1 2 3 4 5 6" );
    EXPECT_THROW( a.absorb( std::istream_iterator<double>( iss_big ),
                            std::istream_iterator<double>() ),
                  ContainerTooSmall );

    a.fill( 42.0 );
    std::vector<double> too_big { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
    EXPECT_THROW( a.absorb( too_big.begin(), too_big.end() ),
                  ContainerTooSmall );
    EXPECT_DOUBLE_EQ( a( 0 ), 42.0 );

    EXPECT_THROW( a.absorb( src3.end(), src3.begin() ), std::invalid_argument );

    SmartArray<2, double> mat( 2, 4 );
    mat.fill( -5.0 );
    auto row1 = mat.slice( 0, 1 );
    std::vector<double> vals2 { 11.0, 22.0 };
    row1.absorb( vals2.begin(), vals2.end() );
    EXPECT_DOUBLE_EQ( mat( 0, 0 ), -5.0 );
    EXPECT_DOUBLE_EQ( mat( 1, 0 ), 11.0 );
    EXPECT_DOUBLE_EQ( mat( 1, 1 ), 22.0 );
    EXPECT_DOUBLE_EQ( mat( 1, 2 ), -5.0 );
    EXPECT_DOUBLE_EQ( mat( 1, 3 ), -5.0 );
    EXPECT_THROW( row1.absorb( too_big.begin(), too_big.end() ),
                  ContainerTooSmall );
    EXPECT_THROW( row1.absorb( vals2.end(), vals2.begin() ),
                  std::invalid_argument );

    SmartVector<double> v( 4 );
    v.fill( -2.0 );
    v.absorb( src3.begin(), src3.end() );
    EXPECT_DOUBLE_EQ( v( 0 ), 10.0 );
    EXPECT_DOUBLE_EQ( v( 2 ), 30.0 );
    EXPECT_DOUBLE_EQ( v( 3 ), -2.0 );
    EXPECT_THROW( v.absorb( too_big.begin(), too_big.end() ),
                  ContainerTooSmall );
    EXPECT_THROW( v.absorb( src3.end(), src3.begin() ), std::invalid_argument );

    SmartVector<double> vmat( 2, 4 );
    vmat.fill( -9.0 );
    auto vrow = vmat.slice( 0, 1 );
    vrow.absorb( vals2.begin(), vals2.end() );
    EXPECT_DOUBLE_EQ( vmat( 0, 0 ), -9.0 );
    EXPECT_DOUBLE_EQ( vmat( 1, 0 ), 11.0 );
    EXPECT_DOUBLE_EQ( vmat( 1, 1 ), 22.0 );
    EXPECT_DOUBLE_EQ( vmat( 1, 2 ), -9.0 );
    EXPECT_THROW( vrow.absorb( too_big.begin(), too_big.end() ),
                  ContainerTooSmall );
    EXPECT_THROW( vrow.absorb( vals2.end(), vals2.begin() ),
                  std::invalid_argument );
}

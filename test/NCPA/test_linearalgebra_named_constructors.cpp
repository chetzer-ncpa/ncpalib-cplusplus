#include "NCPA/arrays.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/linearalgebra.hpp"

#include <gtest/gtest.h>

#include <complex>
#include <stdexcept>
#include <vector>

using namespace NCPA::arrays;
using namespace NCPA::linear;

TEST( NCPALinearAlgebraNamedConstructorsTest, VectorNamedConstructorsAndHelpers ) {
    // dense: size, std::vector, initializer_list
    auto d0 = Vector<double>::dense();
    EXPECT_EQ( d0.size(), 0u );
    EXPECT_TRUE( static_cast<bool>( d0 ) );

    auto d1 = Vector<double>::dense( 4 );
    EXPECT_EQ( d1.size(), 4u );
    EXPECT_DOUBLE_EQ( d1.norm(), 0.0 );

    std::vector<double> src { 3.0, 4.0 };
    auto d2 = Vector<double>::dense( src );
    EXPECT_DOUBLE_EQ( d2.norm(), 5.0 );
    EXPECT_NE( &d2.get( 0 ), &src[ 0 ] );  // owning copy

    auto d3 = Vector<double>::dense( { 1.0, 2.0, 2.0 } );
    EXPECT_DOUBLE_EQ( d3.norm(), 3.0 );

    // sparse: size, std::vector, initializer_list
    auto s1 = Vector<double>::sparse( 10 );
    EXPECT_EQ( s1.size(), 10u );
    EXPECT_EQ( s1.count_nonzero_indices(), 0u );

    auto s2 = Vector<double>::sparse( std::vector<double> { 0.0, 5.0, 0.0 } );
    EXPECT_EQ( s2.size(), 3u );
    EXPECT_EQ( s2.count_nonzero_indices(), 1u );
    EXPECT_DOUBLE_EQ( s2.get( 1 ), 5.0 );

    auto s3 = Vector<double>::sparse( { 0.0, 0.0, 7.0 } );
    EXPECT_EQ( s3.count_nonzero_indices(), 1u );
    EXPECT_DOUBLE_EQ( s3.get( 2 ), 7.0 );

    // view: lvalue container + prvalue SmartArrayView
    auto v_lval = Vector<double>::view( src );
    EXPECT_EQ( &v_lval.get( 0 ), &src[ 0 ] );
    v_lval.scale( 2.0 );
    EXPECT_DOUBLE_EQ( src[ 0 ], 6.0 );
    EXPECT_DOUBLE_EQ( src[ 1 ], 8.0 );

    SmartArray<2, std::complex<double>> grid( 2, 3 );
    grid.at( 1, 0 ) = { 1.0, 2.0 };
    grid.at( 1, 1 ) = { 3.0, -4.0 };
    auto v_slice = Vector<std::complex<double>>::view( grid.slice( 0, 1 ) );
    EXPECT_EQ( &v_slice.get( 0 ), &grid.at( 1, 0 ) );
    EXPECT_EQ( &v_slice.get( 1 ), &grid.at( 1, 1 ) );

    // from_type + VectorFactory delegation
    auto ft_dense  = Vector<double>::from_type( vector_t::DENSE, 3 );
    auto ft_sparse = Vector<double>::from_type( vector_t::SPARSE, 5 );
    EXPECT_EQ( ft_dense.size(), 3u );
    EXPECT_EQ( ft_sparse.size(), 5u );
    EXPECT_THROW( Vector<double>::from_type( vector_t::INVALID ),
                  std::logic_error );

    auto vf_view = VectorFactory<double>::view( src );
    EXPECT_EQ( &vf_view.get( 0 ), &src[ 0 ] );
    auto vf_slice
        = VectorFactory<std::complex<double>>::view( grid.slice( 0, 1 ) );
    EXPECT_EQ( &vf_slice.get( 0 ), &grid.at( 1, 0 ) );

    // Deducing free factories
    auto md1 = make_dense_vector( src );
    EXPECT_DOUBLE_EQ( md1.get( 0 ), 6.0 );
    auto md2 = make_dense_vector( { 1.0, 2.0, 3.0 } );
    EXPECT_EQ( md2.size(), 3u );

    auto ms1 = make_sparse_vector( std::vector<double> { 0.0, 2.0 } );
    EXPECT_EQ( ms1.count_nonzero_indices(), 1u );
    auto ms2 = make_sparse_vector( { 0.0, 0.0, 9.0 } );
    EXPECT_EQ( ms2.count_nonzero_indices(), 1u );
    EXPECT_DOUBLE_EQ( ms2.get( 2 ), 9.0 );

    auto mv = make_view_vector( grid.slice( 0, 1 ) );
    EXPECT_EQ( &mv.get( 0 ), &grid.at( 1, 0 ) );
}

TEST( NCPALinearAlgebraNamedConstructorsTest, VectorRvalueBackendConstructor ) {
    // Moving a prvalue container_view_vector preserves view aliasing (no clone!)
    std::vector<double> buf { 2.0, 4.0, 6.0 };
    Vector<double> moved_view { container_view_vector( buf ) };
    EXPECT_EQ( &moved_view.get( 0 ), &buf[ 0 ] );
    moved_view.scale( 0.5 );
    EXPECT_DOUBLE_EQ( buf[ 0 ], 1.0 );
    EXPECT_DOUBLE_EQ( buf[ 2 ], 3.0 );

    // Passing an lvalue container_view_vector calls const abstract_vector& -> clones
    container_view_vector lval_view( buf );
    Vector<double> cloned_from_lval( lval_view );
    EXPECT_NE( &cloned_from_lval.get( 0 ), &buf[ 0 ] );
    cloned_from_lval.scale( 10.0 );
    EXPECT_DOUBLE_EQ( buf[ 0 ], 1.0 );

    // Moving a prvalue dense_vector / sparse_vector directly
    Vector<double> moved_dense( dense_vector<double>( { 1.0, 3.0 } ) );
    EXPECT_EQ( moved_dense.size(), 2u );
    EXPECT_DOUBLE_EQ( moved_dense.get( 1 ), 3.0 );

    Vector<double> moved_sparse( sparse_vector<double>( { 0.0, 8.0 } ) );
    EXPECT_EQ( moved_sparse.count_nonzero_indices(), 1u );
    EXPECT_DOUBLE_EQ( moved_sparse.get( 1 ), 8.0 );
}

TEST( NCPALinearAlgebraNamedConstructorsTest, MatrixNamedConstructorsAndRvalue ) {
    // Dense
    auto D = Matrix<double>::dense( 2, 2 );
    D.set( 0, 0, 2.0 ).set( 0, 1, 1.0 ).set( 1, 0, 1.0 ).set( 1, 1, 3.0 );
    auto y = D * Vector<double>::dense( { 1.0, 2.0 } );
    EXPECT_DOUBLE_EQ( y.get( 0 ), 4.0 );
    EXPECT_DOUBLE_EQ( y.get( 1 ), 7.0 );

    // Band-diagonal (2-arg and 4-arg)
    auto B1 = Matrix<double>::band_diagonal( 3, 3 );
    EXPECT_EQ( B1.rows(), 3u );
    EXPECT_EQ( B1.columns(), 3u );

    auto B2 = Matrix<double>::band_diagonal( 4, 4, 1, 1 );
    B2.set_diagonal( { 2.0, 2.0, 2.0, 2.0 }, 0 )
      .set_diagonal( { -1.0, -1.0, -1.0 }, 1 )
      .set_diagonal( { -1.0, -1.0, -1.0 }, -1 );
    EXPECT_TRUE( B2.is_tridiagonal() );

    // Symmetric (1-arg, 2-arg, 3/4-arg)
    auto S1 = Matrix<double>::symmetric( 3 );
    EXPECT_EQ( S1.rows(), 3u );
    EXPECT_EQ( S1.columns(), 3u );

    auto S2 = Matrix<double>::symmetric( 3, 3, 1 );
    S2.set( 0, 1, 5.0 );
    EXPECT_DOUBLE_EQ( S2.get( 1, 0 ), 5.0 );
    EXPECT_THROW( Matrix<double>::symmetric( 2, 3 ), std::invalid_argument );

    // Symmetric finite-difference
    auto SFD = Matrix<double>::symmetric_finite_difference( 4, 4, 1 );
    EXPECT_EQ( SFD.rows(), 4u );
    EXPECT_TRUE( SFD.is_symmetric() );

    // Block (1-arg and 5-arg)
    auto BL0 = Matrix<double>::block();
    EXPECT_EQ( BL0.rows(), 0u );

    auto BL = Matrix<double>::block( 2, 2, 2, 2, matrix_t::DENSE );
    EXPECT_EQ( BL.rows(), 4u );
    EXPECT_EQ( BL.columns(), 4u );
    BL.identity();
    EXPECT_DOUBLE_EQ( BL.get( 3, 3 ), 1.0 );

    // from_type & MatrixFactory delegation
    auto FT_dense = Matrix<double>::from_type( matrix_t::DENSE, 2, 3 );
    EXPECT_EQ( FT_dense.rows(), 2u );
    EXPECT_EQ( FT_dense.columns(), 3u );

    auto FT_block = Matrix<double>::from_type( matrix_t::BLOCK, 2, 2 );
    EXPECT_EQ( FT_block.rows(), 2u );
    EXPECT_EQ( FT_block.columns(), 2u );

    EXPECT_THROW( Matrix<double>::from_type( matrix_t::INVALID ),
                  std::logic_error );

    auto MF_bd = MatrixFactory<double>::build( matrix_t::BAND_DIAGONAL, 3, 3 );
    EXPECT_EQ( MF_bd.rows(), 3u );

    // Rvalue concrete-backend constructor (zero clone) + lvalue cloning
    Matrix<double> moved_dense( dense_matrix<double>( 2, 2 ) );
    moved_dense.identity();
    EXPECT_DOUBLE_EQ( moved_dense.get( 0, 0 ), 1.0 );

    Matrix<double> moved_bd( band_diagonal_matrix<double>( 3, 3, 1, 1 ) );
    EXPECT_EQ( moved_bd.rows(), 3u );

    dense_matrix<double> lval_dm( 2, 2 );
    lval_dm.set( 0, 0, 9.0 );
    Matrix<double> cloned_dm( lval_dm );
    cloned_dm.set( 0, 0, 1.0 );
    EXPECT_DOUBLE_EQ( lval_dm.get( 0, 0 ), 9.0 );
}

#include "NCPA/arrays.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/linearalgebra.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <complex>
#include <list>
#include <stdexcept>
#include <type_traits>
#include <vector>

using namespace NCPA::arrays;
using namespace NCPA::linear;

TEST( NCPALinearAlgebraContainerViewVectorTest,
      SmartArrayView1DRowAndStridedColumnZeroCopy ) {
    SmartArray<2, double> grid( 3, 4 );
    for (size_t r = 0; r < 3; ++r) {
        for (size_t c = 0; c < 4; ++c) {
            grid.at( r, c ) = static_cast<double>( r * 10 + c );
        }
    }

    // Row slice (contiguous): prvalue SmartArrayView<1, double> stored by value
    container_view_vector row_vec( grid.slice( 0, 1 ) );
    EXPECT_EQ( row_vec.size(), 4u );
    for (size_t c = 0; c < 4; ++c) {
        // Exact same address -> zero copying
        EXPECT_EQ( &row_vec.get( c ), &grid.at( 1, c ) );
        EXPECT_DOUBLE_EQ( row_vec[ c ], static_cast<double>( 10 + c ) );
    }

    // In-place scale mutates parent SmartArray directly
    row_vec.scale( 2.0 );
    EXPECT_DOUBLE_EQ( grid.at( 1, 0 ), 20.0 );
    EXPECT_DOUBLE_EQ( grid.at( 1, 3 ), 26.0 );
    EXPECT_DOUBLE_EQ( grid.at( 0, 0 ), 0.0 );  // other rows untouched

    // Column slice (non-contiguous / strided): also zero-copy
    container_view_vector col_vec( grid.slice( 1, 2 ) );
    EXPECT_EQ( col_vec.size(), 3u );
    for (size_t r = 0; r < 3; ++r) {
        EXPECT_EQ( &col_vec.get( r ), &grid.at( r, 2 ) );
    }
    col_vec.add( 5.0 );
    EXPECT_DOUBLE_EQ( grid.at( 0, 2 ), 7.0 );
    EXPECT_DOUBLE_EQ( grid.at( 1, 2 ), 29.0 );
    EXPECT_DOUBLE_EQ( grid.at( 2, 2 ), 27.0 );
}

TEST( NCPALinearAlgebraContainerViewVectorTest,
      ComplexSmartArrayViewOperations ) {
    using cplx = std::complex<double>;
    SmartArray<2, cplx> field( 2, 3 );
    field.at( 0, 0 ) = cplx( 3.0, 4.0 );
    field.at( 0, 1 ) = cplx( 0.0, 0.0 );
    field.at( 0, 2 ) = cplx( 0.0, 12.0 );

    container_view_vector v( field.slice( 0, 0 ) );
    EXPECT_EQ( v.size(), 3u );
    EXPECT_FALSE( v.is_zero() );
    EXPECT_TRUE( v.is_zero( 1 ) );
    EXPECT_EQ( v.count_nonzero_indices(), 2u );

    auto nz_idx = v.nonzero_indices();
    ASSERT_EQ( nz_idx.size(), 2u );
    EXPECT_EQ( nz_idx[ 0 ], 0u );
    EXPECT_EQ( nz_idx[ 1 ], 2u );

    auto nz_map = v.nonzero();
    EXPECT_EQ( nz_map.size(), 2u );
    EXPECT_EQ( nz_map.at( 0 ), cplx( 3.0, 4.0 ) );

    // Norm = sqrt(25 + 144) = 13
    EXPECT_DOUBLE_EQ( v.norm(), 13.0 );

    // Hermitian dot with itself = 169 + 0i
    cplx hdot = v.hermitian_dot( v );
    EXPECT_DOUBLE_EQ( hdot.real(), 169.0 );
    EXPECT_NEAR( hdot.imag(), 0.0, 1e-12 );

    // Unconjugated dot with itself = (3+4i)^2 + (12i)^2 = (-7 + 24i) - 144 = -151 + 24i
    cplx bdot = v.dot( v );
    EXPECT_DOUBLE_EQ( bdot.real(), -151.0 );
    EXPECT_DOUBLE_EQ( bdot.imag(), 24.0 );

    // In-place conjugate writes through to field
    v.conjugate();
    EXPECT_EQ( field.at( 0, 0 ), cplx( 3.0, -4.0 ) );
    EXPECT_EQ( field.at( 0, 2 ), cplx( 0.0, -12.0 ) );

    // Clean zeroes entries below tolerance
    v.clean( cplx( 6.0, 0.0 ) );
    EXPECT_EQ( field.at( 0, 0 ), cplx( 0.0, 0.0 ) );
    EXPECT_EQ( field.at( 0, 2 ), cplx( 0.0, -12.0 ) );
}

TEST( NCPALinearAlgebraContainerViewVectorTest,
      SmartVectorViewAndStdContainers ) {
    // SmartVectorView
    SmartVector<double> sv( { 4, 2 } );
    for (size_t i = 0; i < 4; ++i) {
        sv.at( i, 0 ) = static_cast<double>( i + 1 );
        sv.at( i, 1 ) = static_cast<double>( 10 * ( i + 1 ) );
    }
    container_view_vector sv_col( sv.slice( 1, 1 ) );
    EXPECT_EQ( sv_col.size(), 4u );
    EXPECT_EQ( &sv_col.get( 2 ), &sv.at( 2, 1 ) );
    sv_col.zero( { 0, 3 } );
    EXPECT_DOUBLE_EQ( sv.at( 0, 1 ), 0.0 );
    EXPECT_DOUBLE_EQ( sv.at( 1, 1 ), 20.0 );
    EXPECT_DOUBLE_EQ( sv.at( 3, 1 ), 0.0 );

    // std::vector (lvalue ref + resizable)
    std::vector<double> stdv { 1.0, 2.0, 3.0 };
    container_view_vector vec_view( stdv );
    EXPECT_EQ( &vec_view.get( 1 ), &stdv[ 1 ] );
    vec_view.resize( 5 );
    EXPECT_EQ( stdv.size(), 5u );
    EXPECT_DOUBLE_EQ( stdv[ 4 ], 0.0 );
    vec_view.set( std::vector<double> { 7.0, 8.0 } );
    EXPECT_EQ( stdv.size(), 2u );
    EXPECT_DOUBLE_EQ( stdv[ 0 ], 7.0 );
    vec_view.clear();
    EXPECT_TRUE( stdv.empty() );

    // std::array (fixed-size owning container)
    std::array<double, 3> arr { 2.0, 4.0, 6.0 };
    container_view_vector arr_view( arr );
    EXPECT_EQ( &arr_view.get( 0 ), &arr[ 0 ] );
    EXPECT_NO_THROW( arr_view.resize( 3 ) );  // same size is no-op
    EXPECT_THROW( arr_view.resize( 5 ), std::logic_error );
    EXPECT_THROW( arr_view.clear(), std::logic_error );
    EXPECT_THROW( arr_view.set( std::vector<double> { 1.0, 2.0 } ),
                  std::logic_error );
    arr_view.set( std::vector<double> { 9.0, 8.0, 7.0 } );
    EXPECT_DOUBLE_EQ( arr[ 2 ], 7.0 );

    // std::list (non-random-access iterable container)
    std::list<double> lst { 3.0, 4.0 };
    container_view_vector lst_view( lst );
    EXPECT_EQ( lst_view.size(), 2u );
    EXPECT_DOUBLE_EQ( lst_view.norm(), 5.0 );
    EXPECT_DOUBLE_EQ( lst_view.get( 1 ), 4.0 );
    lst_view.set( 0, 6.0 );
    EXPECT_DOUBLE_EQ( lst.front(), 6.0 );

    // subvector & as_array on std::list view
    auto sub = lst_view.subvector( 1, 1 );
    ASSERT_NE( sub, nullptr );
    EXPECT_EQ( sub->size(), 1u );
    EXPECT_DOUBLE_EQ( sub->get( 0 ), 4.0 );
    EXPECT_THROW( (void)lst_view.subvector( 1, 5 ), std::range_error );

    size_t n    = 0;
    double *raw = nullptr;
    lst_view.as_array( n, raw );
    ASSERT_EQ( n, 2u );
    EXPECT_DOUBLE_EQ( raw[ 0 ], 6.0 );
    EXPECT_DOUBLE_EQ( raw[ 1 ], 4.0 );
    delete[] raw;

    // Compile-time check: owning containers cannot bind to rvalues
    static_assert( !std::is_constructible_v<
                   container_view_vector<std::vector<double>>,
                   std::vector<double>&&> );
}

TEST( NCPALinearAlgebraContainerViewVectorTest,
      MakeViewVectorInteroperatesWithVectorMatrixAndSolver ) {
    // 2-D stepping-style buffer: row 0 = current field, row 1 = next field
    SmartArray<2, double> field( 2, 3 );
    field.at( 0, 0 ) = 1.0;
    field.at( 0, 1 ) = 2.0;
    field.at( 0, 2 ) = 3.0;

    // Zero-copy Vector backed by row 0
    Vector<double> x0 = make_view_vector( field.slice( 0, 0 ) );
    EXPECT_EQ( &x0[ 0 ], &field.at( 0, 0 ) );
    EXPECT_EQ( &x0[ 2 ], &field.at( 0, 2 ) );

    // Value-returning expressions clone into independent dense_vector -> do NOT mutate field
    Vector<double> neg = -x0;
    EXPECT_DOUBLE_EQ( neg[ 0 ], -1.0 );
    EXPECT_DOUBLE_EQ( field.at( 0, 0 ), 1.0 );  // original untouched!

    Vector<double> doubled = x0 + x0;
    EXPECT_DOUBLE_EQ( doubled[ 2 ], 6.0 );
    EXPECT_DOUBLE_EQ( field.at( 0, 2 ), 3.0 );  // original untouched!

    Vector<double> copy = x0;
    copy.scale( 10.0 );
    EXPECT_DOUBLE_EQ( copy[ 1 ], 20.0 );
    EXPECT_DOUBLE_EQ( field.at( 0, 1 ), 2.0 );  // original untouched!

    // Fresh copy via default_clone() is resizable owning dense_vector
    Vector<double> fresh( x0, true );
    EXPECT_EQ( fresh.size(), 0u );
    fresh.resize( 3 ).set( 1.0 );
    EXPECT_DOUBLE_EQ( fresh[ 0 ], 1.0 );

    // Matrix * view_vec and Solver::solve(rhs) -> write directly into row 1 slice
    Matrix<double> A = MatrixFactory<double>::build( matrix_t::DENSE, 3, 3 );
    A.set( 0, 0, 2.0 )
        .set( 1, 1, 4.0 )
        .set( 2, 2, 5.0 );

    Vector<double> rhs = A * x0;  // {2.0, 8.0, 15.0}
    EXPECT_DOUBLE_EQ( rhs[ 0 ], 2.0 );
    EXPECT_DOUBLE_EQ( rhs[ 1 ], 8.0 );
    EXPECT_DOUBLE_EQ( rhs[ 2 ], 15.0 );

    Solver<double> solver = SolverFactory<double>::build( solver_t::BASIC );
    solver.set_system_matrix( A );
    Vector<double> sol = solver.solve( rhs );

    // Write solution directly into row 1 of `field` via zero-copy view
    Vector<double> x1 = make_view_vector( field.slice( 0, 1 ) );
    x1.splice( sol, 0 );
    EXPECT_NEAR( field.at( 1, 0 ), 1.0, 1e-12 );
    EXPECT_NEAR( field.at( 1, 1 ), 2.0, 1e-12 );
    EXPECT_NEAR( field.at( 1, 2 ), 3.0, 1e-12 );

    // make_view_vector also works on lvalue std::vector
    std::vector<double> buf { 10.0, 20.0, 30.0 };
    Vector<double> bv = make_view_vector( buf );
    EXPECT_EQ( &bv[ 1 ], &buf[ 1 ] );
    bv += x0;
    EXPECT_DOUBLE_EQ( buf[ 0 ], 11.0 );
    EXPECT_DOUBLE_EQ( buf[ 1 ], 22.0 );
    EXPECT_DOUBLE_EQ( buf[ 2 ], 33.0 );
}

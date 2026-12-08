#define NCPA_DEFAULT_LOG_LEVEL NCPA::logging::log_level_t::DEBUG

#include "NCPA/gtest.hpp"
#include "NCPA/linearalgebra.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <gtest/gtest-spi.h>

using namespace testing;
using namespace std;
using namespace NCPA::linear;

typedef double test_t;
typedef complex<double> ctest_t;

#define _TEST_EQ_       EXPECT_DOUBLE_EQ
#define _TEST_ARRAY_EQ_ EXPECT_ARRAY_DOUBLE_EQ
#define _TEST_TITLE_    NCPALinearAlgebraSolverTest

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {  // define stuff here
            dmat   = MatrixFactory<test_t>::build( matrix_t::DENSE );
            invec  = VectorFactory<test_t>::build( vector_t::DENSE );
            cmat   = MatrixFactory<ctest_t>::build( matrix_t::DENSE );
            cinvec = VectorFactory<ctest_t>::build( vector_t::DENSE );
            dsmat  = MatrixFactory<test_t>::build( matrix_t::BAND_DIAGONAL );
            csmat  = MatrixFactory<ctest_t>::build( matrix_t::BAND_DIAGONAL );

        }  // void TearDown() override {}

        // declare stuff here
        const test_t zero   = NCPA::math::zero<test_t>(),
                     one    = NCPA::math::one<test_t>();
        const ctest_t czero = NCPA::math::zero<ctest_t>(),
                      cone  = NCPA::math::one<ctest_t>();

        Matrix<test_t> dmat, dsmat;
        Matrix<ctest_t> cmat, csmat;
        Vector<test_t> invec;
        Vector<ctest_t> cinvec;

        Solver<test_t> solver;
        Solver<ctest_t> csolver;
};

TEST_F( _TEST_TITLE_, BasicSolverIsCorrectForTrivialDenseCase ) {
    dmat.identity( 4, 4 );
    invec.resize( 4 );
    for (size_t i = 0; i < 4; i++) {
        invec.set( i, (test_t)( i + 1 ) );
    }
    solver = SolverFactory<test_t>::build( solver_t::BASIC );
    solver.set_system_matrix( dmat );
    // std::cout << "Solving..." << endl;
    Vector<test_t> solution = solver.solve( invec );
    // cout << "Done" << endl;
    for (size_t i = 0; i < 4; i++) {
        _TEST_EQ_( solution.get( i ), invec.get( i ) );
    }
}

TEST_F( _TEST_TITLE_, BasicSolverIsCorrectForComplexTrivialDenseCase ) {
    cmat.identity( 4, 4 );
    cinvec.resize( 4 );
    for (size_t i = 0; i < 4; i++) {
        cinvec.set( i, cone * (test_t)( i + 1 ) );
    }
    csolver = SolverFactory<ctest_t>::build( solver_t::BASIC );
    csolver.set_system_matrix( cmat );
    Vector<ctest_t> solution = csolver.solve( cinvec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_COMPLEX_DOUBLE_EQ( solution.get( i ), cinvec.get( i ) );
    }
}

TEST_F( _TEST_TITLE_, BasicSolverIsCorrectForRandomDenseCase ) {
    Vector<test_t> expected = VectorFactory<test_t>::build( vector_t::DENSE );
    expected.set( NCPA::math::random_numbers<test_t>( 4, -5.0, 5.0 ) );
    invec.resize( 4 ).zero();
    dmat.resize( 4, 4 );
    for (size_t i = 0; i < 4; i++) {
        dmat.set_row( i, NCPA::math::random_numbers<test_t>( 4, -5.0, 5.0 ) );
        invec.set( i, dmat.get_row( i )->dot( expected ) );
    }
    solver = SolverFactory<test_t>::build( solver_t::BASIC );
    solver.set_system_matrix( dmat );
    Vector<test_t> solution = solver.solve( invec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_NEAR( solution.get( i ), expected[ i ], 1.0e-10 );
    }
}

TEST_F( _TEST_TITLE_, BasicSolverIsCorrectForRandomComplexDenseCase ) {
    Vector<ctest_t> expected
        = VectorFactory<ctest_t>::build( vector_t::DENSE );
    expected.set( NCPA::math::random_numbers<ctest_t>( 4, -5.0, 5.0 ) );
    cinvec.resize( 4 ).zero();
    cmat.resize( 4, 4 );
    for (size_t i = 0; i < 4; i++) {
        cmat.set_row( i, NCPA::math::random_numbers<ctest_t>( 4, -5.0, 5.0 ) );
        cinvec.set( i, cmat.get_row( i )->dot( expected ) );
    }
    csolver = SolverFactory<ctest_t>::build( solver_t::BASIC );
    csolver.set_system_matrix( cmat );
    Vector<ctest_t> solution = csolver.solve( cinvec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_NEAR( solution.get( i ).real(), expected[ i ].real(), 1.0e-10 );
        EXPECT_NEAR( solution.get( i ).imag(), expected[ i ].imag(), 1.0e-10 );
    }
}

TEST_F( _TEST_TITLE_, BasicSolverIsCorrectForTrivialBandDiagonalCase ) {
    dsmat.identity( 4, 4 );
    invec.resize( 4 );
    for (size_t i = 0; i < 4; i++) {
        invec.set( i, (test_t)( i + 1 ) );
    }
    solver = SolverFactory<test_t>::build( solver_t::BASIC );
    solver.set_system_matrix( dsmat );
    Vector<test_t> solution = solver.solve( invec );
    for (size_t i = 0; i < 4; i++) {
        _TEST_EQ_( solution.get( i ), invec.get( i ) );
    }
}

TEST_F( _TEST_TITLE_, BasicSolverIsCorrectForComplexTrivialBandDiagonalCase ) {
    csmat.identity( 4, 4 );
    cinvec.resize( 4 );
    for (size_t i = 0; i < 4; i++) {
        cinvec.set( i, cone * (test_t)( i + 1 ) );
    }
    csolver = SolverFactory<ctest_t>::build( solver_t::BASIC );
    csolver.set_system_matrix( csmat );
    Vector<ctest_t> solution = csolver.solve( cinvec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_COMPLEX_DOUBLE_EQ( solution.get( i ), cinvec.get( i ) );
    }
}

TEST_F( _TEST_TITLE_, BasicSolverIsCorrectForRandomBandDiagonalCase ) {
    Vector<test_t> expected = VectorFactory<test_t>::build( vector_t::DENSE );
    expected.set( NCPA::math::random_numbers<test_t>( 4, -5.0, 5.0 ) );
    invec.resize( 4 ).zero();
    dsmat.resize( 4, 4 );
    dsmat.set_diagonal( NCPA::math::random_numbers<test_t>( 4, -5.0, 5.0 ) )
        .set_diagonal( NCPA::math::random_numbers<test_t>( 3, -5.0, 5.0 ), 1 )
        .set_diagonal( NCPA::math::random_numbers<test_t>( 3, -5.0, 5.0 ),
                       -1 );
    for (size_t i = 0; i < 4; i++) {
        invec.set( i, dsmat.get_row( i )->dot( expected ) );
    }
    solver = SolverFactory<test_t>::build( solver_t::BASIC );
    solver.set_system_matrix( dsmat );
    Vector<test_t> solution = solver.solve( invec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_NEAR( solution.get( i ), expected[ i ], 1.0e-10 );
    }
}

TEST_F( _TEST_TITLE_, BasicSolverIsCorrectForRandomComplexBandDiagonalCase ) {
    Vector<ctest_t> expected
        = VectorFactory<ctest_t>::build( vector_t::DENSE );
    expected.set( NCPA::math::random_numbers<ctest_t>( 5, -5.0, 5.0 ) );
    cinvec.resize( 5 ).zero();
    csmat.resize( 5, 5 );
    csmat.set_diagonal( NCPA::math::random_numbers<ctest_t>( 5, -5.0, 5.0 ) )
        .set_diagonal( NCPA::math::random_numbers<ctest_t>( 4, -5.0, 5.0 ), 1 )
        .set_diagonal( NCPA::math::random_numbers<ctest_t>( 4, -5.0, 5.0 ),
                       -1 );
    for (size_t i = 0; i < 5; i++) {
        cinvec.set( i, csmat.get_row( i )->dot( expected ) );
    }
    csolver = SolverFactory<ctest_t>::build( solver_t::BASIC );
    csolver.set_system_matrix( csmat );
    Vector<ctest_t> solution = csolver.solve( cinvec );
    for (size_t i = 0; i < 5; i++) {
        EXPECT_NEAR( solution.get( i ).real(), expected[ i ].real(), 1.0e-10 );
        EXPECT_NEAR( solution.get( i ).imag(), expected[ i ].imag(), 1.0e-10 );
    }
}

TEST_F( _TEST_TITLE_, TridiagonalSolverIsCorrectForTrivialDenseCase ) {
    dmat.identity( 4, 4 );
    invec.resize( 4 );
    for (size_t i = 0; i < 4; i++) {
        invec.set( i, (test_t)( i + 1 ) );
    }
    solver = SolverFactory<test_t>::build( solver_t::TRIDIAGONAL );
    solver.set_system_matrix( dmat );
    Vector<test_t> solution = solver.solve( invec );
    for (size_t i = 0; i < 4; i++) {
        _TEST_EQ_( solution.get( i ), invec.get( i ) );
    }
}

TEST_F( _TEST_TITLE_, TridiagonalSolverIsCorrectForComplexTrivialDenseCase ) {
    cmat.identity( 4, 4 );
    cinvec.resize( 4 );
    for (size_t i = 0; i < 4; i++) {
        cinvec.set( i, cone * (test_t)( i + 1 ) );
    }
    csolver = SolverFactory<ctest_t>::build( solver_t::TRIDIAGONAL );
    csolver.set_system_matrix( cmat );
    Vector<ctest_t> solution = csolver.solve( cinvec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_COMPLEX_DOUBLE_EQ( solution.get( i ), cinvec.get( i ) );
    }
}

TEST_F( _TEST_TITLE_, TridiagonalSolverIsCorrectForRandomDenseCase ) {
    Vector<test_t> expected = VectorFactory<test_t>::build( vector_t::DENSE );
    expected.set( NCPA::math::random_numbers<test_t>( 4, -5.0, 5.0 ) );
    invec.resize( 4 ).zero();
    dmat.resize( 4, 4 );
    dmat.set_diagonal( NCPA::math::random_numbers<test_t>( 4, -5.0, 5.0 ) );
    dmat.set_diagonal( NCPA::math::random_numbers<test_t>( 3, -5.0, 5.0 ), 1 );
    dmat.set_diagonal( NCPA::math::random_numbers<test_t>( 3, -5.0, 5.0 ),
                       -1 );
    for (size_t i = 0; i < 4; i++) {
        invec.set( i, dmat.get_row( i )->dot( expected ) );
    }
    solver = SolverFactory<test_t>::build( solver_t::TRIDIAGONAL );
    solver.set_system_matrix( dmat );
    Vector<test_t> solution = solver.solve( invec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_NEAR( solution.get( i ), expected[ i ], 1.0e-10 );
    }
}

TEST_F( _TEST_TITLE_, TridiagonalSolverIsCorrectForRandomComplexDenseCase ) {
    Vector<ctest_t> expected
        = VectorFactory<ctest_t>::build( vector_t::DENSE );
    expected.set( NCPA::math::random_numbers<ctest_t>( 4, -5.0, 5.0 ) );
    cinvec.resize( 4 ).zero();
    cmat.resize( 4, 4 );
    cmat.set_diagonal( NCPA::math::random_numbers<ctest_t>( 4, -5.0, 5.0 ) );
    cmat.set_diagonal( NCPA::math::random_numbers<ctest_t>( 3, -5.0, 5.0 ),
                       1 );
    cmat.set_diagonal( NCPA::math::random_numbers<ctest_t>( 3, -5.0, 5.0 ),
                       -1 );
    for (size_t i = 0; i < 4; i++) {
        cinvec.set( i, cmat.get_row( i )->dot( expected ) );
    }
    csolver = SolverFactory<ctest_t>::build( solver_t::TRIDIAGONAL );
    csolver.set_system_matrix( cmat );
    Vector<ctest_t> solution = csolver.solve( cinvec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_NEAR( solution.get( i ).real(), expected[ i ].real(), 1.0e-10 );
        EXPECT_NEAR( solution.get( i ).imag(), expected[ i ].imag(), 1.0e-10 );
    }
}

TEST_F( _TEST_TITLE_, TridiagonalSolverIsCorrectForTrivialBandDiagonalCase ) {
    dsmat.identity( 4, 4 );
    invec.resize( 4 );
    for (size_t i = 0; i < 4; i++) {
        invec.set( i, (test_t)( i + 1 ) );
    }
    solver = SolverFactory<test_t>::build( solver_t::TRIDIAGONAL );
    solver.set_system_matrix( dsmat );
    Vector<test_t> solution = solver.solve( invec );
    for (size_t i = 0; i < 4; i++) {
        _TEST_EQ_( solution.get( i ), invec.get( i ) );
    }
}

TEST_F( _TEST_TITLE_,
        TridiagonalSolverIsCorrectForComplexTrivialBandDiagonalCase ) {
    csmat.identity( 4, 4 );
    cinvec.resize( 4 );
    for (size_t i = 0; i < 4; i++) {
        cinvec.set( i, cone * (test_t)( i + 1 ) );
    }
    csolver = SolverFactory<ctest_t>::build( solver_t::TRIDIAGONAL );
    csolver.set_system_matrix( csmat );
    Vector<ctest_t> solution = csolver.solve( cinvec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_COMPLEX_DOUBLE_EQ( solution.get( i ), cinvec.get( i ) );
    }
}

TEST_F( _TEST_TITLE_, TridiagonalSolverIsCorrectForRandomBandDiagonalCase ) {
    Vector<test_t> expected = VectorFactory<test_t>::build( vector_t::DENSE );
    expected.set( NCPA::math::random_numbers<test_t>( 4, -5.0, 5.0 ) );
    invec.resize( 4 ).zero();
    dsmat.resize( 4, 4 );
    dsmat.set_diagonal( NCPA::math::random_numbers<test_t>( 4, -5.0, 5.0 ) );
    dsmat.set_diagonal( NCPA::math::random_numbers<test_t>( 3, -5.0, 5.0 ),
                        1 );
    dsmat.set_diagonal( NCPA::math::random_numbers<test_t>( 3, -5.0, 5.0 ),
                        -1 );
    for (size_t i = 0; i < 4; i++) {
        invec.set( i, dsmat.get_row( i )->dot( expected ) );
    }
    solver = SolverFactory<test_t>::build( solver_t::TRIDIAGONAL );
    solver.set_system_matrix( dsmat );
    Vector<test_t> solution = solver.solve( invec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_NEAR( solution.get( i ), expected[ i ], 1.0e-10 );
    }
}

TEST_F( _TEST_TITLE_,
        TridiagonalSolverIsCorrectForRandomComplexBandDiagonalCase ) {
    Vector<ctest_t> expected
        = VectorFactory<ctest_t>::build( vector_t::DENSE );
    expected.set( NCPA::math::random_numbers<ctest_t>( 4, -5.0, 5.0 ) );
    cinvec.resize( 4 ).zero();
    csmat.resize( 4, 4 );
    csmat.set_diagonal( NCPA::math::random_numbers<ctest_t>( 4, -5.0, 5.0 ) );
    csmat.set_diagonal( NCPA::math::random_numbers<ctest_t>( 3, -5.0, 5.0 ),
                        1 );
    csmat.set_diagonal( NCPA::math::random_numbers<ctest_t>( 3, -5.0, 5.0 ),
                        -1 );
    for (size_t i = 0; i < 4; i++) {
        cinvec.set( i, csmat.get_row( i )->dot( expected ) );
    }
    csolver = SolverFactory<ctest_t>::build( solver_t::TRIDIAGONAL );
    csolver.set_system_matrix( csmat );
    Vector<ctest_t> solution = csolver.solve( cinvec );
    for (size_t i = 0; i < 4; i++) {
        EXPECT_NEAR( solution.get( i ).real(), expected[ i ].real(), 1.0e-10 );
        EXPECT_NEAR( solution.get( i ).imag(), expected[ i ].imag(), 1.0e-10 );
    }
}

TEST_F( _TEST_TITLE_, BlockTridiagonalSolverWorks ) {
    Solver<double> bsolver = SolverFactory<double>::build(
        solver_t::BLOCK_TRIDIAGONAL, matrix_t::BAND_DIAGONAL );
    Matrix<double> Zblock
        = MatrixFactory<double>::build( matrix_t::BAND_DIAGONAL );
    Zblock.resize( 5, 5 ).set_diagonal( { 1, 2, 3, 4, 5 }, 0 );
    Matrix<double> Qtheta_diag = Zblock;
    Zblock.set_diagonal( 1, 1 ).set_diagonal( -2, -1 );
    Matrix<double> eye
        = MatrixFactory<double>::build( matrix_t::BAND_DIAGONAL );
    eye.identity( 5, 5 );
    BlockMatrix<double> Qz( matrix_t::BAND_DIAGONAL ), Qtheta, BM;
    Qz.resize( 5, 5, 5, 5 );
    Qtheta                  = Qz;
    Vector<double> b        = VectorFactory<double>::build( vector_t::DENSE );
    Vector<double> bseg     = b;
    Vector<double> prodtest = b;
    prodtest.set( { 1.285424780722586,  0.783513568659457, 0.662190539345712,
                    0.361185270668029,  0.149873104458390, -0.378344574269339,
                    -0.047881384751411, 0.064185455349248, 0.076480033376585,
                    0.044857468739083,  0.113976758177385, 0.119703461878528,
                    0.138538903625111,  0.093505153849981, 0.045379781731251,
                    0.015840220385675,  0.065292797388288, 0.092782935455349,
                    0.067834464386189,  0.034334398161593, 0.023669294829169,
                    0.060939944229069,  0.083885941644562, 0.060918009193871,
                    0.030816466537877 } );
    bseg.resize( 5 ).set( { 2, 4, 5, 3, 1 } );

    for (size_t i = 0; i < 5; ++i) {
        Qz.set_block( i, i, Zblock );
        Qtheta.set_block( i, i, Qtheta_diag );
        if (i > 0) {
            Qtheta.set_block( i, i - 1, eye * 2.0 );
        }
        if (i < 4) {
            Qtheta.set_block( i, i + 1, eye * 2.0 );
        }
        Qtheta_diag += 5.0;
        b.splice( bseg, i * 5, 5 );
    }
    BM = Qz * Qtheta;

    bsolver.set_system_matrix( BM );
    Vector<double> product = bsolver.solve( b );

    for (size_t i = 0; i < 25; ++i) {
        EXPECT_NEAR( product.get( i ), prodtest.get( i ), 1e-12 );
    }
}

TEST_F( _TEST_TITLE_, BlockOutriggerSolverWorksForKnownMatrix ) {
    size_t m = 5;
    size_t n = 3;

    Solver<double> bsolver = SolverFactory<double>::build(
        solver_t::BLOCK_OUTRIGGER, matrix_t::BAND_DIAGONAL );
    Solver<double> testsolver
        = SolverFactory<double>::build( solver_t::BAND_DIAGONAL );

    BlockMatrix<double> BM( matrix_t::BAND_DIAGONAL );
    BM.resize( m, m, n, n );
    Matrix<double> eye
        = MatrixFactory<double>::build( matrix_t::BAND_DIAGONAL, n, n );
    eye.identity();
    Matrix<double> series
        = MatrixFactory<double>::build( matrix_t::BAND_DIAGONAL, n, n );
    for (size_t i = 0; i < n; ++i) {
        series.set( i, i, i + 1 );
    }
    for (size_t r = 0; r < m; ++r) {
        BM.set_block( r, r, series );
        if (r > 0) {
            BM.set_block( r, r - 1, -eye );
        }
        if (r < m - 1) {
            BM.set_block( r, r + 1, -eye );
        }
        series += n;
    }
    BM.set_block( 0, m - 1, -eye ).set_block( m - 1, 0, -eye );

    Vector<double> f = VectorFactory<double>::build( vector_t::DENSE, m*n );
    f[0] = 0;
    for (size_t i = 1; i < m*n; ++i) {
        f[i] = f[i-1] + 0.25;
    }
    
    Vector<double> soln     = bsolver.set_system_matrix( BM ).solve( f );
    Vector<double> testsoln = soln;
    testsoln.set( { 0.773757149142103, 0.440588698562709, 0.364374301891153,
             0.461284645842499, 0.347558574522544, 0.317085852944575,
             0.321381434227893, 0.297204174050010, 0.288140815776297,
             0.288385393752750, 0.280074817877535, 0.276181489042098,
             0.312472503299604, 0.283618822602875, 0.276037052728883 } );
    for (size_t i = 0; i < m * n; ++i) {
        EXPECT_NEAR( soln[ i ], testsoln[ i ], 1e-12 );
    }
}

TEST_F( _TEST_TITLE_, BlockOutriggerSolverWorksForRandomMatrices) {
    BlockMatrix<double> BM = BlockMatrix<double>( matrix_t::BAND_DIAGONAL );
    Solver<double> bsolver = SolverFactory<double>::build(
        solver_t::BLOCK_OUTRIGGER, matrix_t::BAND_DIAGONAL );
    Solver<double> testsolver
        = SolverFactory<double>::build( solver_t::BAND_DIAGONAL );
    
    size_t m = 6, n = 7;
    BM.resize( m, m, n, n );
    Vector<double> d = VectorFactory<double>::build( vector_t::DENSE, m*n );
    d.set( NCPA::math::random_numbers<double>( m*n, -2.0, 2.0 ) );
    for (size_t i = 0; i < m; ++i) {
        BM.get_block(i,i).set_diagonal( NCPA::math::random_numbers<double>( n, -3.0, 3.0 ), 0 );
        if (i == 0) {
            BM.get_block(0,m-1).set_diagonal( NCPA::math::random_numbers<double>( n, -1.0, 1.0 ), 0 );
        } else {
            BM.get_block(i,i-1).set_diagonal( NCPA::math::random_numbers<double>( n, -1.0, 1.0 ), 0 );
        }
        if (i == m-1) {
            BM.get_block(m-1,0).set_diagonal( NCPA::math::random_numbers<double>( n, -1.0, 1.0 ), 0 );
        } else {
            BM.get_block(i,i+1).set_diagonal( NCPA::math::random_numbers<double>( n, -1.0, 1.0 ), 0 );
        }
    }
    Vector<double> soln = bsolver.set_system_matrix( BM ).solve( d );
    Vector<double> testsoln = testsolver.set_system_matrix( BM ).solve( d );
    for (size_t i = 0; i < m * n; ++i) {
        const double tol = std::max( 1e-12, 1e-10 * std::abs( testsoln[ i ] ) );
        EXPECT_NEAR( soln[ i ], testsoln[ i ], tol );
    }
}

TEST_F( _TEST_TITLE_, SolverUsesConcreteCloneBase ) {
    static_assert( std::is_base_of_v<NCPA::ConcreteCloneBase<Solver<double>>,
                                     Solver<double>> );
    static_assert( NCPA::can_clone_to_v<Solver<double>, Solver<double>> );

    dmat.identity( 3, 3 );
    invec.resize( 3 ).set( { 1.0, 2.0, 3.0 } );
    solver = SolverFactory<double>::build( solver_t::BASIC );
    solver.set_system_matrix( dmat );

    std::unique_ptr<Solver<double>> cloned = solver.clone();
    ASSERT_NE( cloned, nullptr );
    EXPECT_TRUE( static_cast<bool>( *cloned ) );
    Vector<double> sol = cloned->solve( invec );
    for (size_t i = 0; i < 3; ++i) {
        EXPECT_DOUBLE_EQ( sol.get( i ), invec.get( i ) );
    }

    std::unique_ptr<Solver<double>> def_cloned = solver.default_clone();
    ASSERT_NE( def_cloned, nullptr );
    EXPECT_FALSE( static_cast<bool>( *def_cloned ) );
}
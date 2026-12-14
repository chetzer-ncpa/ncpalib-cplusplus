/**
 * @file NCPA/linearalgebra/builders.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @version 1.1.0
 * @brief Factory classes for constructing polymorphic vectors, matrices, and solvers.
 *
 * Provides `VectorFactory`, `MatrixFactory`, and `SolverFactory`, which map
 * runtime enum tags (`vector_t`, `matrix_t`, `solver_t`) to concrete
 * `Vector<ELEMENTTYPE>`, `Matrix<ELEMENTTYPE>`, and `Solver<ELEMENTTYPE>`
 * instances. `VectorFactory` and `MatrixFactory` delegate directly to the
 * named static constructors on `Vector<ELEMENTTYPE>` and `Matrix<ELEMENTTYPE>`.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * Vector<double> b = VectorFactory<double>::build( vector_t::DENSE, 4 );
 * Matrix<double> A = MatrixFactory<double>::build( matrix_t::BAND_DIAGONAL, 4, 4 );
 * Solver<double> s = SolverFactory<double>::build( solver_t::BAND_DIAGONAL );
 * Solver<double> bs
 *     = SolverFactory<double>::build( solver_t::BLOCK_TRIDIAGONAL, matrix_t::DENSE );
 * @endcode
 */
#pragma once

#include "NCPA/linearalgebra/band_diagonal_matrix.hpp"
#include "NCPA/linearalgebra/basic_band_diagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/basic_linear_system_solver.hpp"
#include "NCPA/linearalgebra/basic_tridiagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/block_matrix.hpp"
#include "NCPA/linearalgebra/block_outrigger_linear_system_solver.hpp"
#include "NCPA/linearalgebra/block_tridiagonal_linear_system_solver.hpp"
#include "NCPA/linearalgebra/BlockMatrix.hpp"
#include "NCPA/linearalgebra/container_view_vector.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/dense_matrix.hpp"
#include "NCPA/linearalgebra/dense_vector.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Solver.hpp"
#include "NCPA/linearalgebra/sparse_vector.hpp"
#include "NCPA/linearalgebra/symmetric_matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"

#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace NCPA {
    namespace linear {
        /**
         * @brief Static factory for constructing `Vector<ELEMENTTYPE>` objects
         *        from a `vector_t` storage tag.
         * @tparam ELEMENTTYPE Numeric scalar type stored in the vector.
         */
        template<typename ELEMENTTYPE>
        class VectorFactory {
            public:
                /**
                 * @brief Builds a `Vector<ELEMENTTYPE>` backed by the
                 *        requested concrete vector storage type.
                 * @param vectype Storage type (`vector_t::DENSE` or
                 *                `vector_t::SPARSE`).
                 * @param n       Initial vector length (default 0).
                 * @return Newly constructed `Vector<ELEMENTTYPE>`.
                 * @throws std::logic_error If `vectype` is unknown or
                 *                          unsupported.
                 */
                static Vector<ELEMENTTYPE> build( vector_t vectype,
                                                  size_t n = 0 ) {
                    return Vector<ELEMENTTYPE>::from_type( vectype, n );
                }

                /**
                 * @brief Builds a zero-copy `Vector<ELEMENTTYPE>` viewing a
                 *        mutable container lvalue.
                 * @tparam Container Mutable iterable container or view whose
                 *         value type matches `ELEMENTTYPE`.
                 * @param container Container lvalue to wrap.
                 * @return Zero-copy `Vector<ELEMENTTYPE>` viewing @p container.
                 */
                template<
                    typename Container,
                    std::enable_if_t<
                        details::is_mutable_numeric_container_v<Container>
                            && std::is_same_v<
                                details::view_element_t<Container>,
                                ELEMENTTYPE>,
                        int>
                    = 0>
                static Vector<ELEMENTTYPE> view( Container& container ) {
                    return Vector<ELEMENTTYPE>::view( container );
                }

                /**
                 * @brief Builds a zero-copy `Vector<ELEMENTTYPE>` viewing a
                 *        lightweight non-owning view prvalue.
                 * @tparam View Lightweight non-owning view type whose value
                 *         type matches `ELEMENTTYPE`.
                 * @param v View instance to wrap.
                 * @return Zero-copy `Vector<ELEMENTTYPE>` viewing @p v.
                 */
                template<
                    typename View,
                    std::enable_if_t<
                        !std::is_lvalue_reference_v<View>
                            && details::is_non_owning_view_v<
                                std::decay_t<View>>
                            && details::is_mutable_numeric_container_v<
                                std::decay_t<View>>
                            && std::is_same_v<
                                details::view_element_t<std::decay_t<View>>,
                                ELEMENTTYPE>,
                        int>
                    = 0>
                static Vector<ELEMENTTYPE> view( View&& v ) {
                    return Vector<ELEMENTTYPE>::view(
                        std::forward<View>( v ) );
                }
        };

        /**
         * @brief Static factory for constructing `Matrix<ELEMENTTYPE>` objects
         *        from a `matrix_t` storage tag.
         * @tparam ELEMENTTYPE Numeric scalar type stored in the matrix.
         */
        template<typename ELEMENTTYPE>
        class MatrixFactory {
            public:
                /**
                 * @brief Builds a `Matrix<ELEMENTTYPE>` backed by the
                 *        requested concrete matrix storage type.
                 * @param mattype Storage type (`DENSE`, `BAND_DIAGONAL`,
                 *                `SYMMETRIC`, `SYMMETRIC_FINITE_DIFFERENCE`,
                 *                or `BLOCK`).
                 * @param nrows   Initial number of rows (default 0).
                 * @param ncols   Initial number of columns (default 0).
                 * @return Newly constructed `Matrix<ELEMENTTYPE>`.
                 * @throws std::logic_error If `mattype` is unknown or
                 *                          unsupported.
                 */
                static Matrix<ELEMENTTYPE> build( matrix_t mattype,
                                                  size_t nrows = 0,
                                                  size_t ncols = 0 ) {
                    return Matrix<ELEMENTTYPE>::from_type( mattype, nrows,
                                                           ncols );
                }
        };

        /**
         * @brief Static factory for constructing `Solver<ELEMENTTYPE>` objects
         *        from a `solver_t` solver-family tag.
         * @tparam ELEMENTTYPE Numeric scalar type of the linear system.
         */
        template<typename ELEMENTTYPE>
        class SolverFactory {
            public:
                /**
                 * @brief Builds a non-block `Solver<ELEMENTTYPE>` for the
                 *        requested solver family.
                 * @param family Solver algorithm tag (`BASIC`, `TRIDIAGONAL`,
                 *               or `BAND_DIAGONAL`).
                 * @return Newly constructed `Solver<ELEMENTTYPE>`.
                 * @throws std::invalid_argument If a block solver family is
                 *                               requested without a block
                 *                               type.
                 * @throws std::logic_error      If `family` is unknown or
                 *                               unsupported.
                 */
                static Solver<ELEMENTTYPE> build( solver_t family ) {
                    switch (family) {
                        case solver_t::BASIC:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    basic_linear_system_solver<ELEMENTTYPE>>() );
                        case solver_t::TRIDIAGONAL:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    basic_tridiagonal_linear_system_solver<
                                        ELEMENTTYPE>>() );
                        case solver_t::BAND_DIAGONAL:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    basic_band_diagonal_linear_system_solver<
                                        ELEMENTTYPE>>() );
                        case solver_t::BLOCK_TRIDIAGONAL:
                        case solver_t::BLOCK_OUTRIGGER:
                            throw std::invalid_argument(
                                "Block solver must specify a block type" );
                        default:
                            throw std::logic_error(
                                "Unknown or unsupported solver type "
                                "requested" );
                    }
                }

                /**
                 * @brief Builds a `Solver<ELEMENTTYPE>` for block or non-block
                 *        solver families.
                 *
                 * For `BLOCK_TRIDIAGONAL` and `BLOCK_OUTRIGGER`, constructs
                 * the corresponding block solver configured with `blocktype`.
                 * For other families, delegates to `build(solver_t)`.
                 *
                 * @param family    Solver algorithm tag.
                 * @param blocktype Sub-block storage type for block solvers.
                 * @return Newly constructed `Solver<ELEMENTTYPE>`.
                 * @throws std::logic_error If `family` is unknown or
                 *                          unsupported.
                 */
                static Solver<ELEMENTTYPE> build( solver_t family,
                                                  matrix_t blocktype ) {
                    switch (family) {
                        case solver_t::BLOCK_TRIDIAGONAL:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    block_tridiagonal_linear_system_solver<
                                        ELEMENTTYPE>>( blocktype ) );
                        case solver_t::BLOCK_OUTRIGGER:
                            return Solver<ELEMENTTYPE>(
                                std::make_unique<
                                    block_outrigger_linear_system_solver<
                                        ELEMENTTYPE>>( blocktype ) );
                        default:
                            return build( family );
                    }
                }
        };
    }  // namespace linear
}  // namespace NCPA

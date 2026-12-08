/**
 * @file NCPA/linearalgebra/abstract_linear_system_solver.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Abstract base interface for linear system solvers (\f$Ax = b\f$).
 *
 * Defines `NCPA::linear::abstract_linear_system_solver<ELEMENTTYPE>`, the
 * polymorphic backend interface wrapped by `NCPA::linear::Solver<ELEMENTTYPE>`
 * and implemented by concrete dense, band-diagonal, tridiagonal,
 * block-tridiagonal, and block-outrigger solvers.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * std::unique_ptr<abstract_linear_system_solver<double>> backend
 *     = std::make_unique<basic_linear_system_solver<double>>();
 * backend->set_system_matrix( A );
 * if (backend->ready()) {
 *     Vector<double> x = backend->solve( b );
 * }
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <memory>

namespace NCPA {
    namespace linear {

        /**
         * @brief Polymorphic base class for linear system solvers solving
         *        \f$Ax = b\f$.
         *
         * Subclasses store and factorize a system matrix via
         * `set_system_matrix()`, report readiness via `ready()`, and solve for
         * one or more right-hand sides via `solve()`.
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the matrix and vectors.
         */
        template<typename ELEMENTTYPE>
        class abstract_linear_system_solver
            : public CloneBase<abstract_linear_system_solver<ELEMENTTYPE>> {
            public:
                /**
                 * @brief Virtual destructor.
                 */
                virtual ~abstract_linear_system_solver() = default;

                /**
                 * @brief No-op base swap helper for derived solver classes.
                 */
                friend void swap(
                    abstract_linear_system_solver<ELEMENTTYPE>&,
                    abstract_linear_system_solver<ELEMENTTYPE>& ) noexcept {}

                /**
                 * @brief Indicates whether a system matrix has been configured
                 *        and factorized for solving.
                 * @return `true` if `solve()` may be called, `false` otherwise.
                 */
                virtual bool ready() const { return false; }

                /**
                 * @brief Configures and factorizes the linear system matrix
                 *        \f$M\f$.
                 * @param M     Square system matrix.
                 * @param check If `true`, validate structural preconditions
                 *              required by the concrete solver.
                 * @return Reference to `*this`.
                 */
                virtual abstract_linear_system_solver<ELEMENTTYPE>&
                    set_system_matrix(
                        const NCPA::linear::Matrix<ELEMENTTYPE>& M,
                        bool check = true )
                    = 0;

                /**
                 * @brief Clears the stored system matrix and any cached
                 *        factorization.
                 * @return Reference to `*this`.
                 */
                virtual abstract_linear_system_solver<ELEMENTTYPE>& clear()
                    = 0;

                /**
                 * @brief Solves \f$Ax = \text{RHS}\f$ where the right-hand
                 *        side is supplied as a single-column or single-row
                 *        `Matrix`.
                 * @param RHS Right-hand-side vector represented as a column or
                 *            row matrix.
                 * @return Solution vector \f$x\f$.
                 */
                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Matrix<ELEMENTTYPE>& RHS )
                    = 0;

                /**
                 * @brief Solves \f$Ax = \text{RHS}\f$ for a right-hand-side
                 *        vector.
                 * @param RHS Right-hand-side vector \f$b\f$.
                 * @return Solution vector \f$x\f$.
                 */
                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Vector<ELEMENTTYPE>& RHS )
                    = 0;
        };

    }  // namespace linear
}  // namespace NCPA

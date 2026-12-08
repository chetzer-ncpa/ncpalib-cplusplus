/**
 * @file NCPA/linearalgebra/Solver.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Value-semantics wrapper for polymorphic linear system solvers.
 *
 * `NCPA::linear::Solver<ELEMENTTYPE>` wraps any concrete
 * `abstract_linear_system_solver<ELEMENTTYPE>` backend (general LU,
 * band-diagonal, tridiagonal, block-tridiagonal, block-outrigger, or future
 * PETSc/LAPACK backends). Factorizations are cached when
 * `set_system_matrix()` is called so repeated `solve()` calls for multiple
 * right-hand sides are fast.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra.hpp"
 * using namespace NCPA::linear;
 *
 * Solver<double> solver = SolverFactory<double>::build( solver_t::BASIC );
 * solver.set_system_matrix( A );
 * Vector<double> x1 = solver.solve( b1 );
 * Vector<double> x2 = solver.solve( b2 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/linearalgebra/abstract_linear_system_solver.hpp"
#include "NCPA/linearalgebra/declarations.hpp"
#include "NCPA/linearalgebra/defines.hpp"
#include "NCPA/linearalgebra/Matrix.hpp"
#include "NCPA/linearalgebra/Vector.hpp"
#include "NCPA/math.hpp"
#include "NCPA/types.hpp"

#include <memory>
#include <stdexcept>

namespace NCPA {
    namespace linear {
        /**
         * @brief Value-semantics handle wrapping an
         *        `abstract_linear_system_solver<ELEMENTTYPE>` backend.
         *
         * Copying a `Solver` performs a deep clone of the underlying solver
         * backend (including any cached matrix factorization).
         *
         * @tparam ELEMENTTYPE Numeric scalar type of the linear system.
         */
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class Solver<ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC> {
            public:
                /**
                 * @brief Constructs an uninitialized `Solver` with no backend.
                 */
                Solver() = default;

                /**
                 * @brief Constructs a `Solver` taking ownership of a concrete
                 *        solver backend.
                 * @param ptr Owning pointer to a concrete
                 *            `abstract_linear_system_solver<ELEMENTTYPE>`.
                 */
                Solver(
                    std::unique_ptr<abstract_linear_system_solver<ELEMENTTYPE>>
                        ptr ) :
                    _ptr { std::move( ptr ) } {}

                /**
                 * @brief Copy constructor performing a deep clone of the
                 *        wrapped solver backend.
                 * @param other Solver to copy.
                 */
                Solver( const Solver<ELEMENTTYPE>& other ) {
                    if (other._ptr) {
                        _ptr = other._ptr->clone();
                    }
                }

                /**
                 * @brief Move constructor.
                 * @param source Solver to move from.
                 */
                Solver( Solver<ELEMENTTYPE>&& source ) noexcept {
                    swap( *this, source );
                }

                /**
                 * @brief Virtual destructor.
                 */
                virtual ~Solver() = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Solver to assign from.
                 * @return Reference to `*this`.
                 */
                Solver<ELEMENTTYPE>& operator=(
                    Solver<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Creates a heap-allocated deep copy of this solver.
                 * @return Unique pointer to the cloned `Solver`.
                 */
                std::unique_ptr<Solver<ELEMENTTYPE>> clone() const {
                    return std::make_unique<Solver<ELEMENTTYPE>>( *this );
                }

                /**
                 * @brief Exchanges the internal backends of two `Solver`
                 *        instances.
                 * @param a First solver.
                 * @param b Second solver.
                 */
                friend void swap( Solver<ELEMENTTYPE>& a,
                                  Solver<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( a._ptr, b._ptr );
                }

                /**
                 * @brief Checks whether a concrete solver backend is attached.
                 * @return `true` if a backend pointer is present, `false`
                 *         otherwise.
                 */
                explicit operator bool() const {
                    return static_cast<bool>( _ptr );
                }

                /**
                 * @brief Checks whether the solver has a backend and a
                 *        factorized system matrix ready for `solve()`.
                 * @return `true` if ready to solve, `false` otherwise.
                 */
                virtual bool ready() const {
                    return ( _ptr && _ptr->ready() );
                }

                /**
                 * @brief Sets and factorizes the system matrix \f$M\f$ on the
                 *        underlying solver backend.
                 * @param M     Square system matrix.
                 * @param check If `true`, validate structural constraints on
                 *              `M`.
                 * @return Reference to `*this`.
                 * @throws std::logic_error If no backend has been attached or
                 *                          if matrix validation fails.
                 */
                virtual Solver<ELEMENTTYPE>& set_system_matrix(
                    const Matrix<ELEMENTTYPE>& M, bool check = true ) {
                    check_pointer();
                    _ptr->set_system_matrix( M, check );
                    return *this;
                }

                /**
                 * @brief Clears the stored system matrix and cached
                 *        factorization on the backend (no-op if uninitialized).
                 * @return Reference to `*this`.
                 */
                virtual Solver<ELEMENTTYPE>& clear() {
                    if (_ptr) {
                        _ptr->clear();
                    }
                    return *this;
                }

                /**
                 * @brief Solves \f$Ax = \text{RHS}\f$ for a column- or
                 *        row-matrix right-hand side.
                 * @param RHS Right-hand side represented as a single-column or
                 *            single-row matrix.
                 * @return Solution vector \f$x\f$.
                 * @throws std::logic_error If no backend is attached, the
                 *                          solver is not ready, or `RHS` is
                 *                          not a row/column matrix.
                 */
                virtual Vector<ELEMENTTYPE> solve(
                    const Matrix<ELEMENTTYPE>& RHS ) {
                    check_pointer();
                    return _ptr->solve( RHS );
                }

                /**
                 * @brief Solves \f$Ax = \text{RHS}\f$ for a vector right-hand
                 *        side.
                 * @param RHS Right-hand-side vector \f$b\f$.
                 * @return Solution vector \f$x\f$.
                 * @throws std::logic_error If no backend is attached, the
                 *                          solver is not ready, or dimensions
                 *                          do not match.
                 */
                virtual Vector<ELEMENTTYPE> solve(
                    const Vector<ELEMENTTYPE>& RHS ) {
                    check_pointer();
                    return _ptr->solve( RHS );
                }

                /**
                 * @brief Verifies that an internal solver backend is attached.
                 * @throws std::logic_error If the internal backend pointer is
                 *                          null.
                 */
                virtual void check_pointer() const {
                    if (!_ptr) {
                        throw std::logic_error(
                            "Solver: Internal pointer has not been set!" );
                    }
                }

            private:
                std::unique_ptr<abstract_linear_system_solver<ELEMENTTYPE>>
                    _ptr;
        };
    }  // namespace linear
}  // namespace NCPA

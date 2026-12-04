#pragma once

/**
 * @file Solver.hpp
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
        NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE  //
            class Solver<ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC> {
            public:
                Solver() = default;

                Solver(
                    std::unique_ptr<abstract_linear_system_solver<ELEMENTTYPE>>
                        ptr ) :
                    _ptr { std::move( ptr ) } {}

                Solver( const Solver<ELEMENTTYPE>& other ) {
                    if (other._ptr) {
                        _ptr = other._ptr->clone();
                    }
                }

                Solver( Solver<ELEMENTTYPE>&& source ) noexcept {
                    swap( *this, source );
                }

                virtual ~Solver() = default;

                Solver<ELEMENTTYPE>& operator=(
                    Solver<ELEMENTTYPE> other ) noexcept {
                    swap( *this, other );
                    return *this;
                }

                std::unique_ptr<Solver<ELEMENTTYPE>> clone() const {
                    return std::make_unique<Solver<ELEMENTTYPE>>( *this );
                }

                friend void swap( Solver<ELEMENTTYPE>& a,
                                  Solver<ELEMENTTYPE>& b ) noexcept {
                    using std::swap;
                    swap( a._ptr, b._ptr );
                }

                explicit operator bool() const {
                    return static_cast<bool>( _ptr );
                }

                virtual bool ready() const {
                    return ( _ptr && _ptr->ready() );
                }

                virtual Solver<ELEMENTTYPE>& set_system_matrix(
                    const Matrix<ELEMENTTYPE>& M, bool check = true ) {
                    check_pointer();
                    _ptr->set_system_matrix( M, check );
                    return *this;
                }

                virtual Solver<ELEMENTTYPE>& clear() {
                    if (_ptr) {
                        _ptr->clear();
                    }
                    return *this;
                }

                virtual Vector<ELEMENTTYPE> solve(
                    const Matrix<ELEMENTTYPE>& RHS ) {
                    check_pointer();
                    return _ptr->solve( RHS );
                }

                virtual Vector<ELEMENTTYPE> solve(
                    const Vector<ELEMENTTYPE>& RHS ) {
                    check_pointer();
                    return _ptr->solve( RHS );
                }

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

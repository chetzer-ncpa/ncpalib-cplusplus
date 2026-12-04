#pragma once

/**
 * @file abstract_linear_system_solver.hpp
 * @brief Abstract base class for linear system solvers (\f$Ax = b\f$).
 */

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

        template<typename ELEMENTTYPE>
        class abstract_linear_system_solver
            : public CloneBase<abstract_linear_system_solver<ELEMENTTYPE>> {
            public:
                virtual ~abstract_linear_system_solver() = default;

                friend void swap(
                    abstract_linear_system_solver<ELEMENTTYPE>&,
                    abstract_linear_system_solver<ELEMENTTYPE>& ) noexcept {}

                virtual bool ready() const { return false; }

                virtual abstract_linear_system_solver<ELEMENTTYPE>&
                    set_system_matrix(
                        const NCPA::linear::Matrix<ELEMENTTYPE>& M,
                        bool check = true )
                    = 0;
                virtual abstract_linear_system_solver<ELEMENTTYPE>& clear()
                    = 0;
                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Matrix<ELEMENTTYPE>& RHS )
                    = 0;
                virtual NCPA::linear::Vector<ELEMENTTYPE> solve(
                    const NCPA::linear::Vector<ELEMENTTYPE>& RHS )
                    = 0;
        };

    }  // namespace linear
}  // namespace NCPA

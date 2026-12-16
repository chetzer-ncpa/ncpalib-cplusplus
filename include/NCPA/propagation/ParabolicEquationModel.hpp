/**
 * @file NCPA/propagation/ParabolicEquationModel.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @version 1.1.0
 * @brief Abstract base class for 2-D and 3-D parabolic equation (PE) acoustic
 *        propagation models.
 *
 * Specializes `NCPA::propagation::SteppingFieldPropagationModel<DIMS, output_type>`
 * for range-marching parabolic equation solvers (`DIMS` = 2 for `(r, z)`
 * range-vertical marches, or `DIMS` = 3 for `(x, y, z)` / `(r, az, z)` 3-D
 * marches). Concrete PE implementations inherit from
 * `NCPA::Cloneable<Derived, ParabolicEquationModel<DIMS, output_type>>` and
 * implement `_setup()` and `step()` (inheriting the default `_run()` stepping
 * loop).
 *
 * @code{.cpp}
 * #include "NCPA/propagation/ParabolicEquationModel.hpp"
 *
 * class MyPadePE2D
 *     : public NCPA::Cloneable<
 *           MyPadePE2D,
 *           NCPA::propagation::ParabolicEquationModel<2>> {
 *   public:
 *     MyPadePE2D() = default;
 *     bool step() override {
 *         // advance one range step and record into _field_grid;
 *         // return true while steps remain, false when complete
 *         return false;
 *     }
 *   protected:
 *     void _setup() override { _require_atmosphere(); }
 * };
 * @endcode
 */
#pragma once

#include "NCPA/propagation/FieldGrid.hpp"
#include "NCPA/propagation/FieldPropagationModel.hpp"
#include "NCPA/propagation/PropagationModel.hpp"
#include "NCPA/propagation/SteppingFieldPropagationModel.hpp"
#include "NCPA/propagation/SteppingModel.hpp"
#include "NCPA/propagation/ParabolicEquationStarter.hpp"
#include "NCPA/propagation/declarations.hpp"

#include <complex>
#include <cstddef>

namespace NCPA {
    namespace propagation {

        /**
         * @brief Intermediate abstract base class for 2-D and 3-D parabolic
         *        equation propagation models.
         *
         * Inherits directly from
         * `SteppingFieldPropagationModel<DIMS, output_type>` (not `Cloneable`,
         * as this class remains abstract). Concrete PE solvers should inherit
         * from
         * `NCPA::Cloneable<Derived, ParabolicEquationModel<DIMS, output_type>>`
         * and implement `step()`.
         *
         * @tparam DIMS Spatial dimensionality of the PE field (`2` or `3`).
         * @tparam output_type Field element type (defaults to
         *         `std::complex<double>`).
         */
        template<size_t DIMS, typename output_type>
        class ParabolicEquationModel
            : public SteppingFieldPropagationModel<DIMS, output_type> {
                static_assert(
                    DIMS == 2 || DIMS == 3,
                    "ParabolicEquationModel dimensionality must be 2 or 3" );

            public:
                using SteppingFieldPropagationModel<DIMS, output_type>::field;
                using SteppingFieldPropagationModel<DIMS, output_type>::tloss;

                /// @brief Virtual destructor.
                virtual ~ParabolicEquationModel() = default;

            protected:
                /// @brief Initial wave-field starter for the parabolic equation model.
                ParabolicEquationStarter _starter;
        };

    }  // namespace propagation
}  // namespace NCPA

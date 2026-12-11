/**
 * @file NCPA/propagation/SteppingModel.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @version 1.0.0
 * @brief Pure orthogonal interface for step-based propagation models.
 *
 * Defines `NCPA::propagation::SteppingModel`, an abstract mixin interface
 * exposing `step()` for propagation algorithms that advance incrementally
 * (such as range-marching parabolic equations, time-stepping FDTD solvers,
 * and ray-tracing integrators). Because `SteppingModel` does not inherit from
 * `PropagationModel` or `NCPA::CloneBase`, it can be combined with any
 * `PropagationModel` branch (gridded-field or non-field) without introducing
 * diamond inheritance.
 *
 * @code{.cpp}
 * #include "NCPA/propagation.hpp"
 *
 * void run_with_progress( NCPA::propagation::PropagationModel& model,
 *                         NCPA::propagation::SteppingModel& stepper ) {
 *     model.setup();
 *     size_t steps = 0;
 *     while (stepper.step()) {
 *         ++steps;
 *     }
 * }
 * @endcode
 */
#pragma once

namespace NCPA {
    namespace propagation {

        /**
         * @brief Pure interface for propagation models that advance
         *        incrementally via discrete steps.
         *
         * Designed as an orthogonal mixin (not inheriting from
         * `PropagationModel` or `NCPA::CloneBase`) so both gridded-field
         * models (`SteppingFieldPropagationModel` / `ParabolicEquationModel`)
         * and non-field models (such as ray tracers) can share a uniform
         * stepping contract with zero diamond inheritance.
         */
        class SteppingModel {
            public:
                /// @brief Virtual destructor.
                virtual ~SteppingModel() = default;

                /**
                 * @brief Advances the propagation solver by one discrete step
                 *        (e.g., one range increment, time step, or ray
                 *        integration step).
                 * @return `true` if a step was performed and further steps
                 *         remain (or should be attempted); `false` once the
                 *         stopping condition has been reached and stepping is
                 *         complete.
                 */
                virtual bool step() = 0;
        };

    }  // namespace propagation
}  // namespace NCPA

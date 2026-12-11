/**
 * @file NCPA/propagation/SteppingFieldPropagationModel.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @version 1.0.0
 * @brief Abstract base class for step-based structured-grid propagation models.
 *
 * Combines `NCPA::propagation::FieldPropagationModel<DIMS, output_type>` with
 * the orthogonal `NCPA::propagation::SteppingModel` interface and provides a
 * default `_run()` implementation that drives `while (this->step()) {}`.
 * Non-stepping gridded models (such as normal modes or wavenumber integration)
 * inherit directly from `FieldPropagationModel<DIMS, output_type>` instead.
 *
 * @code{.cpp}
 * #include "NCPA/propagation/SteppingFieldPropagationModel.hpp"
 *
 * class Marching2D
 *     : public NCPA::Cloneable<
 *           Marching2D,
 *           NCPA::propagation::SteppingFieldPropagationModel<2>> {
 *   public:
 *     Marching2D() = default;
 *     bool step() override {
 *         // advance one range step; return false when finished
 *         return false;
 *     }
 *   protected:
 *     void _setup() override { ... }
 * };
 * @endcode
 */
#pragma once

#include "NCPA/propagation/FieldPropagationModel.hpp"
#include "NCPA/propagation/SteppingModel.hpp"
#include "NCPA/propagation/declarations.hpp"

#include <complex>
#include <cstddef>

namespace NCPA {
    namespace propagation {

        /**
         * @brief Intermediate abstract base class for structured-grid
         *        propagation models that execute by stepping (such as
         *        parabolic equation and finite-difference solvers).
         *
         * Inherits from `FieldPropagationModel<DIMS, output_type>` and the
         * orthogonal `SteppingModel` interface (no diamond inheritance).
         * Leaves `step()` pure virtual and supplies a default `_run()` loop
         * calling `while (this->step()) {}`. Concrete leaf subclasses should
         * inherit from
         * `NCPA::Cloneable<Derived, SteppingFieldPropagationModel<DIMS, output_type>>`
         * (or a specialized child such as `ParabolicEquationModel`).
         *
         * @tparam DIMS Spatial dimensionality of the computed field (`1`, `2`,
         *         or `3`).
         * @tparam output_type Field element type (defaults to
         *         `std::complex<double>`).
         */
        template<size_t DIMS, typename output_type>
        class SteppingFieldPropagationModel
            : public FieldPropagationModel<DIMS, output_type>,
              public SteppingModel {
            public:
                using FieldPropagationModel<DIMS, output_type>::field;
                using FieldPropagationModel<DIMS, output_type>::tloss;

                /// @brief Virtual destructor.
                virtual ~SteppingFieldPropagationModel() = default;

                /**
                 * @brief Advances the propagation solver by one discrete step.
                 * @return `true` while additional steps remain; `false` when
                 *         stepping has completed.
                 */
                bool step() override = 0;

            protected:
                /**
                 * @brief Default execution loop repeatedly invoking `step()`
                 *        until it returns `false`.
                 *
                 * Subclasses that require pre- or post-loop processing may
                 * override `_run()` (and optionally delegate to
                 * `SteppingFieldPropagationModel::_run()`).
                 */
                void _run() override {
                    while (this->step()) {}
                }
        };

    }  // namespace propagation
}  // namespace NCPA

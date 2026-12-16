/**
 * @file NCPA/propagation.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical
 * Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @brief Top-level umbrella header for the `NCPA::propagation` acoustic
 *        propagation modeling framework.
 *
 * Includes shared forward declarations, `FieldGrid` / `AxisValue` /
 * `FieldSliceResult` and complex-field conversion utilities, the abstract
 * `PropagationModel` root class, the orthogonal `SteppingModel` interface,
 * `FieldPropagationModel<DIMS, output_type>`,
 * `SteppingFieldPropagationModel<DIMS, output_type>`, and
 * `ParabolicEquationModel<DIMS, output_type>`.
 *
 * @code{.cpp}
 * #include "NCPA/propagation.hpp"
 *
 * using namespace NCPA::propagation;
 *
 * // Stepping PE models inherit from NCPA::Cloneable<Derived,
 * ParabolicEquationModel<2>>
 * // and implement _setup() and step(); non-stepping models (e.g., normal
 * modes)
 * // inherit from NCPA::Cloneable<Derived, FieldPropagationModel<DIMS>>.
 * @endcode
 */

/**
 * @namespace NCPA::propagation
 * @brief Polymorphic acoustic propagation model hierarchy and structured
 *        N-dimensional field representations.
 *
 * Provides `PropagationModel` (`Configurable` + `CloneBase` + atmosphere +
 * lifecycle), `SteppingModel` (orthogonal stepping interface),
 * `FieldGrid<N, T>` with unit-aware axis slicing and dB/magnitude/phase
 * conversions, `FieldPropagationModel<DIMS, output_type>`,
 * `SteppingFieldPropagationModel<DIMS, output_type>`, and
 * `ParabolicEquationModel<DIMS, output_type>`.
 */
#pragma once

#include "NCPA/propagation/generic_starter.hpp"
#include "NCPA/propagation/declarations.hpp"
#include "NCPA/propagation/FieldGrid.hpp"
#include "NCPA/propagation/FieldPropagationModel.hpp"
#include "NCPA/propagation/gaussian_starter.hpp"
#include "NCPA/propagation/ParabolicEquationModel.hpp"
#include "NCPA/propagation/ParabolicEquationStarter.hpp"
#include "NCPA/propagation/PropagationModel.hpp"
#include "NCPA/propagation/SteppingFieldPropagationModel.hpp"
#include "NCPA/propagation/SteppingModel.hpp"

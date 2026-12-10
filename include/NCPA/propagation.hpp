/**
 * @file NCPA/propagation.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 10, 2026
 * @version 1.0.0
 * @brief Top-level umbrella header for the `NCPA::propagation` acoustic
 *        propagation modeling framework.
 *
 * Includes shared forward declarations, `FieldGrid` / `AxisValue` /
 * `FieldSliceResult` and complex-field conversion utilities, the abstract
 * `PropagationModel` root class, `FieldPropagationModel<DIMS, output_type>`,
 * and `ParabolicEquationModel<DIMS, output_type>`.
 *
 * @code{.cpp}
 * #include "NCPA/propagation.hpp"
 *
 * using namespace NCPA::propagation;
 *
 * // Concrete models inherit from NCPA::Cloneable<Derived, ParabolicEquationModel<2>>
 * // and expose setup(), run(), field(), tloss(), tloss(constant_axes), and tloss_db().
 * @endcode
 */

/**
 * @namespace NCPA::propagation
 * @brief Polymorphic acoustic propagation model hierarchy and structured
 *        N-dimensional field representations.
 *
 * Provides `PropagationModel` (`Configurable` + `CloneBase` + atmosphere +
 * lifecycle), `FieldGrid<N, T>` with unit-aware axis slicing and dB/magnitude/
 * phase conversions, `FieldPropagationModel<DIMS, output_type>`, and
 * `ParabolicEquationModel<DIMS, output_type>`.
 */
#pragma once

#include "NCPA/propagation/declarations.hpp"
#include "NCPA/propagation/FieldGrid.hpp"
#include "NCPA/propagation/PropagationModel.hpp"
#include "NCPA/propagation/FieldPropagationModel.hpp"
#include "NCPA/propagation/ParabolicEquationModel.hpp"

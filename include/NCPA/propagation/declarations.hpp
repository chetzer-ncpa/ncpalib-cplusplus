/**
 * @file NCPA/propagation/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 11, 2026
 * @version 1.1.0
 * @brief Forward declarations and shared type aliases for `NCPA::propagation`.
 *
 * Declares the core grid, axis-slice, and polymorphic propagation model types
 * shared across parabolic equation, normal mode, wavenumber integration, and
 * other acoustic propagation backends.
 *
 * @code{.cpp}
 * #include "NCPA/propagation/declarations.hpp"
 *
 * using namespace NCPA::propagation;
 *
 * model_ptr_t model;  // Polymorphic handle to any PropagationModel subclass
 * @endcode
 */
#pragma once

#include <complex>
#include <cstddef>
#include <memory>

namespace NCPA {
    namespace propagation {

        template<size_t N, typename T = std::complex<double>>
        struct FieldGrid;

        struct AxisValue;

        class PropagationModel;

        class SteppingModel;

        template<size_t DIMS, typename output_type = std::complex<double>>
        class FieldPropagationModel;

        template<size_t DIMS, typename output_type = std::complex<double>>
        class SteppingFieldPropagationModel;

        template<size_t DIMS, typename output_type = std::complex<double>>
        class ParabolicEquationModel;

        /// @brief Owning smart pointer to a polymorphic `PropagationModel`.
        using model_ptr_t = std::unique_ptr<PropagationModel>;

    }  // namespace propagation
}  // namespace NCPA

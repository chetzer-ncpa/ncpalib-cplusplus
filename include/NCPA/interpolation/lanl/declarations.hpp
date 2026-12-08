/**
 * @file NCPA/interpolation/lanl/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Forward declarations for the LANL InfraGA interpolation engines.
 *
 * Forward-declares the modern 1-D, 2-D, and 3-D LANL spline classes in
 * `NCPA::interpolation::LANL` when `NCPA_ENABLE_LANL` is enabled.
 *
 * @code{.cpp}
 * #include "NCPA/interpolation/lanl/declarations.hpp"
 * #include <memory>
 *
 * #if NCPA_ENABLE_LANL
 * std::unique_ptr<NCPA::interpolation::LANL::NaturalCubicSpline1D<double>> ptr;
 * #endif
 * @endcode
 */
#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_LANL
namespace NCPA {
    namespace interpolation {
        namespace LANL {
            /**
             * @brief Common base class for 1-D LANL InfraGA spline engines.
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class LANLSpline1D;

            /**
             * @brief 1-D piecewise linear spline engine (LANL InfraGA).
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class LinearSpline1D;

            /**
             * @brief 1-D natural cubic spline engine (LANL InfraGA).
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class NaturalCubicSpline1D;

            /**
             * @brief 2-D bicubic Hermite spline engine (LANL InfraGA).
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class BicubicSpline2D;

            /**
             * @brief 2-D natural cubic spline engine (LANL InfraGA).
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class NaturalSpline2D;

            /**
             * @brief 3-D hybrid bicubic/natural-cubic spline engine (LANL InfraGA).
             * @tparam FloatType Floating-point scalar type.
             */
            template<typename FloatType>
            class HybridSpline3D;
        }  // namespace LANL
    }  // namespace interpolation
}  // namespace NCPA
#endif

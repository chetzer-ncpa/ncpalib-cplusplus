#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_LANL
namespace NCPA {
    namespace interpolation {
        namespace LANL {
            template<typename FloatType>
            class LANLSpline1D;

            template<typename FloatType>
            class LinearSpline1D;

            template<typename FloatType>
            class NaturalCubicSpline1D;

            template<typename FloatType>
            class BicubicSpline2D;

            template<typename FloatType>
            class NaturalSpline2D;

            template<typename FloatType>
            class HybridSpline3D;
        }  // namespace LANL
    }  // namespace interpolation
}  // namespace NCPA
#endif

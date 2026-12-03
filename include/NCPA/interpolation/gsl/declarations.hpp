#pragma once

#include "NCPA/extern.hpp"
#include "NCPA/interpolation/exceptions.hpp"

#if NCPA_ENABLE_GSL
#  include "gsl/gsl_spline.h"

namespace NCPA {
    namespace interpolation {
        namespace GSL {
            template<typename FloatType>
            class GSLSpline;
        }  // namespace GSL
    }  // namespace interpolation
}  // namespace NCPA
#endif

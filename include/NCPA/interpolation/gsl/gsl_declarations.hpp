#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_GSL
#  include "gsl/gsl_interp.h"
#  include "gsl/gsl_spline.h"
#  include "NCPA/interpolation/declarations.hpp"
#  include "NCPA/interpolation/defines.hpp"

namespace NCPA {
    namespace interpolation {
        namespace GSL {
            DECLARE_GENERIC_INTERPOLATOR_TEMPLATE_WITH_PARAM(
                gsl_spline_1d, NCPA::interpolation::_spline_1d,
                const gsl_interp_type * );
        }
    }  // namespace interpolation
}  // namespace NCPA
#endif

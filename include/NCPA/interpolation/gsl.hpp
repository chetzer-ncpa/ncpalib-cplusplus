#pragma once

#include "NCPA/extern.hpp"
#include "NCPA/interpolation/declarations.hpp"

#if NCPA_ENABLE_GSL
// new API
#  include "NCPA/interpolation/gsl/declarations.hpp"
#  include "NCPA/interpolation/gsl/functions.hpp"
#  include "NCPA/interpolation/gsl/GSLSpline.hpp"

// old API
#  include "NCPA/interpolation/gsl/gsl_declarations.hpp"
#  include "NCPA/interpolation/gsl/gsl_interpolators.hpp"
#endif

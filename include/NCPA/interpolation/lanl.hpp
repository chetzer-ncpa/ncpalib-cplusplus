#pragma once

#include "NCPA/extern.hpp"

#if NCPA_ENABLE_LANL
// new API
#  include "NCPA/interpolation/lanl/declarations.hpp"
#  include "NCPA/interpolation/lanl/Common.hpp"
#  include "NCPA/interpolation/lanl/Spline1D.hpp"
#  include "NCPA/interpolation/lanl/LinearSpline1D.hpp"
#  include "NCPA/interpolation/lanl/NaturalCubicSpline1D.hpp"
#  include "NCPA/interpolation/lanl/NaturalSpline2D.hpp"
#  include "NCPA/interpolation/lanl/BicubicSpline2D.hpp"
#  include "NCPA/interpolation/lanl/HybridSpline3D.hpp"

// old API
#  include "NCPA/interpolation/lanl/lanl_declarations.hpp"
#  include "NCPA/interpolation/lanl/lanl_spline_1d.hpp"
#  include "NCPA/interpolation/lanl/lanl_linear_spline_1d.hpp"
#  include "NCPA/interpolation/lanl/lanl_natural_cubic_spline_1d.hpp"
#  include "NCPA/interpolation/lanl/lanl_natural_spline_2d.hpp"
#  include "NCPA/interpolation/lanl/lanl_bicubic_spline_2d.hpp"
#  include "NCPA/interpolation/lanl/lanl_hybrid_spline_3d.hpp"
#endif

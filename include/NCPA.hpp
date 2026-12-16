/**
 * @file NCPA.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Top-level convenience umbrella header including all NCPAlib C++ modules.
 *
 * Includes the complete NCPAlib C++ public interface: multidimensional arrays,
 * units, interpolation, atmospheric modeling, linear algebra, configuration,
 * propagation models, DSP, math, logging, strings, files, and cloning utilities.
 *
 * @code{.cpp}
 * #include "NCPA.hpp"
 *
 * NCPA::arrays::SmartArray<2, double> grid( 4, 4 );
 * grid.zero();
 * @endcode
 */
#pragma once

#include "NCPA/approx.hpp"
#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/configuration.hpp"
#include "NCPA/constants.hpp"
#include "NCPA/defines.hpp"
#include "NCPA/dsp.hpp"
#include "NCPA/exceptions.hpp"
#include "NCPA/extern.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/linearalgebra.hpp"
#include "NCPA/logging.hpp"
#include "NCPA/math.hpp"
#include "NCPA/propagation.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/types.hpp"
#include "NCPA/units.hpp"

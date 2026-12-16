/**
 * @file NCPA/extern/armadillo_no_fftw3.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Wrapper header including Armadillo with FFTW3 explicitly disabled.
 *
 * Defines `ARMA_DONT_USE_FFTW3` before including `<armadillo>`.
 *
 * @code{.cpp}
 * #include "NCPA/extern/armadillo_no_fftw3.hpp"
 * @endcode
 */
#pragma once

#ifndef NCPA_ARMADILLO_INCLUDED

#  ifdef ARMA_USE_FFTW3
#    undef ARMA_USE_FFTW3
#  endif

#  ifndef ARMA_DONT_USE_FFTW3
#    define ARMA_DONT_USE_FFTW3
#  endif

#  define NCPA_ARMADILLO_INCLUDED
#  include <armadillo>

#else
static_assert( false, "Armadillo header library not accessible" );
#endif

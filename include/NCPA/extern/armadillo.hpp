/**
 * @file NCPA/extern/armadillo.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Wrapper header including Armadillo with automatic FFTW3 detection.
 *
 * Enables `ARMA_USE_FFTW3` when `fftw3.h` is available before including
 * `<armadillo>`.
 *
 * @code{.cpp}
 * #include "NCPA/extern/armadillo.hpp"
 * @endcode
 */
#pragma once

#ifndef NCPA_ARMADILLO_INCLUDED
#  if __has_include( "armadillo" )
#    if __has_include( "fftw3.h" )
#      ifndef ARMA_USE_FFTW3
#        define ARMA_USE_FFTW3
#      endif
#      ifdef ARMA_DONT_USE_FFTW3
#        undef ARMA_DONT_USE_FFTW3
#      endif
#    endif
#    include <armadillo>
#    define NCPA_ARMADILLO_INCLUDED
#  else
static_assert( false, "Armadillo header library not accessible" );
#  endif
#endif

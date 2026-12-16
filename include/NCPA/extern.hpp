/**
 * @file NCPA/extern.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical
 * Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @brief Feature-detection and opt-in/opt-out macros for optional external
 *        libraries (nlohmann/json, GSL, and LANL).
 *
 * Each configurable library follows a three-flag convention:
 * - `NCPA_HAVE_<LIB>`: `1` if the library is available in the build
 *   environment, `0` otherwise (auto-detected via `__has_include`, or
 *   overridable on the compiler command line).
 * - `NCPA_USE_<LIB>`: `1` if the user wants to enable the library when
 *   available, `0` to disable it explicitly (defaults to `1`).
 * - `NCPA_ENABLE_<LIB>`: logical AND of `NCPA_HAVE_<LIB>` and
 *   `NCPA_USE_<LIB>` (`1` or `0`). All library-specific classes, enums, and
 *   factory branches are gated on `NCPA_ENABLE_<LIB>`.
 *
 * @code{.cpp}
 * // Disable GSL even if installed:
 * //   g++ -DNCPA_USE_GSL=0 ...
 * // Disable LANL interpolators:
 * //   g++ -DNCPA_USE_LANL=0 ...
 * #include "NCPA/extern.hpp"
 *
 * #if NCPA_ENABLE_GSL
 *     // GSL-backed classes and enums are available
 * #endif
 * #if NCPA_ENABLE_LANL
 *     // LANL interpolation backends are available
 * #endif
 * @endcode
 */
#pragma once

// -------------------------------------------------------------------------
// nlohmann/json
// -------------------------------------------------------------------------
/**
 * @def HAVE_NLOHMANN_JSON_HPP
 * @brief Evaluates to @c true if @c "nlohmann/json.hpp" is available and
 *        included, or @c false otherwise.
 */
#ifdef HAVE_NLOHMANN_JSON_HPP
#  undef HAVE_NLOHMANN_JSON_HPP
#endif

#if __has_include( "nlohmann/json.hpp" )
#  include "nlohmann/json.hpp"
#  define HAVE_NLOHMANN_JSON_HPP true
#else
#  define HAVE_NLOHMANN_JSON_HPP false
#endif

// -------------------------------------------------------------------------
// GNU Scientific Library (GSL)
// -------------------------------------------------------------------------
/**
 * @def NCPA_HAVE_GSL
 * @brief Set to @c 1 if the GNU Scientific Library headers are available in
 *        the build environment, or @c 0 otherwise. Overridable via compiler
 *        flags.
 */
#ifndef NCPA_HAVE_GSL
#  if __has_include( "gsl/gsl_spline.h" )
#    define NCPA_HAVE_GSL 1
#  else
#    define NCPA_HAVE_GSL 0
#  endif
#endif

/**
 * @def NCPA_USE_GSL
 * @brief User opt-in/opt-out switch for GSL support (defaults to @c 1). Set
 *        to @c 0 on the compiler command line to disable GSL even if
 * installed.
 */
#ifndef NCPA_USE_GSL
#  define NCPA_USE_GSL 1
#endif

/**
 * @def NCPA_ENABLE_GSL
 * @brief Evaluates to @c 1 when GSL is both available (@ref NCPA_HAVE_GSL) and
 *        enabled (@ref NCPA_USE_GSL), or @c 0 otherwise.
 */
#if NCPA_HAVE_GSL && NCPA_USE_GSL
#  define NCPA_ENABLE_GSL 1
#else
#  define NCPA_ENABLE_GSL 0
#endif

/**
 * @def NCPA_HAVE_GSL_STEFFEN
 * @brief Set to @c 1 if GSL version 2.0 or later is available (providing
 *        Steffen monotonic spline interpolation), or @c 0 otherwise.
 */
#ifndef NCPA_HAVE_GSL_STEFFEN
#  if NCPA_ENABLE_GSL
#    include "gsl/gsl_version.h"
#    if defined( GSL_MAJOR_VERSION ) && GSL_MAJOR_VERSION >= 2
#      define NCPA_HAVE_GSL_STEFFEN 1
#    else
#      define NCPA_HAVE_GSL_STEFFEN 0
#    endif
#  else
#    define NCPA_HAVE_GSL_STEFFEN 0
#  endif
#endif

/**
 * @def NCPA_USE_GSL_STEFFEN
 * @brief User opt-in/opt-out switch for GSL Steffen interpolation support
 *        (defaults to @c 1).
 */
#ifndef NCPA_USE_GSL_STEFFEN
#  define NCPA_USE_GSL_STEFFEN 1
#endif

/**
 * @def NCPA_ENABLE_GSL_STEFFEN
 * @brief Evaluates to @c 1 when GSL Steffen interpolation is available and
 *        enabled, or @c 0 otherwise.
 */
#if NCPA_ENABLE_GSL && NCPA_HAVE_GSL_STEFFEN && NCPA_USE_GSL_STEFFEN
#  define NCPA_ENABLE_GSL_STEFFEN 1
#else
#  define NCPA_ENABLE_GSL_STEFFEN 0
#endif

// -------------------------------------------------------------------------
// LANL InfraGA interpolation backend
// -------------------------------------------------------------------------
/**
 * @def NCPA_HAVE_LANL
 * @brief Set to @c 1 if the LANL InfraGA interpolation headers are available
 *        in the build environment, or @c 0 otherwise. Overridable via compiler
 *        flags.
 */
#ifndef NCPA_HAVE_LANL
#  if __has_include( "NCPA/interpolation/lanl/Common.hpp" )
#    define NCPA_HAVE_LANL 1
#  else
#    define NCPA_HAVE_LANL 0
#  endif
#endif

/**
 * @def NCPA_USE_LANL
 * @brief User opt-in/opt-out switch for LANL interpolation backend support
 *        (defaults to @c 1).
 */
#ifndef NCPA_USE_LANL
#  define NCPA_USE_LANL 1
#endif

/**
 * @def NCPA_ENABLE_LANL
 * @brief Evaluates to @c 1 when the LANL interpolation backend is both
 *        available (@ref NCPA_HAVE_LANL) and enabled (@ref NCPA_USE_LANL), or
 *        @c 0 otherwise.
 */
#if NCPA_HAVE_LANL && NCPA_USE_LANL
#  define NCPA_ENABLE_LANL 1
#else
#  define NCPA_ENABLE_LANL 0
#endif

// -------------------------------------------------------------------------
// NetCDF C++ Library
// -------------------------------------------------------------------------
/**
 * @def NCPA_HAVE_NETCDF
 * @brief Set to @c 1 if the NetCDF headers are available
 *        in the build environment, or @c 0 otherwise. Overridable via compiler
 *        flags.
 */
#ifndef NCPA_HAVE_NETCDF
#  if __has_include( "netcdf" )
#    define NCPA_HAVE_NETCDF 1
#  else
#    define NCPA_HAVE_NETCDF 0
#  endif
#endif

/**
 * @def NCPA_USE_NETCDF
 * @brief User opt-in/opt-out switch for LANL interpolation backend support
 *        (defaults to @c 1).
 */
#ifndef NCPA_USE_NETCDF
#  define NCPA_USE_NETCDF 1
#endif

/**
 * @def NCPA_ENABLE_NETCDF
 * @brief Evaluates to @c 1 when the LANL interpolation backend is both
 *        available (@ref NCPA_HAVE_LANL) and enabled (@ref NCPA_USE_LANL), or
 *        @c 0 otherwise.
 */
#if NCPA_HAVE_NETCDF && NCPA_USE_NETCDF
#  define NCPA_ENABLE_NETCDF 1
#else
#  define NCPA_ENABLE_NETCDF 0
#endif

// -------------------------------------------------------------------------
// FFTW3 C++ Library
// -------------------------------------------------------------------------
/**
 * @def NCPA_HAVE_FFTW3
 * @brief Set to @c 1 if the FFTW headers are available
 *        in the build environment, or @c 0 otherwise. Overridable via compiler
 *        flags.
 */
#ifndef NCPA_HAVE_FFTW3
#  if __has_include( "fftw3.h" )
#    define NCPA_HAVE_FFTW3 1
#else
#define NCPA_HAVE_FFTW3 0
#  endif
#endif

/**
 * @def NCPA_USE_FFTW3
 * @brief User opt-in/opt-out switch for FFTW (defaults to @c 1).
 */
#ifndef NCPA_USE_FFTW3
#  define NCPA_USE_FFTW3 1
#endif

/**
 * @def NCPA_ENABLE_FFTW3
 * @brief Evaluates to @c 1 when the FFTW is both
 *        available (@ref NCPA_HAVE_FFTW3) and enabled (@ref NCPA_USE_FFTW3), or
 *        @c 0 otherwise.
 */
#if NCPA_HAVE_FFTW3 && NCPA_USE_FFTW3
#  define NCPA_ENABLE_FFTW3 1
#else
#  define NCPA_ENABLE_FFTW3 0
#endif

// -------------------------------------------------------------------------
// PocketFFT C++ Library
// -------------------------------------------------------------------------
/**
 * @def NCPA_HAVE_POCKETFFT
 * @brief Set to @c 1 if the PocketFFT headers are available
 *        in the build environment, or @c 0 otherwise. Overridable via compiler
 *        flags.
 */
#ifndef NCPA_HAVE_POCKETFFT
#  if __has_include( "pocketfft_hdronly.h" )
#    define NCPA_HAVE_POCKETFFT 1
#else
#define NCPA_HAVE_POCKETFFT 0
#  endif
#endif

/**
 * @def NCPA_USE_POCKETFFT
 * @brief User opt-in/opt-out switch for PocketFFT (defaults to @c 1).
 */
#ifndef NCPA_USE_POCKETFFT
#  define NCPA_USE_POCKETFFT 1
#endif

/**
 * @def NCPA_ENABLE_POCKETFFT
 * @brief Evaluates to @c 1 when PocketFFT is both
 *        available (@ref NCPA_HAVE_POCKETFFT) and enabled (@ref NCPA_USE_POCKETFFT), or
 *        @c 0 otherwise.
 */
#if NCPA_HAVE_POCKETFFT && NCPA_USE_POCKETFFT
#  define NCPA_ENABLE_POCKETFFT 1
#else
#  define NCPA_ENABLE_POCKETFFT 0
#endif


/**
 * @file extern.hpp
 * @brief Feature-detection and opt-in/opt-out macros for optional and external
 *        libraries (GSL, LANL, nlohmann/json).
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
 * //   clang++ -DNCPA_USE_GSL=0 ...
 * // Disable LANL interpolators:
 * //   clang++ -DNCPA_USE_LANL=0 ...
 * #include "NCPA/extern.hpp"
 * #if NCPA_ENABLE_GSL
 *     // GSL-backed classes and enums are available
 * #endif
 * @endcode
 */
#pragma once

// -------------------------------------------------------------------------
// nlohmann/json
// -------------------------------------------------------------------------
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
#ifndef NCPA_HAVE_GSL
#  if __has_include( "gsl/gsl_spline.h" )
#    define NCPA_HAVE_GSL 1
#  else
#    define NCPA_HAVE_GSL 0
#  endif
#endif

#ifndef NCPA_USE_GSL
#  define NCPA_USE_GSL 1
#endif

#if NCPA_HAVE_GSL && NCPA_USE_GSL
#  define NCPA_ENABLE_GSL 1
#else
#  define NCPA_ENABLE_GSL 0
#endif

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

#ifndef NCPA_USE_GSL_STEFFEN
#  define NCPA_USE_GSL_STEFFEN 1
#endif

#if NCPA_ENABLE_GSL && NCPA_HAVE_GSL_STEFFEN && NCPA_USE_GSL_STEFFEN
#  define NCPA_ENABLE_GSL_STEFFEN 1
#else
#  define NCPA_ENABLE_GSL_STEFFEN 0
#endif

// -------------------------------------------------------------------------
// LANL InfraGA interpolation backend
// -------------------------------------------------------------------------
#ifndef NCPA_HAVE_LANL
#  if __has_include( "NCPA/interpolation/lanl/Common.hpp" )
#    define NCPA_HAVE_LANL 1
#  else
#    define NCPA_HAVE_LANL 0
#  endif
#endif

#ifndef NCPA_USE_LANL
#  define NCPA_USE_LANL 1
#endif

#if NCPA_HAVE_LANL && NCPA_USE_LANL
#  define NCPA_ENABLE_LANL 1
#else
#  define NCPA_ENABLE_LANL 0
#endif

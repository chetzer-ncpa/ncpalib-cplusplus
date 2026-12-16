/**
 * @file NCPA/atmosphere/readers/wrf_variables.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Default NetCDF dimension and variable names for WRF atmospheric files.
 *
 * Defines compile-time-overridable string constants in `NCPA::atmos::WRF`
 * specifying the NetCDF dimension and variable names read by `WRFReader3D`.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere/readers/wrf_variables.hpp"
 *
 * auto z_dim = NCPA::atmos::WRF::dimname_z;  // "bottom_top"
 * @endcode
 */
#pragma once

#include <string_view>

namespace NCPA {
    namespace atmos {
        /**
         * @namespace NCPA::atmos::WRF
         * @brief Default NetCDF dimension and variable names for WRF files.
         */
        namespace WRF {
/// @brief Unstaggered west-east (x) dimension name.
#ifdef NCPA_WRF_DIMNAME_X
            inline constexpr std::string_view dimname_x = NCPA_WRF_DIMNAME_X;
#else
            inline constexpr std::string_view dimname_x = "west_east";
#endif

/// @brief Unstaggered south-north (y) dimension name.
#ifdef NCPA_WRF_DIMNAME_Y
            inline constexpr std::string_view dimname_y = NCPA_WRF_DIMNAME_Y;
#else
            inline constexpr std::string_view dimname_y = "south_north";
#endif

/// @brief Unstaggered vertical (z) dimension name.
#ifdef NCPA_WRF_DIMNAME_Z
            inline constexpr std::string_view dimname_z = NCPA_WRF_DIMNAME_Z;
#else
            inline constexpr std::string_view dimname_z = "bottom_top";
#endif

/// @brief Staggered west-east (x) dimension name.
#ifdef NCPA_WRF_DIMNAME_X_STAGGERED
            inline constexpr std::string_view dimname_x_staggered
                = NCPA_WRF_DIMNAME_X_STAGGERED;
#else
            inline constexpr std::string_view dimname_x_staggered
                = "west_east_stag";
#endif

/// @brief Staggered south-north (y) dimension name.
#ifdef NCPA_WRF_DIMNAME_Y_STAGGERED
            inline constexpr std::string_view dimname_y_staggered
                = NCPA_WRF_DIMNAME_Y_STAGGERED;
#else
            inline constexpr std::string_view dimname_y_staggered
                = "south_north_stag";
#endif

/// @brief Staggered vertical (z) dimension name.
#ifdef NCPA_WRF_DIMNAME_Z_STAGGERED
            inline constexpr std::string_view dimname_z_staggered
                = NCPA_WRF_DIMNAME_Z_STAGGERED;
#else
            inline constexpr std::string_view dimname_z_staggered
                = "bottom_top_stag";
#endif

/// @brief Perturbation geopotential variable name.
#ifdef NCPA_WRF_VARNAME_PH
            inline constexpr std::string_view varname_ph = NCPA_WRF_VARNAME_PH;
#else
            inline constexpr std::string_view varname_ph = "PH";
#endif

/// @brief Base-state geopotential variable name.
#ifdef NCPA_WRF_VARNAME_PHB
            inline constexpr std::string_view varname_phb
                = NCPA_WRF_VARNAME_PHB;
#else
            inline constexpr std::string_view varname_phb = "PHB";
#endif

/// @brief Perturbation pressure variable name.
#ifdef NCPA_WRF_VARNAME_P
            inline constexpr std::string_view varname_p = NCPA_WRF_VARNAME_P;
#else
            inline constexpr std::string_view varname_p = "P";
#endif

/// @brief Base-state pressure variable name.
#ifdef NCPA_WRF_VARNAME_PB
            inline constexpr std::string_view varname_pb = NCPA_WRF_VARNAME_PB;
#else
            inline constexpr std::string_view varname_pb = "PB";
#endif

/// @brief Perturbation potential temperature variable name.
#ifdef NCPA_WRF_VARNAME_T
            inline constexpr std::string_view varname_t = NCPA_WRF_VARNAME_T;
#else
            inline constexpr std::string_view varname_t = "T";
#endif

/// @brief Zonal (x) wind component variable name.
#ifdef NCPA_WRF_VARNAME_U
            inline constexpr std::string_view varname_u = NCPA_WRF_VARNAME_U;
#else
            inline constexpr std::string_view varname_u = "U";
#endif

/// @brief Meridional (y) wind component variable name.
#ifdef NCPA_WRF_VARNAME_V
            inline constexpr std::string_view varname_v = NCPA_WRF_VARNAME_V;
#else
            inline constexpr std::string_view varname_v = "V";
#endif

/// @brief Latitude grid variable name.
#ifdef NCPA_WRF_VARNAME_XLAT
            inline constexpr std::string_view varname_xlat
                = NCPA_WRF_VARNAME_XLAT;
#else
            inline constexpr std::string_view varname_xlat = "XLAT";
#endif

/// @brief Longitude grid variable name.
#ifdef NCPA_WRF_VARNAME_XLONG
            inline constexpr std::string_view varname_xlong
                = NCPA_WRF_VARNAME_XLONG;
#else
            inline constexpr std::string_view varname_xlong = "XLONG";
#endif
        }  // namespace WRF
    }  // namespace atmos
}  // namespace NCPA

#pragma once

#include <string_view>

namespace NCPA {
    namespace atmos {
        namespace WRF {
#ifdef NCPA_WRF_DIMNAME_X
            inline constexpr std::string_view dimname_x = NCPA_WRF_DIMNAME_X;
#else
            inline constexpr std::string_view dimname_x = "west_east";
#endif

#ifdef NCPA_WRF_DIMNAME_Y
            inline constexpr std::string_view dimname_y = NCPA_WRF_DIMNAME_Y;
#else
            inline constexpr std::string_view dimname_y = "south_north";
#endif

#ifdef NCPA_WRF_DIMNAME_Z
            inline constexpr std::string_view dimname_z = NCPA_WRF_DIMNAME_Z;
#else
            inline constexpr std::string_view dimname_z = "bottom_top";
#endif

#ifdef NCPA_WRF_DIMNAME_X_STAGGERED
            inline constexpr std::string_view dimname_x_staggered
                = NCPA_WRF_DIMNAME_X_STAGGERED;
#else
            inline constexpr std::string_view dimname_x_staggered
                = "west_east_stag";
#endif

#ifdef NCPA_WRF_DIMNAME_Y_STAGGERED
            inline constexpr std::string_view dimname_y_staggered
                = NCPA_WRF_DIMNAME_Y_STAGGERED;
#else
            inline constexpr std::string_view dimname_y_staggered
                = "south_north_stag";
#endif

#ifdef NCPA_WRF_DIMNAME_Z_STAGGERED
            inline constexpr std::string_view dimname_z_staggered
                = NCPA_WRF_DIMNAME_Z_STAGGERED;
#else
            inline constexpr std::string_view dimname_z_staggered
                = "bottom_top_stag";
#endif

#ifdef NCPA_WRF_VARNAME_PH
            inline constexpr std::string_view varname_ph = NCPA_WRF_VARNAME_PH;
#else
            inline constexpr std::string_view varname_ph = "PH";
#endif

#ifdef NCPA_WRF_VARNAME_PHB
            inline constexpr std::string_view varname_phb
                = NCPA_WRF_VARNAME_PHB;
#else
            inline constexpr std::string_view varname_phb = "PHB";
#endif

#ifdef NCPA_WRF_VARNAME_P
            inline constexpr std::string_view varname_p = NCPA_WRF_VARNAME_P;
#else
            inline constexpr std::string_view varname_p = "P";
#endif

#ifdef NCPA_WRF_VARNAME_PB
            inline constexpr std::string_view varname_pb = NCPA_WRF_VARNAME_PB;
#else
            inline constexpr std::string_view varname_pb = "PB";
#endif

#ifdef NCPA_WRF_VARNAME_T
            inline constexpr std::string_view varname_t = NCPA_WRF_VARNAME_T;
#else
            inline constexpr std::string_view varname_t = "T";
#endif

#ifdef NCPA_WRF_VARNAME_U
            inline constexpr std::string_view varname_u = NCPA_WRF_VARNAME_U;
#else
            inline constexpr std::string_view varname_u = "U";
#endif

#ifdef NCPA_WRF_VARNAME_V
            inline constexpr std::string_view varname_v = NCPA_WRF_VARNAME_V;
#else
            inline constexpr std::string_view varname_v = "V";
#endif

#ifdef NCPA_WRF_VARNAME_XLAT
            inline constexpr std::string_view varname_xlat = NCPA_WRF_VARNAME_XLAT;
#else
            inline constexpr std::string_view varname_xlat = "XLAT";
#endif

#ifdef NCPA_WRF_VARNAME_XLONG
            inline constexpr std::string_view varname_xlong = NCPA_WRF_VARNAME_XLONG;
#else
            inline constexpr std::string_view varname_xlong = "XLONG";
#endif
        }  // namespace WRF
    }  // namespace atmos
}  // namespace NCPA

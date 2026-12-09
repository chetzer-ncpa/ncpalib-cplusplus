/**
 * @file NCPA/geographic.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Geographic coordinate representation and spherical/geodetic calculation utilities.
 *
 * Provides the @ref NCPA::geographic::Location class template and free functions
 * for computing great-circle paths, Haversine surface ranges, forward and back
 * azimuths, great-circle intersections, WGS-84 geocentric Earth radius, degree/km
 * conversions, angle normalization, DMS formatting, and equirectangular
 * lat/lon-to-Cartesian projections.
 *
 * @code{.cpp}
 * #include "NCPA/geographic.hpp"
 * #include <vector>
 *
 * NCPA::geographic::Location<double> oxford( 34.3665, -89.5192, 154.0 );
 * double dist_km = NCPA::geographic::range( oxford.lat(), oxford.lon(),
 *                                           35.1495, -90.0490 );
 * double az_deg  = NCPA::geographic::azimuth( oxford.lat(), oxford.lon(),
 *                                             35.1495, -90.0490 );
 *
 * std::vector<double> path_lat, path_lon;
 * NCPA::geographic::great_circle( oxford.lat(), oxford.lon(), az_deg,
 *                                 dist_km, 10, path_lat, path_lon );
 * @endcode
 */
#pragma once

#include "NCPA/constants.hpp"
#include "NCPA/math.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace NCPA {
    /**
     * @namespace NCPA::geographic
     * @brief Geographic coordinate types and spherical/geodetic calculation functions.
     */
    namespace geographic {

        // forward declarations
        template<typename T = double>
        class Location;
        template<typename T>
        T az2math( T deg_in );
        double azimuth( double lat1_deg, double lon1_deg, double lat2_deg,
                        double lon2_deg );
        double backazimuth( double lat1_deg, double lon1_deg, double lat2_deg,
                            double lon2_deg );
        double deg2km( double angular );
        std::string dms_str( double coord );
        constexpr double earthradius();
        double earthradius( double lat );
        void great_circle( double startlat, double startlon, double azimuth,
                           double range_km, int length, double *pathlat,
                           double *pathlon );
        void great_circle( double startlat, double startlon, double azimuth,
                           double range_km, int length,
                           std::vector<double>& pathlat,
                           std::vector<double>& pathlon );
        void intersection( double lat1_deg, double lon1_deg,
                           double bearing1_deg, double lat2_deg,
                           double lon2_deg, double bearing2_deg,
                           double& lat3_deg, double& lon3_deg );
        double km2deg( double angular );
        void latlon2xy( size_t npts, const double *lat, const double *lon,
                        double *x, double *y, double reflat );
        void latlon2xy( const std::vector<double>& lat,
                        const std::vector<double>& lon, std::vector<double>& x,
                        std::vector<double>& y, double reflat );
        template<typename T>
        T math2az( T deg_in );
        template<typename T>
        T normalize_azimuth( T in, bool radians = false );
        double normalizeLon( double lon );
        /*
         * Computes the range along the surface of the earth using the
         * Haversine formula
         */
        double range( double lat1_deg, double lon1_deg, double lat2_deg,
                      double lon2_deg );
        Location<double> xy2latlon( double x, double y, double lat0,
                                    double lon0 );
        void xy2latlon( double x, double y, double lat0, double lon0,
                        double& newlat, double& newlon );

        /**
         * @class Location
         * @brief Represents a geographic location with latitude, longitude, and elevation.
         * @tparam T Numeric type used to store coordinates (defaults to @c double).
         */
        template<typename T>
        class Location {
            protected:
                T _lat, _lon, _elev;

            public:
                /**
                 * @brief Default constructor initializing to sentinel values (-999.0, -999.0, 0.0).
                 */
                Location() : Location( -999.0, -999.0, 0.0 ) {}

                /**
                 * @brief Constructs a Location from latitude, longitude, and optional elevation.
                 * @param lat Latitude in degrees.
                 * @param lon Longitude in degrees.
                 * @param elev Elevation (defaults to 0).
                 */
                Location( T lat, T lon, T elev = 0 ) {
                    _lat  = lat;
                    _lon  = lon;
                    _elev = elev;
                }

                /**
                 * @brief Equality comparison operator.
                 * @param other Location to compare against.
                 * @return @c true if latitude, longitude, and elevation are all equal.
                 */
                bool operator==( const Location& other ) const {
                    return std::tie( _lat, _lon, _elev )
                        == std::tie( other._lat, other._lon, other._elev );
                }

                /**
                 * @brief Inequality comparison operator.
                 * @param other Location to compare against.
                 * @return @c true if any coordinate differs from @p other.
                 */
                bool operator!=( const Location& other ) const {
                    return !( ( *this ) == other );
                }

                /**
                 * @brief Lexicographical less-than comparison operator on (lat, lon, elev).
                 * @param other Location to compare against.
                 * @return @c true if this location is lexicographically less than @p other.
                 */
                bool operator<( const Location& other ) const {
                    return std::tie( _lat, _lon, _elev )
                         < std::tie( other._lat, other._lon, other._elev );
                }

                /**
                 * @brief Lexicographical greater-than comparison operator on (lat, lon, elev).
                 * @param other Location to compare against.
                 * @return @c true if this location is lexicographically greater than @p other.
                 */
                bool operator>( const Location& other ) const {
                    return other < *this;
                }

                /**
                 * @brief Returns a mutable reference to the latitude.
                 * @return Mutable reference to latitude in degrees.
                 */
                T& lat() { return _lat; }

                /**
                 * @brief Returns a const reference to the latitude.
                 * @return Const reference to latitude in degrees.
                 */
                const T& lat() const { return _lat; }

                /**
                 * @brief Returns a mutable reference to the longitude.
                 * @return Mutable reference to longitude in degrees.
                 */
                T& lon() { return _lon; }

                /**
                 * @brief Returns a const reference to the longitude.
                 * @return Const reference to longitude in degrees.
                 */
                const T& lon() const { return _lon; }

                /**
                 * @brief Returns a mutable reference to the elevation.
                 * @return Mutable reference to elevation.
                 */
                T& elev() { return _elev; }

                /**
                 * @brief Returns a const reference to the elevation.
                 * @return Const reference to elevation.
                 */
                const T& elev() const { return _elev; }

                /**
                 * @brief Sets the latitude after validating it lies within [-90, 90].
                 * @param newlat New latitude value in degrees.
                 * @throws std::invalid_argument if @c |newlat| > 90.0.
                 */
                void setLat( T newlat ) {
                    if (std::fabs( newlat ) > 90.0) {
                        throw std::invalid_argument(
                            "Latitude must be in the range [-90,90]!" );
                    }
                    _lat = newlat;
                }

                /**
                 * @brief Sets the longitude after validating it lies within [-180, 180].
                 * @param newlon New longitude value in degrees.
                 * @throws std::invalid_argument if @c |newlon| > 180.0.
                 */
                void setLon( T newlon ) {
                    if (std::fabs( newlon ) > 180.0) {
                        throw std::invalid_argument(
                            "Longitude must be in the range [-180,180]!" );
                    }
                    _lon = newlon;
                }

                /**
                 * @brief Sets the elevation.
                 * @param newelev New elevation value.
                 */
                void setElev( T newelev ) { _elev = newelev; }
        };

        /**
         * @brief Computes the initial forward azimuth (bearing) between two geographic points.
         * @param lat1_deg Starting latitude in degrees.
         * @param lon1_deg Starting longitude in degrees.
         * @param lat2_deg Destination latitude in degrees.
         * @param lon2_deg Destination longitude in degrees.
         * @return Forward azimuth in degrees clockwise from north, normalized to [0, 360).
         */
        inline double azimuth( double lat1_deg, double lon1_deg,
                               double lat2_deg, double lon2_deg ) {
            double dlon = NCPA::math::deg2rad( lon2_deg - lon1_deg );
            double lat1 = NCPA::math::deg2rad( lat1_deg );
            double lat2 = NCPA::math::deg2rad( lat2_deg );
            double y    = std::sin( dlon ) * std::cos( lat2 );
            double x = std::cos( lat1 ) * std::sin( lat2 )
                     - std::sin( lat1 ) * std::cos( lat2 ) * std::cos( dlon );
            double bearing = NCPA::math::rad2deg( std::atan2( y, x ) );
            return normalize_azimuth( bearing );
        }

        /**
         * @brief Computes the back-azimuth from point 2 back toward point 1.
         * @param lat1_deg First point latitude in degrees.
         * @param lon1_deg First point longitude in degrees.
         * @param lat2_deg Second point latitude in degrees.
         * @param lon2_deg Second point longitude in degrees.
         * @return Back-azimuth in degrees clockwise from north, normalized to [0, 360).
         */
        inline double backazimuth( double lat1_deg, double lon1_deg,
                                   double lat2_deg, double lon2_deg ) {
            return azimuth( lat2_deg, lon2_deg, lat1_deg, lon1_deg );
        }

        /**
         * @brief Converts an angular distance along a great circle from degrees to kilometers.
         * @param angular Angular distance in degrees.
         * @return Equivalent arc length in kilometers using the mean Earth radius.
         */
        inline double deg2km( double angular ) {
            return 2.0 * NCPA::constants::pi_v<double> * earthradius() / 360.0 * angular;
        }

        /**
         * @brief Formats a decimal degree coordinate as a degrees-minutes-seconds string.
         * @param coord Coordinate value in decimal degrees.
         * @return Formatted string of the form @c "[-]DdMM'SS.SSS\"".
         */
        inline std::string dms_str( double coord ) {
            const bool neg         = ( coord < 0.0 );
            const double abs_coord = std::fabs( coord );
            long long total_ms     = std::llround( abs_coord * 3600000.0 );
            const long long degs   = total_ms / 3600000;
            total_ms              %= 3600000;
            const long long mins   = total_ms / 60000;
            total_ms              %= 60000;
            const double secs      = static_cast<double>( total_ms ) / 1000.0;

            char buffer[ 64 ];
            std::snprintf(
                buffer, sizeof( buffer ), "%s%lldd%02lld'%06.3f\"",
                ( neg && ( degs > 0 || mins > 0 || total_ms > 0 ) ) ? "-" : "",
                degs, mins, secs );
            return std::string( buffer );
        }

        /**
         * @brief Returns the mean Earth radius in kilometers.
         * @return Mean volumetric Earth radius (6371.009 km).
         */
        inline constexpr double earthradius() {
            return 6371.009;
        }

        /**
         * @brief Computes the WGS-84 geocentric Earth radius at a given latitude.
         * @param lat Geodetic latitude in degrees.
         * @return Geocentric Earth radius at @p lat in kilometers.
         */
        inline double earthradius( double lat ) {
            constexpr double a = 6378.137;
            constexpr double b = 6356.7523;
            const double lat_r = NCPA::math::deg2rad( lat );
            const double c     = std::cos( lat_r );
            const double s     = std::sin( lat_r );
            const double ac    = a * c;
            const double bs    = b * s;
            const double num   = ( a * ac ) * ( a * ac )
                               + ( b * bs ) * ( b * bs );
            const double den   = ac * ac + bs * bs;
            return std::sqrt( num / den );
        }

        /**
         * @brief Generates evenly spaced latitude/longitude points along a great-circle path.
         * @param startlat Starting latitude in degrees.
         * @param startlon Starting longitude in degrees.
         * @param azimuth Initial bearing in degrees clockwise from north.
         * @param range_km Total surface distance along the path in kilometers.
         * @param length Number of points to generate along the path.
         * @param pathlat Pre-allocated output array of size @p length for latitudes in degrees.
         * @param pathlon Pre-allocated output array of size @p length for longitudes in degrees.
         */
        inline void great_circle( double startlat, double startlon,
                                  double azimuth, double range_km, int length,
                                  double *pathlat, double *pathlon ) {
            if (length <= 0) {
                return;
            }
            const double lat1     = NCPA::math::deg2rad( startlat );
            const double lon1     = NCPA::math::deg2rad( startlon );
            const double brng     = NCPA::math::deg2rad( azimuth );
            const double sin_lat1 = std::sin( lat1 );
            const double cos_lat1 = std::cos( lat1 );
            const double sin_brng = std::sin( brng );
            const double cos_brng = std::cos( brng );
            const double Re       = earthradius();

            pathlat[ 0 ] = startlat;
            pathlon[ 0 ] = startlon;
            for (int i = 1; i < length; ++i) {
                const double d
                    = ( range_km / static_cast<double>( length - 1 ) )
                    * static_cast<double>( i ) / Re;
                const double sin_d = std::sin( d );
                const double cos_d = std::cos( d );
                const double lat_i = std::asin( std::clamp(
                    sin_lat1 * cos_d + cos_lat1 * sin_d * cos_brng, -1.0,
                    1.0 ) );
                pathlat[ i ]       = NCPA::math::rad2deg( lat_i );
                pathlon[ i ]       = normalizeLon( NCPA::math::rad2deg(
                    lon1
                    + std::atan2( sin_brng * sin_d * cos_lat1,
                                  cos_d - sin_lat1 * std::sin( lat_i ) ) ) );
            }
        }

        /**
         * @brief Generates evenly spaced latitude/longitude points along a great-circle path into vectors.
         * @param startlat Starting latitude in degrees.
         * @param startlon Starting longitude in degrees.
         * @param azimuth Initial bearing in degrees clockwise from north.
         * @param range_km Total surface distance along the path in kilometers.
         * @param length Number of points to generate along the path. If <= 0, output vectors are cleared.
         * @param pathlat Output vector resized to @p length containing latitudes in degrees.
         * @param pathlon Output vector resized to @p length containing longitudes in degrees.
         */
        inline void great_circle( double startlat, double startlon,
                                  double azimuth, double range_km, int length,
                                  std::vector<double>& pathlat,
                                  std::vector<double>& pathlon ) {
            if (length <= 0) {
                pathlat.clear();
                pathlon.clear();
                return;
            }
            pathlat.resize( static_cast<size_t>( length ) );
            pathlon.resize( static_cast<size_t>( length ) );
            great_circle( startlat, startlon, azimuth, range_km, length,
                          pathlat.data(), pathlon.data() );
        }

        /**
         * @brief Computes the intersection point of two great-circle paths defined by start points and bearings.
         * @param lat1_deg Latitude of the first starting point in degrees.
         * @param lon1_deg Longitude of the first starting point in degrees.
         * @param bearing1_deg Bearing from the first point in degrees clockwise from north.
         * @param lat2_deg Latitude of the second starting point in degrees.
         * @param lon2_deg Longitude of the second starting point in degrees.
         * @param bearing2_deg Bearing from the second point in degrees clockwise from north.
         * @param lat3_deg Output latitude of the intersection point in degrees.
         * @param lon3_deg Output longitude of the intersection point in degrees.
         */
        inline void intersection( double lat1_deg, double lon1_deg,
                                  double bearing1_deg, double lat2_deg,
                                  double lon2_deg, double bearing2_deg,
                                  double& lat3_deg, double& lon3_deg ) {
            const double lat1   = NCPA::math::deg2rad( lat1_deg );
            const double lat2   = NCPA::math::deg2rad( lat2_deg );
            const double lon1   = NCPA::math::deg2rad( lon1_deg );
            const double lon2   = NCPA::math::deg2rad( lon2_deg );
            const double theta1 = NCPA::math::deg2rad( bearing1_deg );
            const double theta2 = NCPA::math::deg2rad( bearing2_deg );
            const double dlat   = lat2 - lat1;
            const double dlon   = lon2 - lon1;

            const double half_dlat = std::sin( dlat / 2.0 );
            const double half_dlon = std::sin( dlon / 2.0 );
            const double h = std::clamp( half_dlat * half_dlat
                                             + std::cos( lat1 )
                                                   * std::cos( lat2 )
                                                   * half_dlon * half_dlon,
                                         0.0, 1.0 );
            const double d12     = 2.0 * std::asin( std::sqrt( h ) );
            const double sin_d12 = std::sin( d12 );
            const double cos_d12 = std::cos( d12 );

            const double phi1 = std::acos( std::clamp(
                ( std::sin( lat2 ) - std::sin( lat1 ) * cos_d12 )
                    / ( sin_d12 * std::cos( lat1 ) ),
                -1.0, 1.0 ) );
            const double phi2 = std::acos( std::clamp(
                ( std::sin( lat1 ) - std::sin( lat2 ) * cos_d12 )
                    / ( sin_d12 * std::cos( lat2 ) ),
                -1.0, 1.0 ) );

            constexpr double pi     = NCPA::constants::pi_v<double>;
            constexpr double two_pi = 2.0 * pi;
            auto wrap_pm_pi         = []( double angle ) {
                double r = std::fmod( angle + pi, two_pi );
                if (r < 0.0) {
                    r += two_pi;
                }
                return r - pi;
            };

            double theta12, theta21;
            if (std::sin( lon2 - lon1 ) > 0.0) {
                theta12 = phi1;
                theta21 = two_pi - phi2;
            } else {
                theta12 = two_pi - phi1;
                theta21 = phi2;
            }

            const double alpha1 = wrap_pm_pi( theta1 - theta12 );
            const double alpha2 = wrap_pm_pi( theta21 - theta2 );
            const double alpha3 = std::acos( std::clamp(
                -std::cos( alpha1 ) * std::cos( alpha2 )
                    + std::sin( alpha1 ) * std::sin( alpha2 ) * cos_d12,
                -1.0, 1.0 ) );
            const double d13 = std::atan2(
                sin_d12 * std::sin( alpha1 ) * std::sin( alpha2 ),
                std::cos( alpha2 ) + std::cos( alpha1 ) * std::cos( alpha3 ) );
            const double lat3 = std::asin( std::clamp(
                std::sin( lat1 ) * std::cos( d13 )
                    + std::cos( lat1 ) * std::sin( d13 ) * std::cos( theta1 ),
                -1.0, 1.0 ) );
            lat3_deg          = NCPA::math::rad2deg( lat3 );
            const double dlon13 = std::atan2(
                std::sin( theta1 ) * std::sin( d13 ) * std::cos( lat1 ),
                std::cos( d13 ) - std::sin( lat1 ) * std::sin( lat3 ) );
            lon3_deg = NCPA::math::rad2deg( wrap_pm_pi( lon1 + dlon13 ) );
        }

        /**
         * @brief Converts a surface distance along a great circle from kilometers to degrees.
         * @param linear Linear arc distance in kilometers.
         * @return Equivalent angular distance in degrees using the mean Earth radius.
         */
        inline double km2deg( double linear ) {
            return linear * 360.0
                 / ( 2.0 * NCPA::constants::pi_v<double> * earthradius() );
        }

        /**
         * @brief Projects latitude/longitude arrays to Cartesian (x, y) coordinates using an equirectangular projection.
         *
         * If @p reflat is less than -90.0, the reference latitude is chosen automatically
         * as the midpoint of the input latitude range.
         *
         * @param npts Number of coordinate points.
         * @param lat Input array of latitudes in degrees.
         * @param lon Input array of longitudes in degrees.
         * @param x Pre-allocated output array of projected x coordinates in kilometers.
         * @param y Pre-allocated output array of projected y coordinates in kilometers.
         * @param reflat Reference latitude in degrees (pass < -90.0 to auto-center).
         */
        inline void latlon2xy( size_t npts, const double *lat,
                               const double *lon, double *x, double *y,
                               double reflat ) {
            if (npts == 0) {
                return;
            }
            if (reflat < -90.0) {
                reflat = 0.5
                       * ( NCPA::math::max( lat, npts )
                           + NCPA::math::min( lat, npts ) );
            }
            const double Re         = earthradius( reflat );
            const double cos_reflat = std::cos( NCPA::math::deg2rad( reflat ) );
            for (size_t i = 0; i < npts; ++i) {
                x[ i ] = Re * NCPA::math::deg2rad( lon[ i ] ) * cos_reflat;
                y[ i ] = Re * NCPA::math::deg2rad( lat[ i ] );
            }
        }

        /**
         * @brief Projects latitude/longitude vectors to Cartesian (x, y) vectors using an equirectangular projection.
         * @param lat Input vector of latitudes in degrees.
         * @param lon Input vector of longitudes in degrees.
         * @param x Output vector of projected x coordinates in kilometers.
         * @param y Output vector of projected y coordinates in kilometers.
         * @param reflat Reference latitude in degrees (pass < -90.0 to auto-center).
         * @throws std::runtime_error if @p lat and @p lon have different sizes.
         */
        inline void latlon2xy( const std::vector<double>& lat,
                               const std::vector<double>& lon,
                               std::vector<double>& x, std::vector<double>& y,
                               double reflat ) {
            if (lat.size() != lon.size()) {
                throw std::runtime_error(
                    "Mismatched input lat/lon vector lengths!" );
            }
            x.assign( lat.size(), 0.0 );
            y.assign( lat.size(), 0.0 );
            latlon2xy( lat.size(), lat.data(), lon.data(), x.data(), y.data(),
                       reflat );
        }

        /**
         * @brief Converts from geographic azimuth to mathematical angle.
         * @tparam T Numeric angle type.
         * @param deg_in Input azimuth in degrees clockwise from north.
         * @return Equivalent angle in degrees counterclockwise from the positive x-axis in [0, 360).
         */
        template<typename T>
        T az2math( T deg_in ) {
            if (!std::isfinite( static_cast<double>( deg_in ) )) {
                return deg_in;
            }
            T deg_out = std::fmod( T { 90 } - deg_in, T { 360 } );
            if (deg_out < T { 0 }) {
                deg_out += T { 360 };
            }
            return deg_out;
        }

        /**
         * @brief Converts from mathematical angle to geographic azimuth.
         * @tparam T Numeric angle type.
         * @param deg_in Input angle in degrees counterclockwise from the positive x-axis.
         * @return Equivalent azimuth in degrees clockwise from north in [0, 360).
         */
        template<typename T>
        T math2az( T deg_in ) {
            if (!std::isfinite( static_cast<double>( deg_in ) )) {
                return deg_in;
            }
            T deg_out = std::fmod( T { 90 } - deg_in, T { 360 } );
            if (deg_out < T { 0 }) {
                deg_out += T { 360 };
            }
            return deg_out;
        }

        /**
         * @brief Normalizes an azimuth into the range [0, 360) degrees or [0, 2*pi) radians.
         * @tparam T Numeric angle type.
         * @param in The azimuth value to normalize.
         * @param radians @c true if @p in is in radians, @c false for degrees.
         * @return The normalized azimuth.
         */
        template<typename T>
        T normalize_azimuth( T in, bool radians ) {
            const double val = static_cast<double>( in );
            if (!std::isfinite( val )) {
                return in;
            }
            const double interval
                = radians ? 2.0 * NCPA::constants::pi_v<double> : 360.0;
            double out = std::fmod( val, interval );
            if (out < 0.0) {
                out += interval;
            }
            return static_cast<T>( out );
        }

        /**
         * @brief Normalizes a longitude in degrees into the interval (-180, 180].
         * @param lon Input longitude in degrees.
         * @return Normalized longitude in (-180, 180], or @p lon unchanged if non-finite.
         */
        inline double normalizeLon( double lon ) {
            if (!std::isfinite( lon )) {
                return lon;
            }
            lon = std::fmod( lon + 180.0, 360.0 );
            if (lon <= 0.0) {
                lon += 360.0;
            }
            return lon - 180.0;
        }

        /**
         * @brief Computes the surface range between two geographic points using the Haversine formula.
         *
         * Uses the geocentric Earth radius evaluated at the midpoint latitude.
         *
         * @param lat1_deg Latitude of the first point in degrees.
         * @param lon1_deg Longitude of the first point in degrees.
         * @param lat2_deg Latitude of the second point in degrees.
         * @param lon2_deg Longitude of the second point in degrees.
         * @return Surface distance between the two points in kilometers.
         */
        inline double range( double lat1_deg, double lon1_deg, double lat2_deg,
                             double lon2_deg ) {
            const double dLat = NCPA::math::deg2rad( lat2_deg - lat1_deg );
            const double dLon = NCPA::math::deg2rad( lon2_deg - lon1_deg );
            const double lat1 = NCPA::math::deg2rad( lat1_deg );
            const double lat2 = NCPA::math::deg2rad( lat2_deg );

            const double half_dlat = std::sin( dLat / 2.0 );
            const double half_dlon = std::sin( dLon / 2.0 );
            const double a = std::clamp(
                half_dlat * half_dlat
                    + half_dlon * half_dlon * std::cos( lat1 )
                          * std::cos( lat2 ),
                0.0, 1.0 );
            const double c
                = 2.0 * std::atan2( std::sqrt( a ), std::sqrt( 1.0 - a ) );
            return c * earthradius( 0.5 * lat1_deg + 0.5 * lat2_deg );
        }

        /**
         * @brief Converts local Cartesian offsets (east @p x, north @p y) from an origin into latitude and longitude.
         *
         * Advances north by @p y km along a great circle from (@p lat0, @p lon0),
         * then east by @p x km along a great circle to compute the destination.
         *
         * @param x Eastward offset in kilometers (negative for west).
         * @param y Northward offset in kilometers (negative for south).
         * @param lat0 Reference origin latitude in degrees.
         * @param lon0 Reference origin longitude in degrees.
         * @param newlat Output destination latitude in degrees.
         * @param newlon Output destination longitude in degrees.
         */
        inline void xy2latlon( double x, double y, double lat0, double lon0,
                               double& newlat, double& newlon ) {
            // Simple: go north by y km, then east by x km
            double templat[ 2 ], templon[ 2 ];
            double northaz = 0;
            double eastaz  = 90;
            if (y < 0) {
                northaz = 180;
                y       = -y;
            }
            if (x < 0) {
                eastaz = 270;
                x      = -x;
            }

            great_circle( lat0, lon0, northaz, y, 2, templat, templon );
            double templat2 = templat[ 1 ];
            double templon2 = templon[ 1 ];
            great_circle( templat2, templon2, eastaz, x, 2, templat, templon );
            newlat = templat[ 1 ];
            newlon = templon[ 1 ];
        }

        /**
         * @brief Converts local Cartesian offsets (east @p x, north @p y) from an origin into a @ref Location.
         * @param x Eastward offset in kilometers (negative for west).
         * @param y Northward offset in kilometers (negative for south).
         * @param lat0 Reference origin latitude in degrees.
         * @param lon0 Reference origin longitude in degrees.
         * @return Destination @ref Location with computed latitude and longitude (elevation 0).
         */
        inline Location<double> xy2latlon( double x, double y, double lat0,
                                           double lon0 ) {
            Location<double> loc;
            xy2latlon( x, y, lat0, lon0, loc.lat(), loc.lon() );
            return loc;
        }
    }  // namespace geographic
}  // namespace NCPA

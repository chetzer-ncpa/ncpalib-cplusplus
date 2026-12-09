/**
 * @file NCPA/atmosphere/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Forward declarations, enumerations, constants, and type aliases for
 *        the `NCPA::atmos` library.
 *
 * Defines the unified dimension-agnostic atmosphere, property, and
 * `Configurable`-based reader types (`Atmosphere`, `AtmosphericProperty`,
 * `AtmosphereReader`, etc.), along with physical constants, default
 * interpolator selection helpers, and deprecated legacy 1D/2D/3D declarations
 * retained for backwards compatibility.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere/declarations.hpp"
 *
 * using namespace NCPA::atmos;
 *
 * double gamma = constants::GAMMA();
 * double R     = constants::R();
 * auto itype   = default_interpolator_type( 1 );
 * axis_units_t z( { 0.0, 1.0, 2.0 }, "km" );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/readers/declarations.hpp"
#include "NCPA/extern.hpp"
#include "NCPA/interpolation.hpp"
#include "NCPA/units.hpp"

#include <cstddef>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#ifndef NCPA_ATMOSPHERE_DEFAULT_1D_INTERPOLATOR
#  define NCPA_ATMOSPHERE_DEFAULT_1D_INTERPOLATOR NCPA_INTERPOLATION_DEFAULT_1D
#endif

#ifndef NCPA_ATMOSPHERE_DEFAULT_2D_INTERPOLATOR
#  define NCPA_ATMOSPHERE_DEFAULT_2D_INTERPOLATOR NCPA_INTERPOLATION_DEFAULT_2D
#endif

#if !defined( NCPA_ATMOSPHERE_DEFAULT_3D_INTERPOLATOR ) \
    && defined( NCPA_INTERPOLATION_DEFAULT_3D )
#  define NCPA_ATMOSPHERE_DEFAULT_3D_INTERPOLATOR NCPA_INTERPOLATION_DEFAULT_3D
#endif

#ifndef NCPA_ATMOSPHERE_DEFAULT_DISTANCE_UNITS
#  define NCPA_ATMOSPHERE_DEFAULT_DISTANCE_UNITS NCPA::units::KILOMETERS
#endif

namespace NCPA {
    namespace atmos {

        /**
         * @brief Physical constants used in atmospheric acoustic calculations.
         */
        class constants {
            public:
                /**
                 * @brief Returns the ratio of specific heats for dry air
                 *        (\f$\gamma = 1.4\f$).
                 * @return Dimensionless specific heat ratio.
                 */
                constexpr static double GAMMA() { return 1.4; }

                /**
                 * @brief Returns the specific gas constant for dry air
                 *        (\f$R = 287.0\;\mathrm{J/(kg\cdot K)}\f$).
                 * @return Specific gas constant in \f$\mathrm{J/(kg\cdot K)}\f$.
                 */
                constexpr static double R() { return 287.0; }
        };

        // ---------------------------------------------------------------------
        // Modern unified API type aliases and enums
        // ---------------------------------------------------------------------
        /// @brief Non-owning pointer to an immutable `NCPA::units::Unit`.
        using units_ptr_t    = NCPA::units::units_ptr_t;
        /// @brief Scalar `double` value paired with physical units.
        using scalar_units_t = NCPA::units::WithUnits<double>;
        /// @brief 1-D coordinate axis (`std::vector<double>`) paired with units.
        using axis_units_t   = NCPA::units::WithUnits<std::vector<double>>;
        /**
         * @brief N-dimensional gridded values (`SmartArray<N, double>`) paired
         *        with physical units.
         * @tparam N Number of grid dimensions (1, 2, or 3).
         */
        template<size_t N>
        using grid_units_t
            = NCPA::units::WithUnits<NCPA::arrays::SmartArray<N, double>>;

        /**
         * @brief Returns the default `NCPA::interpolation::interpolator_type_t`
         *        for a given dimensionality (1, 2, or 3), respecting the
         *        compile-time `NCPA_ENABLE_GSL` / `NCPA_ENABLE_LANL` flags.
         * @param dim Dimensionality of the interpolator (1, 2, or 3).
         * @return Default interpolator type enum value for @p dim.
         * @throws std::logic_error If `dim == 3` and LANL interpolation is
         *         disabled at compile time.
         * @throws std::invalid_argument If @p dim is not 1, 2, or 3.
         */
        inline NCPA::interpolation::interpolator_type_t
        default_interpolator_type( size_t dim ) {
            using NCPA::interpolation::interpolator_type_t;
            switch (dim) {
                case 1:
#if NCPA_ENABLE_GSL_STEFFEN
                    return interpolator_type_t::GSL_STEFFEN;
#elif NCPA_ENABLE_GSL
                    return interpolator_type_t::GSL_CUBIC;
#elif NCPA_ENABLE_LANL
                    return interpolator_type_t::LANL_CUBIC;
#else
                    return interpolator_type_t::NEAREST_NEIGHBOR;
#endif
                case 2:
#if NCPA_ENABLE_LANL
                    return interpolator_type_t::LANL_BICUBIC_2D;
#else
                    return interpolator_type_t::NEAREST_NEIGHBOR_2D;
#endif
                case 3:
#if NCPA_ENABLE_LANL
                    return interpolator_type_t::LANL_HYBRID_3D;
#else
                    throw std::logic_error(
                        "No 3-D interpolator available (LANL disabled)" );
#endif
                default:
                    throw std::invalid_argument(
                        "default_interpolator_type: dimensionality must be 1, "
                        "2, or 3" );
            }
        }

        /**
         * @brief Representation mode for multi-profile (2-D) atmosphere
         *        readers.
         */
        enum class reader_mode_t {
            GRID,                 ///< Resample all profiles onto a common 2-D grid.
            PIECEWISE_STRATIFIED, ///< Retain discrete 1-D profiles stepped across range.
            STRATIFIED            ///< Use a single horizontally uniform 1-D vertical profile.
        };

        /**
         * @brief Built-in atmosphere reader types supported by
         *        `AtmosphereReaderFactory`.
         */
        enum class reader_type_t {
            NCPAPROP_1D, ///< 1-D `ncpaprop` ASCII atmosphere profile reader.
            NCPAPROP_2D  ///< 2-D `ncpaprop` range-dependent summary file reader.
        };

        // Modern unified Public API forward declarations
        class AtmosphericPropertyBase;
        class ScalarProperty;
        template<size_t N>
        class GridProperty;
        class PiecewiseStratifiedProperty;
        class AtmosphericProperty;
        class Atmosphere;

        class abstract_atmosphere_reader;
        class AtmosphereReader;
        class NCPAPropReader1D;
        class NCPAPropReader2D;
        class WRFReader3D;
        class AtmosphereReaderFactory;

        /// @brief Owning smart pointer to a polymorphic `AtmosphericPropertyBase`.
        using property_ptr_t = std::unique_ptr<AtmosphericPropertyBase>;
        /// @brief Owning smart pointer to a polymorphic `abstract_atmosphere_reader`.
        using reader_ptr_t   = std::unique_ptr<abstract_atmosphere_reader>;

        // ---------------------------------------------------------------------
        // Legacy 1D/2D/3D API declarations (retained for backwards compatibility)
        // ---------------------------------------------------------------------
        enum class dimension_t { X, Y, Z, VERTICAL, RADIAL, AZIMUTHAL, POLAR };
        enum class atmospheric_property_1d_t { TUPLE };
        enum class atmospheric_property_2d_t {
            STRATIFIED,
            PIECEWISE_STRATIFIED,
            GRID
        };
        enum class atmospheric_property_3d_t { STRATIFIED, GRID };
        enum class atmosphere_1d_t { TUPLE };
        enum class atmosphere_2d_t { GRID, STRATIFIED, PIECEWISE_STRATIFIED };
        enum class atmosphere_3d_t { GRID, STRATIFIED };

        // Legacy Public API
        class AtmosphericProperty1D;
        class AtmosphericProperty2D;
        class AtmosphericProperty3D;
        class AtmosphericModel;
        class Atmosphere1D;
        class Atmosphere2D;
        class Atmosphere3D;
        class AtmosphereFactory;

#if defined( __clang__ ) || defined( __GNUC__ )
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
        typedef NCPA::units::ScalarWithUnits<double> scalar_u_t;
        typedef NCPA::units::VectorWithUnits<double> vector_u_t;
        typedef NCPA::units::Vector2DWithUnits<double> vector2d_u_t;
        typedef NCPA::units::Vector3DWithUnits<double> vector3d_u_t;
#if defined( __clang__ ) || defined( __GNUC__ )
#  pragma GCC diagnostic pop
#endif

        // Legacy atmospheres
        class abstract_atmosphere_1d;
        class tuple_atmosphere_1d;
        class abstract_atmosphere_2d;
        class stratified_atmosphere_2d;
        class piecewise_stratified_atmosphere_2d;
        class grid_atmosphere_2d;
        class abstract_atmosphere_3d;
        class grid_atmosphere_3d;
        class stratified_atmosphere_3d;

        // Legacy atmospheric properties
        class abstract_atmospheric_property;
        class abstract_atmospheric_property_1d;
        class tuple_atmospheric_property_1d;
        class abstract_atmospheric_property_2d;
        class grid_atmospheric_property_2d;
        class stratified_atmospheric_property_2d;
        class piecewise_stratified_atmospheric_property_2d;
        class abstract_atmospheric_property_3d;
        class grid_atmospheric_property_3d;
        class stratified_atmospheric_property_3d;

        typedef std::unique_ptr<abstract_atmospheric_property> _atm_prop_ptr_t;
        typedef std::unique_ptr<abstract_atmospheric_property_1d>
            _atm_prop_1d_ptr_t;
        typedef std::unique_ptr<abstract_atmospheric_property_2d>
            _atm_prop_2d_ptr_t;
        typedef std::unique_ptr<abstract_atmospheric_property_3d>
            _atm_prop_3d_ptr_t;

    }  // namespace atmos
}  // namespace NCPA

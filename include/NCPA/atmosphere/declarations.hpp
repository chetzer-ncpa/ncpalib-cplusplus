/**
 * @file declarations.hpp
 * @brief Forward declarations, enumerations, and type aliases for the
 *        `NCPA::atmos` library.
 *
 * Defines the unified dimension-agnostic atmosphere, property, and
 * `Configurable`-based reader types (`Atmosphere`, `AtmosphericProperty`,
 * `AtmosphereReader`, etc.) alongside deprecated legacy 1D/2D/3D declarations
 * retained for backwards compatibility.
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

        class constants {
            public:
                constexpr static double GAMMA() { return 1.4; }

                constexpr static double R() { return 287.0; }
        };

        // ---------------------------------------------------------------------
        // Modern unified API type aliases and enums
        // ---------------------------------------------------------------------
        using units_ptr_t    = NCPA::units::units_ptr_t;
        using scalar_units_t = NCPA::units::WithUnits<double>;
        using axis_units_t   = NCPA::units::WithUnits<std::vector<double>>;
        template<size_t N>
        using grid_units_t
            = NCPA::units::WithUnits<NCPA::arrays::SmartArray<N, double>>;

        /**
         * @brief Returns the default `NCPA::interpolation::interpolator_type_t`
         *        for a given dimensionality (1, 2, or 3), respecting the
         *        compile-time `NCPA_ENABLE_GSL` / `NCPA_ENABLE_LANL` flags.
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

        enum class reader_mode_t { GRID, PIECEWISE_STRATIFIED, STRATIFIED };
        enum class reader_type_t { NCPAPROP_1D, NCPAPROP_2D };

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
        class AtmosphereReaderFactory;

        using property_ptr_t = std::unique_ptr<AtmosphericPropertyBase>;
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

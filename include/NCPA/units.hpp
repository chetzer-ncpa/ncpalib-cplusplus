/**
 * @file NCPA/units.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 8, 2026
 * @version 2.0.0
 * @brief Umbrella header for the NCPA physical units and dimensional conversion module.
 *
 * Includes unit definitions, conversion registries, exception types, type traits,
 * and the `NCPA::units::WithUnits` wrapper template for associating physical
 * units with scalars and containers.
 *
 * @code{.cpp}
 * #include "NCPA/units.hpp"
 *
 * using namespace NCPA::units;
 *
 * WithUnits<double> altitude( 15.0, KILOMETERS );
 * altitude.convert_units( METERS ); // 15000.0 m
 *
 * double temp_k = Units::convert( 25.0, "C", "K" ); // 298.15 K
 * @endcode
 */

/**
 * @namespace NCPA::units
 * @brief Physical unit definitions, unit conversion registry, and unit-aware value wrappers.
 *
 * Provides `Unit` for defining base and derived physical units with callable
 * conversion functions (or multiplicative scale factors), `Units` for global
 * string-based unit lookup and conversion, and `WithUnits` for attaching
 * physical units to numeric scalars and iterable containers.
 */
#pragma once

#include "NCPA/units/unit.hpp"
#include "NCPA/units/scalar_with_units.hpp"
#include "NCPA/units/vector_with_units.hpp"
#include "NCPA/units/vector2d_with_units.hpp"
#include "NCPA/units/vector3d_with_units.hpp"
#include "NCPA/units/declarations.hpp"
#include "NCPA/units/exceptions.hpp"
#include "NCPA/units/WithUnits.hpp"
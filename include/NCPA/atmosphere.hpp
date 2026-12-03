/**
 * @file atmosphere.hpp
 * @brief Top-level umbrella header for the `NCPA::atmos` library.
 *
 * Includes the unified dimension-agnostic atmosphere API (`Atmosphere`,
 * `AtmosphericProperty`, `ScalarProperty`, `GridProperty`,
 * `PiecewiseStratifiedProperty`, `AtmosphereReader`, `NCPAPropReader1D`,
 * `NCPAPropReader2D`, `AtmosphereReaderFactory`, and `calculations.hpp`),
 * followed by the deprecated legacy 1D/2D/3D classes for backwards
 * compatibility.
 */
#pragma once

// Modern unified API
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/atmosphere/calculations.hpp"
#include "NCPA/atmosphere/AtmosphericPropertyBase.hpp"
#include "NCPA/atmosphere/ScalarProperty.hpp"
#include "NCPA/atmosphere/GridProperty.hpp"
#include "NCPA/atmosphere/AtmosphericProperty.hpp"
#include "NCPA/atmosphere/PiecewiseStratifiedProperty.hpp"
#include "NCPA/atmosphere/Atmosphere.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReaderBase.hpp"
#include "NCPA/atmosphere/readers/NCPAPropReader1D.hpp"
#include "NCPA/atmosphere/readers/NCPAPropReader2D.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReader.hpp"

// Legacy 1D/2D/3D API (deprecated; retained for backwards compatibility)
#if defined( __clang__ ) || defined( __GNUC__ )
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
#include "NCPA/atmosphere/AtmosphericModel.hpp"
#include "NCPA/atmosphere/abstract_atmosphere_1d.hpp"
#include "NCPA/atmosphere/tuple_atmosphere_1d.hpp"
#include "NCPA/atmosphere/abstract_atmosphere_2d.hpp"
#include "NCPA/atmosphere/abstract_atmosphere_3d.hpp"
#include "NCPA/atmosphere/grid_atmosphere_3d.hpp"
#include "NCPA/atmosphere/stratified_atmosphere_3d.hpp"
#include "NCPA/atmosphere/Atmosphere1D.hpp"
#include "NCPA/atmosphere/Atmosphere2D.hpp"
#include "NCPA/atmosphere/Atmosphere3D.hpp"
#include "NCPA/atmosphere/AtmosphericProperty1D.hpp"
#include "NCPA/atmosphere/AtmosphericProperty2D.hpp"
#include "NCPA/atmosphere/AtmosphericProperty3D.hpp"
#include "NCPA/atmosphere/readers.hpp"
#include "NCPA/atmosphere/builders.hpp"
#if defined( __clang__ ) || defined( __GNUC__ )
#  pragma GCC diagnostic pop
#endif

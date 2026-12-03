#pragma once

// Modern Configurable-based readers
#include "NCPA/atmosphere/readers/AtmosphereReaderBase.hpp"
#include "NCPA/atmosphere/readers/NCPAPropReader1D.hpp"
#include "NCPA/atmosphere/readers/NCPAPropReader2D.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReader.hpp"

// Legacy readers (deprecated; retained for backwards compatibility)
#if defined( __clang__ ) || defined( __GNUC__ )
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
#include "NCPA/atmosphere/readers/abstract_atmosphere_reader_1d.hpp"
#include "NCPA/atmosphere/readers/abstract_atmosphere_reader_2d.hpp"
#include "NCPA/atmosphere/readers/abstract_atmosphere_reader_3d.hpp"
#include "NCPA/atmosphere/readers/ncpaprop_atmosphere_reader_1d.hpp"
#include "NCPA/atmosphere/readers/ncpaprop_atmosphere_reader_2d.hpp"
#include "NCPA/atmosphere/readers/ncpaprop_atmosphere_reader_3d.hpp"
#include "NCPA/atmosphere/readers/ncpaprop_atmosphere_reader_stratified_2d.hpp"
#include "NCPA/atmosphere/readers/ncpaprop_atmosphere_reader_stratified_3d.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReader1D.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReader2D.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReader3D.hpp"
#if defined( __clang__ ) || defined( __GNUC__ )
#  pragma GCC diagnostic pop
#endif

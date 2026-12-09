/**
 * @file NCPA/arrays.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Umbrella header for the NCPA multidimensional array, view, and vector utility module.
 *
 * Includes fixed-rank (`SmartArray`, `SmartArrayView`) and dynamic-rank
 * (`SmartVector`, `SmartVectorView`) N-dimensional array containers, random-access
 * strided view iterators (`SmartViewIterator`), multi-index counter (`Odometer`),
 * array exception types, arithmetic vector operators, and helper functions.
 *
 * @code{.cpp}
 * #include "NCPA/arrays.hpp"
 *
 * using namespace NCPA::arrays;
 *
 * SmartArray<2, double> grid( 3, 4 );
 * grid.fill( 1.0 );
 * grid( 1, 2 ) = 5.0;
 * auto row = grid.slice( 0, 1 );
 *
 * SmartVector<double> tensor( 2, 3, 4 );
 * tensor.zero();
 * @endcode
 */

/**
 * @namespace NCPA::arrays
 * @brief Multidimensional array containers, non-owning strided views, and array/vector utilities.
 *
 * Provides compile-time-rank (`SmartArray`) and runtime-rank (`SmartVector`)
 * N-dimensional containers with shared backing storage, zero-copy slicing via
 * `SmartArrayView` and `SmartVectorView`, random-access strided iteration via
 * `SmartViewIterator`, multi-index traversal via `Odometer`, and utility
 * functions for C-style arrays and `std::vector`.
 */
#pragma once

#include "NCPA/arrays/declarations.hpp"
#include "NCPA/arrays/details.hpp"
#include "NCPA/arrays/exceptions.hpp"
#include "NCPA/arrays/functions.hpp"
#include "NCPA/arrays/ndvector.hpp"
#include "NCPA/arrays/Odometer.hpp"
#include "NCPA/arrays/operators.hpp"
#include "NCPA/arrays/SmartArray.hpp"
#include "NCPA/arrays/SmartVector.hpp"
#include "NCPA/arrays/SmartViewIterator.hpp"

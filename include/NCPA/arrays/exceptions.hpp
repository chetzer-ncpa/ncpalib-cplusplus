/**
 * @file NCPA/arrays/exceptions.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Exception types thrown by multidimensional array and view operations.
 *
 * Defines `DimensionOutOfRange`, `InvalidRank`, `IndexOutOfRange`,
 * `ShapesDoNotMatch`, and `ContainerTooSmall` in `NCPA::arrays`.
 *
 * @code{.cpp}
 * #include "NCPA/arrays.hpp"
 * #include <iostream>
 *
 * NCPA::arrays::SmartArray<2, double> mat( 2, 3 );
 * try {
 *     auto s = mat.slice( 5, 0 );
 *     (void)s;
 * } catch (const NCPA::arrays::DimensionOutOfRange& e) {
 *     std::cerr << e.what() << '\n';
 * }
 * @endcode
 */
#pragma once

#include "NCPA/arrays/declarations.hpp"
#include "NCPA/exceptions.hpp"

#include <stdexcept>

namespace NCPA {
    namespace arrays {
        /**
         * @brief Exception thrown when a specified dimension index exceeds an array's rank.
         *
         * Inherits from `std::out_of_range`.
         */
        NCPA_DEFINE_EXCEPTION( DimensionOutOfRange, std::out_of_range )
        /**
         * @brief Exception thrown when an operation receives an incompatible array rank or index count.
         *
         * Inherits from `std::invalid_argument`.
         */
        NCPA_DEFINE_EXCEPTION( InvalidRank, std::invalid_argument )
        /**
         * @brief Exception thrown when an element or slice index is out of bounds for a dimension.
         *
         * Inherits from `std::out_of_range`.
         */
        NCPA_DEFINE_EXCEPTION( IndexOutOfRange, std::out_of_range )
        /**
         * @brief Exception thrown when two array containers or views have incompatible shapes or sizes.
         *
         * Inherits from `std::invalid_argument`.
         */
        NCPA_DEFINE_EXCEPTION( ShapesDoNotMatch, std::invalid_argument )
        /**
         * @brief Exception thrown when an array attempts to absorb a range larger than its size.
         *
         * Inherits from `std::out_of_range`.
         */
        NCPA_DEFINE_EXCEPTION( ContainerTooSmall, std::out_of_range )
    }
}  // namespace NCPA

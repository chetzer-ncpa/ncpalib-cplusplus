/**
 * @file NCPA/arrays/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Forward declarations for the primary multidimensional array and view templates.
 *
 * Declares `SmartVector`, `SmartVectorView`, `SmartArray`, and `SmartArrayView`
 * in `NCPA::arrays` so dependent headers can reference them without circular
 * include dependencies.
 *
 * @code{.cpp}
 * #include "NCPA/arrays/declarations.hpp"
 *
 * void process( const NCPA::arrays::SmartVector<double>& vec );
 * void inspect( const NCPA::arrays::SmartArray<2, double>& mat );
 * @endcode
 */
#pragma once

#include <cstddef>
#include <vector>
#include "NCPA/exceptions.hpp"

namespace NCPA {
    namespace arrays {
        
        template<typename>
        class SmartVector;

        template<typename>
        class SmartVectorView;

        template<size_t, typename>
        class SmartArray;

        template<size_t, typename>
        class SmartArrayView;

         template<size_t N, typename T>
        class ndvector;

        template<typename T>
        class vector2d_t;

        template<typename T>
        class vector3d_t;

        // namespace details {
        //     struct _ndstorage;
            
        // }
    }
}
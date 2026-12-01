#pragma once

#include "NCPA/types.hpp"

namespace NCPA {
    namespace units {
        class Unit;
        class Units;
        template<typename>
        class WithUnits;

        template<typename T = double,
                std::enable_if_t<std::is_floating_point_v<T>, int> ENABLER
                 = 0>
        class ScalarWithUnits;

        template<typename T = double,
                std::enable_if_t<std::is_floating_point_v<T>, int> ENABLER
                 = 0>
        class VectorWithUnits;

        template<typename T = double,
                std::enable_if_t<std::is_floating_point_v<T>, int> ENABLER
                 = 0>
        class Vector2DWithUnits;

        template<typename T = double,
                std::enable_if_t<std::is_floating_point_v<T>, int> ENABLER
                 = 0>
        class Vector3DWithUnits;
    }  // namespace units
}  // namespace NCPA

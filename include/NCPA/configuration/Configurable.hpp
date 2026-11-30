#pragma once

#include "NCPA/configuration/Configuration.hpp"
#include "NCPA/configuration/declarations.hpp"

namespace NCPA {
    namespace config {
        template<typename Derived>
        class Configurable {
            public:
                Configuration& config() { return _config; }

                const Configuration& config() const { return _config; }

            private:
                Configuration _config;
        };
    }  // namespace config
}  // namespace NCPA

#pragma once

#include <stdexcept>
#include "NCPA/exceptions.hpp"

namespace NCPA {
    namespace config {
        NCPA_DEFINE_EXCEPTION( ComplexNumberParsingError, std::invalid_argument )
        NCPA_DEFINE_EXCEPTION( InvalidEnum, std::invalid_argument )
        NCPA_DEFINE_EXCEPTION( UnnamedParameter, std::invalid_argument )
        NCPA_DEFINE_EXCEPTION( UnitsNotSupported, std::invalid_argument )
        NCPA_DEFINE_EXCEPTION( UnitsParsingError, std::invalid_argument )
        NCPA_DEFINE_EXCEPTION( VectorElementUnitsMismatch, std::invalid_argument )
        NCPA_DEFINE_EXCEPTION( ArgumentNotDefined, std::out_of_range )
        NCPA_DEFINE_EXCEPTION( TooManyValues, std::invalid_argument )
        NCPA_DEFINE_EXCEPTION( TooFewValues, std::invalid_argument )
    }
}
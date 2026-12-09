/**
 * @file NCPA/configuration/exceptions.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Exception types thrown by the `NCPA::config` module.
 *
 * Defines domain-specific exception classes derived from standard library
 * exceptions (`std::invalid_argument` and `std::out_of_range`) using
 * `NCPA_DEFINE_EXCEPTION` for parameter naming, unit compatibility, enum
 * parsing, complex parsing, and argument lookup or arity errors.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 * #include <iostream>
 *
 * using namespace NCPA::config;
 *
 * try {
 *     ArgumentSet args;
 *     args.argument( "missing_flag" );
 * } catch (const ArgumentNotDefined& e) {
 *     std::cerr << e.what() << '\n';
 * }
 * @endcode
 */
#pragma once

#include <stdexcept>
#include "NCPA/exceptions.hpp"

namespace NCPA {
    namespace config {
        /** @brief Thrown when a string cannot be parsed as a complex number. */
        NCPA_DEFINE_EXCEPTION( ComplexNumberParsingError, std::invalid_argument )
        /** @brief Thrown when an enum value or string has no valid mapping. */
        NCPA_DEFINE_EXCEPTION( InvalidEnum, std::invalid_argument )
        /** @brief Thrown when a parameter or argument with an empty tag is added without an explicit name. */
        NCPA_DEFINE_EXCEPTION( UnnamedParameter, std::invalid_argument )
        /** @brief Thrown when physical units are attached to a parameter whose stored type does not support units. */
        NCPA_DEFINE_EXCEPTION( UnitsNotSupported, std::invalid_argument )
        /** @brief Thrown when a unit specification string cannot be parsed. */
        NCPA_DEFINE_EXCEPTION( UnitsParsingError, std::invalid_argument )
        /** @brief Thrown when elements of a unit-bearing vector have incompatible units. */
        NCPA_DEFINE_EXCEPTION( VectorElementUnitsMismatch, std::invalid_argument )
        /** @brief Thrown when looking up an argument name or alias that is not defined in an `ArgumentSet`. */
        NCPA_DEFINE_EXCEPTION( ArgumentNotDefined, std::out_of_range )
        /** @brief Thrown when an argument receives more value tokens than its arity permits. */
        NCPA_DEFINE_EXCEPTION( TooManyValues, std::invalid_argument )
        /** @brief Thrown when an argument receives fewer value tokens than its arity requires. */
        NCPA_DEFINE_EXCEPTION( TooFewValues, std::invalid_argument )
    }
}
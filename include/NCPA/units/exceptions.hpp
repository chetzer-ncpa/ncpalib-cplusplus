/**
 * @file NCPA/units/exceptions.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Exception types thrown by the physical units module.
 *
 * Defines `InvalidConversion` and `UnitsNotSet` for reporting incompatible unit
 * conversions and missing unit specifications.
 *
 * @code{.cpp}
 * #include "NCPA/units.hpp"
 * #include <iostream>
 *
 * try {
 *     double val = NCPA::units::METERS.convert_to( 10.0, NCPA::units::KELVIN );
 *     (void)val;
 * } catch (const NCPA::units::InvalidConversion& e) {
 *     std::cerr << e.what() << '\n';
 * }
 * @endcode
 */
#pragma once

#include "NCPA/units/declarations.hpp"
#include "NCPA/exceptions.hpp"
#include <stdexcept>

namespace NCPA {
    namespace units {
        /**
         * @brief Exception thrown when attempting to convert between incompatible units.
         *
         * Inherits from `std::out_of_range`.
         */
        NCPA_DEFINE_EXCEPTION( InvalidConversion, std::out_of_range )
        /**
         * @brief Exception thrown when an operation requires physical units that have not been set or are null.
         *
         * Inherits from `std::logic_error`.
         */
        NCPA_DEFINE_EXCEPTION( UnitsNotSet, std::logic_error )
        // class invalid_conversion : public std::out_of_range {
        //     public:
        //         invalid_conversion() :
        //             std::out_of_range( "Invalid conversion" ) {}

        //         invalid_conversion( const std::string& msg ) :
        //             std::out_of_range( msg ) {}

        //             invalid_conversion( const Unit *from, const Unit *to ) :
        //             std::out_of_range( "Invalid conversion from " + from->name()
        //                                + " to " + to->name() ) {

        //             }

        //         invalid_conversion( const Unit& from, const Unit& to ) :
        //             std::out_of_range( "Invalid conversion from " + from.name()
        //                                + " to " + to.name() ) {}

        //         invalid_conversion( const Unit *from, const Unit *to ) :
        //             invalid_conversion( *from, *to ) {}
        // };
    }
}
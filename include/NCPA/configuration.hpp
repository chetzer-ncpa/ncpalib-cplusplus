/**
 * @file NCPA/configuration.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Umbrella header for the NCPA configuration, validation, command-line
 *        parsing, and help formatting module.
 *
 * Includes all public headers of the `NCPA::config` module: forward
 * declarations, configuration exceptions, `Validation` and `ValidationResult`,
 * `Parameter` (with unit and enum support), predefined validator factories in
 * `NCPA::config::validators`, `Configuration`, `Argument` / `ArgumentSet`
 * (including organizational groups and operation modes), `HelpFormatter`,
 * CRTP `Configurable`, and `CommandLineParser`.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 * #include <iostream>
 *
 * using namespace NCPA::config;
 * using namespace NCPA::units;
 *
 * struct MySolver : public Configurable<MySolver> {
 *     MySolver() {
 *         add_parameter( Parameter( "altitude", 1.0, KILOMETERS )
 *                            .set_description( "Source altitude." )
 *                            .add_validation( validators::is_positive<double>() ) );
 *         add_parameter( Parameter( "iterations", 100 )
 *                            .set_description( "Maximum solver iterations." )
 *                            .add_validation( validators::greater_than( 0 ) ) );
 *     }
 * };
 *
 * int main( int argc, char **argv ) {
 *     MySolver solver;
 *     ArgumentSet args = solver.make_argument_set();
 *     args.add_alias( "altitude", "a" );
 *     args.add_help_flag();
 *
 *     CommandLineParser parser( argc, argv );
 *     ArgumentParseResult res = parser.parse_and_apply( args, solver );
 *     if (res.help_requested()) {
 *         std::cout << format_help_text( args );
 *         return 0;
 *     }
 *     if (!res.ok()) {
 *         std::cerr << res.summary( "\n" ) << '\n';
 *         return 1;
 *     }
 *     double alt_m = solver.get_parameter_as<double>( "altitude", METERS );
 *     return alt_m > 0.0 ? 0 : 1;
 * }
 * @endcode
 */

/**
 * @namespace NCPA::config
 * @brief Type-erased configuration parameters, validation, command-line
 *        argument parsing, and structured help formatting.
 *
 * Provides `Parameter` for storing typed values with optional physical units
 * and validation rules, `Configuration` for managing named parameter sets,
 * `Configurable<Derived>` as a CRTP mix-in for configurable classes,
 * `Argument` / `ArgumentSet` for external CLI option definitions (with
 * organizational groups and operation modes), `CommandLineParser` for token
 * parsing, and `HelpFormatter` for word-wrapped help generation.
 */
#pragma once

#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/exceptions.hpp"
#include "NCPA/configuration/Validation.hpp"
#include "NCPA/configuration/Parameter.hpp"
#include "NCPA/configuration/Validators.hpp"
#include "NCPA/configuration/Configuration.hpp"
#include "NCPA/configuration/Argument.hpp"
#include "NCPA/configuration/HelpFormatter.hpp"
#include "NCPA/configuration/Configurable.hpp"
#include "NCPA/configuration/ArgumentParser.hpp"

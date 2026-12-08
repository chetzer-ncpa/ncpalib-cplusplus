/**
 * @file NCPA/configuration/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Forward declarations and shared enumerations for `NCPA::config`.
 *
 * Declares core configuration, validation, argument-handling, and parsing
 * types along with `NCPA::config::value_count_t` (argument value arity) and
 * `NCPA::config::parse_result_t` (command-line parsing status codes).
 *
 * @code{.cpp}
 * #include "NCPA/configuration/declarations.hpp"
 *
 * using namespace NCPA::config;
 *
 * bool is_required_arity( value_count_t vc ) {
 *     return vc == value_count_t::ONE || vc == value_count_t::AT_LEAST_ONE;
 * }
 *
 * bool is_parse_ok( parse_result_t status ) {
 *     return status == parse_result_t::SUCCESS;
 * }
 * @endcode
 */
#pragma once

namespace NCPA {
    namespace config {
        struct ValidationResult;
        class Validation;

        template<typename E, typename = void>
        struct EnumMapping;

        class Parameter;
        class Configuration;
        template<typename Derived>
        class Configurable;

        /**
         * @brief Value arity specification for an `Argument`.
         */
        enum class value_count_t {
            ZERO,        ///< Boolean flag taking no required value tokens.
            ZERO_OR_ONE, ///< Optional single-value argument.
            ONE,         ///< Required single-value argument.
            ANY,         ///< Optional multi-value argument (zero or more values).
            AT_LEAST_ONE ///< Required multi-value argument (one or more values).
        };

        /**
         * @brief Status code returned by `CommandLineParser::parse()` and
         *        `CommandLineParser::parse_and_apply()`.
         */
        enum class parse_result_t {
            SUCCESS,                   ///< Parsing (and optional validation) succeeded.
            NO_ARGUMENTS,              ///< No CLI tokens were supplied and no required arguments are missing.
            HELP_REQUESTED,            ///< A help flag (`-h`, `--help`, or `--usage`) was encountered.
            UNKNOWN_ARGUMENT,          ///< An unrecognized option name was encountered.
            REQUIRED_ARGUMENT_MISSING, ///< One or more required (or active-mode-required) arguments were not supplied.
            INVALID_MODE_ARGUMENT,     ///< A mode-scoped argument was supplied without an active parent mode flag.
            PARSE_ERROR,               ///< Value conversion or custom apply callback threw an error.
            VALIDATION_FAILED          ///< Parsed configuration failed one or more parameter validations.
        };

        class Argument;
        struct ArgumentGroup;
        struct ModeMember;
        struct ArgumentMode;
        class ArgumentGroupBuilder;
        class ArgumentModeBuilder;
        class ArgumentSet;
        struct ArgumentParseResult;
        class CommandLineParser;
    }  // namespace config
}  // namespace NCPA

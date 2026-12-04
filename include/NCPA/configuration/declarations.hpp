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

        enum class value_count_t { ZERO, ZERO_OR_ONE, ONE, ANY, AT_LEAST_ONE };
        enum class parse_result_t {
            SUCCESS,
            NO_ARGUMENTS,
            HELP_REQUESTED,
            UNKNOWN_ARGUMENT,
            REQUIRED_ARGUMENT_MISSING,
            INVALID_MODE_ARGUMENT,
            PARSE_ERROR,
            VALIDATION_FAILED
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

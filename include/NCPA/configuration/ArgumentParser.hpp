/**
 * @file NCPA/configuration/ArgumentParser.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Command-line tokenizer and parser (`CommandLineParser`) with unit
 *        suffix recognition, mode enforcement, and `Configuration` application.
 *
 * Defines `NCPA::config::ArgumentParseResult` and
 * `NCPA::config::CommandLineParser`. Supports long (`--opt`, `--opt=val`) and
 * short (`-o`, `-o=val`) options, `--` end-of-options markers, negative numeric
 * values, spaced or tag-suffixed units (e.g., `--altitude 120 km` or
 * `--altitude_km 120`), built-in `-h` / `--help` / `--usage` detection,
 * organizational groups, and flag-gated operation mode validation.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 * #include <iostream>
 *
 * using namespace NCPA::config;
 *
 * Configuration cfg;
 * cfg.set( "altitude", 1.0, NCPA::units::KILOMETERS );
 *
 * ArgumentSet args = ArgumentSet::from_configuration( cfg );
 * args.add_help_flag();
 *
 * // Organize general options and define an operation mode:
 * auto general = args.group( "General Options" );
 * general.add( "altitude" );
 *
 * auto sweep = args.group( "Modes" ).add_mode( "sweep", "Frequency sweep mode." );
 * sweep.add_required<double>( "min_freq", "Minimum frequency (Hz)" );
 * sweep.add_required<double>( "max_freq", "Maximum frequency (Hz)" );
 *
 * CommandLineParser parser(
 *     { "--altitude_km", "2.5", "--sweep", "--min_freq", "0.1", "--max_freq", "10.0" } );
 * ArgumentParseResult res = parser.parse_and_apply( args, cfg );
 * if (res.help_requested()) {
 *     std::cout << format_help_text( args );
 * } else if (!res.ok()) {
 *     std::cerr << res.summary( "\n" ) << '\n';
 * }
 * @endcode
 */
#pragma once

#include "NCPA/configuration/Argument.hpp"
#include "NCPA/configuration/Configurable.hpp"
#include "NCPA/configuration/Configuration.hpp"
#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/exceptions.hpp"

#include <cctype>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace NCPA {
    namespace config {

        /**
         * @brief Result object returned by `CommandLineParser::parse()` and `parse_and_apply()`.
         */
        struct ArgumentParseResult {
            parse_result_t status = parse_result_t::SUCCESS; ///< Overall parsing/validation status code.
            std::vector<std::string> messages;               ///< Error or validation failure messages, if any.
            std::vector<std::string> positional_args;        ///< Unflagged positional tokens (including tokens after `--`).
            std::vector<std::string> parsed_order;           ///< Canonical argument tags in the order they appeared on the command line.

            /**
             * @brief Evaluates to `true` when `status == parse_result_t::SUCCESS`.
             * @return `true` if parsing succeeded.
             */
            explicit operator bool() const noexcept {
                return status == parse_result_t::SUCCESS;
            }

            /**
             * @brief Checks whether parsing (and validation, if run) succeeded.
             * @return `true` if `status == parse_result_t::SUCCESS`.
             */
            bool ok() const noexcept {
                return status == parse_result_t::SUCCESS;
            }

            /**
             * @brief Checks whether a help flag (`-h`, `--help`, or `--usage`) was requested.
             * @return `true` if `status == parse_result_t::HELP_REQUESTED`.
             */
            bool help_requested() const noexcept {
                return status == parse_result_t::HELP_REQUESTED;
            }

            /**
             * @brief Joins all diagnostic messages into a single delimited string.
             * @param sep Separator inserted between consecutive messages.
             * @return Concatenated summary string, or an empty string if no messages exist.
             */
            std::string summary( std::string_view sep = "; " ) const {
                if (messages.empty()) {
                    return "";
                }
                std::string out;
                for (size_t i = 0; i < messages.size(); ++i) {
                    if (i > 0) {
                        out.append( sep );
                    }
                    out.append( messages[ i ] );
                }
                return out;
            }
        };

        /**
         * @brief Parses command-line argument vectors into an `ArgumentSet` and applies them to a `Configuration`.
         *
         * Handles `--long`, `--long=value`, `-s`, `-s=value`, `--` positional
         * delimiters, trailing unit tokens (`--alt 120 km`), tag-embedded unit
         * suffixes (`--alt_km 120`), operation mode scoping/requirements, and
         * ordered application of parsed values and custom callbacks.
         */
        class CommandLineParser {
            public:
                /** @brief Default-constructs a parser with an empty token list. */
                CommandLineParser() = default;

                /**
                 * @brief Constructs a parser from a pre-tokenized vector of CLI arguments.
                 * @param tokens Command-line tokens (excluding the program name `argv[0]`).
                 */
                explicit CommandLineParser( std::vector<std::string> tokens ) :
                    _tokens { std::move( tokens ) } {}

                /**
                 * @brief Constructs a parser from `main()`-style `argc` and `const char *const *argv`.
                 * @param argc Argument count (including `argv[0]`).
                 * @param argv Argument vector (`argv[1..argc-1]` are loaded).
                 */
                CommandLineParser( int argc, const char *const *argv ) {
                    load( argc, argv );
                }

                /**
                 * @brief Constructs a parser from `main()`-style `argc` and `char **argv`.
                 * @param argc Argument count (including `argv[0]`).
                 * @param argv Argument vector (`argv[1..argc-1]` are loaded).
                 */
                CommandLineParser( int argc, char **argv ) {
                    load( argc, argv );
                }

                /**
                 * @brief Replaces the stored CLI token list.
                 * @param tokens New token vector (excluding program name).
                 * @return Reference to `*this` for method chaining.
                 */
                CommandLineParser& load( std::vector<std::string> tokens ) {
                    _tokens = std::move( tokens );
                    return *this;
                }

                /**
                 * @brief Loads tokens from `argc` and `const char *const *argv`, skipping `argv[0]`.
                 * @param argc Argument count.
                 * @param argv Argument vector.
                 * @return Reference to `*this` for method chaining.
                 */
                CommandLineParser& load( int argc, const char *const *argv ) {
                    _tokens.clear();
                    if (argc > 1 && argv != nullptr) {
                        _tokens.reserve( static_cast<size_t>( argc - 1 ) );
                        for (int i = 1; i < argc; ++i) {
                            if (argv[ i ] != nullptr) {
                                _tokens.emplace_back( argv[ i ] );
                            }
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Loads tokens from `argc` and `char **argv`, skipping `argv[0]`.
                 * @param argc Argument count.
                 * @param argv Argument vector.
                 * @return Reference to `*this` for method chaining.
                 */
                CommandLineParser& load( int argc, char **argv ) {
                    return load(
                        argc,
                        const_cast<const char *const *>( argv ) );
                }

                /**
                 * @brief Returns the currently loaded CLI tokens.
                 * @return Const reference to the token vector.
                 */
                const std::vector<std::string>& tokens() const noexcept {
                    return _tokens;
                }

                /**
                 * @brief Parses the loaded tokens into `argset` and enforces mode and required-argument rules.
                 * @param argset Argument definitions populated with parsed values.
                 * @return `ArgumentParseResult` detailing status, messages, positional tokens, and parse order.
                 */
                ArgumentParseResult parse( ArgumentSet& argset ) const {
                    ArgumentParseResult result;

                    if (_tokens.empty()) {
                        // Still check whether required arguments exist
                        _check_required_arguments( argset, result );
                        if (!result.messages.empty()) {
                            result.status
                                = parse_result_t::REQUIRED_ARGUMENT_MISSING;
                        } else {
                            result.status = parse_result_t::NO_ARGUMENTS;
                        }
                        return result;
                    }

                    bool after_double_dash = false;
                    size_t i               = 0;

                    while (i < _tokens.size()) {
                        const std::string& tok = _tokens[ i ];

                        if (!after_double_dash && tok == "--") {
                            after_double_dash = true;
                            ++i;
                            continue;
                        }

                        std::string opt_name;
                        bool has_inline_val = false;
                        std::string inline_val;

                        if (!after_double_dash
                            && _try_parse_option( tok, opt_name, has_inline_val,
                                                  inline_val )) {
                            // Built-in help trigger regardless of position
                            if (opt_name == "h" || opt_name == "help"
                                || opt_name == "usage") {
                                if (argset.contains( opt_name )) {
                                    argset.argument( opt_name ).mark_set( true );
                                }
                                result.status = parse_result_t::HELP_REQUESTED;
                                return result;
                            }

                            std::string canonical;
                            std::string tag_unit;
                            if (argset.contains( opt_name )) {
                                canonical = argset.resolve_name( opt_name );
                            } else if (!_try_split_tag_unit( argset, opt_name,
                                                             canonical,
                                                             tag_unit )) {
                                result.status
                                    = parse_result_t::UNKNOWN_ARGUMENT;
                                result.messages.push_back(
                                    "Unknown argument: \"" + tok + "\"" );
                                return result;
                            }

                            Argument& arg = argset.argument( canonical );
                            ++i;

                            std::vector<std::string> values;
                            if (has_inline_val) {
                                values.push_back( inline_val );
                            } else if (arg.expects_values()) {
                                while (i < _tokens.size()) {
                                    const std::string& next = _tokens[ i ];
                                    if (next == "--") {
                                        break;
                                    }
                                    std::string dummy_name, dummy_val;
                                    bool dummy_inline = false;
                                    if (_try_parse_option( next, dummy_name,
                                                           dummy_inline,
                                                           dummy_val )) {
                                        break;
                                    }
                                    values.push_back( next );
                                    ++i;
                                    // For single-value non-unit types, stop
                                    // after 1 token so trailing positional args
                                    // are not swallowed. For floating/complex,
                                    // allow an optional trailing unit token
                                    // unless units were specified on the tag.
                                    if (!arg.is_multivalue()) {
                                        if (tag_unit.empty()
                                            && arg.parameter().supports_units()
                                            && values.size() == 1
                                            && i < _tokens.size()
                                            && _looks_like_unit(
                                                _tokens[ i ] )) {
                                            values.push_back( _tokens[ i ] );
                                            ++i;
                                        }
                                        break;
                                    }
                                }
                            }

                            if (!tag_unit.empty() && !values.empty()) {
                                values.push_back( tag_unit );
                            }

                            try {
                                arg.parse_tokens( values );
                                result.parsed_order.push_back( canonical );
                            } catch (const std::exception& e) {
                                result.status = parse_result_t::PARSE_ERROR;
                                result.messages.push_back(
                                    "Error parsing argument \"--" + canonical
                                    + "\": " + e.what() );
                                return result;
                            }
                        } else {
                            result.positional_args.push_back( tok );
                            ++i;
                        }
                    }

                    // Check that mode-scoped arguments have an active parent
                    // mode
                    _check_mode_arguments( argset, result );
                    if (!result.messages.empty()) {
                        result.status = parse_result_t::INVALID_MODE_ARGUMENT;
                        return result;
                    }

                    // Check required arguments (respecting active operation
                    // modes)
                    _check_required_arguments( argset, result );
                    if (!result.messages.empty()) {
                        result.status
                            = parse_result_t::REQUIRED_ARGUMENT_MISSING;
                        return result;
                    }

                    result.status = parse_result_t::SUCCESS;
                    return result;
                }

                /**
                 * @brief Parses CLI tokens, applies parsed arguments to `cfg` in CLI order, and optionally validates `cfg`.
                 * @param argset Argument definitions to parse into.
                 * @param cfg Target `Configuration` updated with parsed values and custom callbacks.
                 * @param run_validation If `true`, validates `cfg` after applying parsed arguments.
                 * @return `ArgumentParseResult` reflecting parsing, application, and validation status.
                 */
                ArgumentParseResult parse_and_apply(
                    ArgumentSet& argset, Configuration& cfg,
                    bool run_validation = true ) const {
                    ArgumentParseResult res = parse( argset );
                    if (res.status != parse_result_t::SUCCESS
                        && res.status != parse_result_t::NO_ARGUMENTS) {
                        return res;
                    }

                    if (!res.parsed_order.empty()) {
                        try {
                            argset.apply_to( cfg, res.parsed_order );
                        } catch (const std::exception& e) {
                            res.status = parse_result_t::PARSE_ERROR;
                            res.messages.push_back( e.what() );
                            return res;
                        }
                    }

                    if (run_validation) {
                        ValidationResult vr = cfg.validate();
                        if (!vr.passed) {
                            res.status = parse_result_t::VALIDATION_FAILED;
                            res.messages.insert( res.messages.end(),
                                                 vr.messages.begin(),
                                                 vr.messages.end() );
                        }
                    }
                    return res;
                }

                /**
                 * @brief Convenience overload applying parsed arguments directly to a `Configurable<Derived>` object.
                 * @tparam Derived Concrete derived class inheriting from `Configurable<Derived>`.
                 * @param argset Argument definitions to parse into.
                 * @param obj Target configurable object whose `config()` is updated and validated.
                 * @param run_validation If `true`, validates `obj.config()` after applying parsed arguments.
                 * @return `ArgumentParseResult` reflecting parsing, application, and validation status.
                 */
                template<typename Derived>
                ArgumentParseResult parse_and_apply(
                    ArgumentSet& argset, Configurable<Derived>& obj,
                    bool run_validation = true ) const {
                    return parse_and_apply( argset, obj.config(),
                                            run_validation );
                }

            private:
                std::vector<std::string> _tokens;

                static void _check_mode_arguments(
                    const ArgumentSet& argset, ArgumentParseResult& result ) {
                    for (const auto& key : argset.keys()) {
                        const Argument& a = argset.argument( key );
                        if (!a.was_set() || !argset.is_mode_argument( key )
                            || argset.is_argument_allowed( key )) {
                            continue;
                        }
                        auto parents = argset.parent_modes( key );
                        if (parents.size() == 1) {
                            result.messages.push_back(
                                "Argument \"--" + key + "\" requires \"--"
                                + parents[ 0 ] + "\"" );
                        } else {
                            std::string msg = "Argument \"--" + key
                                            + "\" requires one of: ";
                            for (size_t idx = 0; idx < parents.size(); ++idx) {
                                if (idx > 0) {
                                    msg += ", ";
                                }
                                msg += "--" + parents[ idx ];
                            }
                            result.messages.push_back( std::move( msg ) );
                        }
                    }
                }

                static void _check_required_arguments(
                    const ArgumentSet& argset, ArgumentParseResult& result ) {
                    for (const auto& key : argset.keys()) {
                        const Argument& a = argset.argument( key );
                        if (a.was_set()) {
                            continue;
                        }
                        if (!argset.is_mode_argument( key )) {
                            if (a.required()) {
                                result.messages.push_back(
                                    "Required argument \"--" + key
                                    + "\" is missing" );
                            }
                            continue;
                        }
                        auto req_modes = argset.active_requiring_modes( key );
                        if (req_modes.empty()) {
                            continue;
                        }
                        if (req_modes.size() == 1) {
                            result.messages.push_back(
                                "Required argument \"--" + key
                                + "\" (for mode \"--" + req_modes[ 0 ]
                                + "\") is missing" );
                        } else {
                            std::string msg = "Required argument \"--" + key
                                            + "\" (for active modes: ";
                            for (size_t idx = 0; idx < req_modes.size();
                                 ++idx) {
                                if (idx > 0) {
                                    msg += ", ";
                                }
                                msg += "--" + req_modes[ idx ];
                            }
                            msg += ") is missing";
                            result.messages.push_back( std::move( msg ) );
                        }
                    }
                }

                // Recognizes:
                //   --name, --long-name, --name=val
                //   -x, -x=val (where x is ASCII alphabetic, NOT a negative
                //               number like -4 or -.5)
                static bool _try_parse_option( std::string_view tok,
                                               std::string& name,
                                               bool& has_inline_val,
                                               std::string& inline_val ) {
                    has_inline_val = false;
                    inline_val.clear();
                    name.clear();

                    if (tok.size() >= 3 && tok[ 0 ] == '-' && tok[ 1 ] == '-') {
                        std::string_view body = tok.substr( 2 );
                        size_t eq             = body.find( '=' );
                        std::string_view raw_name
                            = ( eq == std::string_view::npos )
                                ? body
                                : body.substr( 0, eq );
                        if (raw_name.empty()
                            || !std::isalpha( static_cast<unsigned char>(
                                raw_name.front() ) )) {
                            return false;
                        }
                        for (char c : raw_name) {
                            unsigned char uc = static_cast<unsigned char>( c );
                            if (!std::isalnum( uc ) && c != '_' && c != '-') {
                                return false;
                            }
                        }
                        name.assign( raw_name );
                        if (eq != std::string_view::npos) {
                            has_inline_val = true;
                            inline_val.assign( body.substr( eq + 1 ) );
                        }
                        return true;
                    }

                    if (tok.size() >= 2 && tok[ 0 ] == '-' && tok[ 1 ] != '-') {
                        unsigned char c1
                            = static_cast<unsigned char>( tok[ 1 ] );
                        if (!std::isalpha( c1 )) {
                            // Negative number like -4, -3.5, -.2
                            return false;
                        }
                        if (tok.size() == 2) {
                            name.assign( 1, tok[ 1 ] );
                            return true;
                        }
                        if (tok[ 2 ] == '=') {
                            name.assign( 1, tok[ 1 ] );
                            has_inline_val = true;
                            inline_val.assign( tok.substr( 3 ) );
                            return true;
                        }
                    }

                    return false;
                }

                static constexpr std::string_view _excluded_tag_unit_chars
                    = " _-/=";

                static bool _is_valid_tag_unit( std::string_view suffix ) {
                    if (suffix.empty()) {
                        return false;
                    }
                    for (char c : suffix) {
                        if (!std::isalnum( static_cast<unsigned char>( c ) )) {
                            return false;
                        }
                    }
                    const std::string upper_suffix
                        = NCPA::strings::to_upper( std::string { suffix } );
                    const auto valid = NCPA::units::Units::valid_strings(
                        _excluded_tag_unit_chars );
                    for (const auto& u : valid) {
                        bool alnum_only = true;
                        for (char c : u) {
                            if (!std::isalnum(
                                    static_cast<unsigned char>( c ) )) {
                                alnum_only = false;
                                break;
                            }
                        }
                        if (!alnum_only) {
                            continue;
                        }
                        if (NCPA::strings::to_upper( u ) == upper_suffix) {
                            return true;
                        }
                    }
                    return false;
                }

                static bool _try_split_tag_unit( const ArgumentSet& argset,
                                                 std::string_view opt_name,
                                                 std::string& canonical_out,
                                                 std::string& unit_out ) {
                    size_t us = opt_name.rfind( '_' );
                    if (us == std::string_view::npos || us == 0
                        || us + 1 >= opt_name.size()) {
                        return false;
                    }
                    std::string_view base   = opt_name.substr( 0, us );
                    std::string_view suffix = opt_name.substr( us + 1 );
                    if (!argset.contains( base )) {
                        return false;
                    }
                    std::string resolved = argset.resolve_name( base );
                    if (!argset.argument( resolved )
                             .parameter()
                             .supports_units()) {
                        return false;
                    }
                    if (!_is_valid_tag_unit( suffix )) {
                        return false;
                    }
                    canonical_out = std::move( resolved );
                    unit_out.assign( suffix );
                    return true;
                }

                static bool _looks_like_unit( std::string_view tok ) {
                    if (tok.empty()) {
                        return false;
                    }
                    try {
                        (void)NCPA::units::Units::from_string( tok );
                        return true;
                    } catch (const std::out_of_range&) {
                        return false;
                    }
                }
        };

    }  // namespace config
}  // namespace NCPA

/**
 * @file NCPA/configuration/Argument.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief External input argument definitions (`Argument`, `ArgumentSet`,
 *        organizational groups, and operation modes) bridging CLI options with
 *        `Configuration`.
 *
 * Separates external input specifications (`Argument`) from internal object
 * settings (`Parameter`). Each `Argument` wraps a `Parameter` together with
 * value arity (`value_count_t`), short/long aliases, an optional metavar, and
 * either:
 * - an automatic binding to a `Parameter` in a `Configuration` (created via
 *   `Argument::from_parameter()` or `ArgumentSet::from_configuration()`), or
 * - a custom `.on_apply([](const Argument&, Configuration&){ ... })` callback
 *   that preprocesses external input and modifies one or more `Parameter`s.
 *
 * `ArgumentSet` also supports two structuring mechanisms:
 * - **Organizational groups** (`ArgumentGroup`, `ArgumentGroupBuilder`):
 *   visual sections for help output without changing parsing rules.
 * - **Operation modes** (`ArgumentMode`, `ModeMember`, `ArgumentModeBuilder`):
 *   flag-triggered sub-options (optionally nested) whose sub-arguments are only
 *   allowed when their parent mode flag is active and may carry per-mode
 *   required overrides.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 * #include <iostream>
 *
 * using namespace NCPA::config;
 *
 * Configuration cfg;
 * cfg.set( "altitude", 1.0, NCPA::units::KILOMETERS );
 * cfg.set( "iterations", 100 );
 *
 * ArgumentSet args = ArgumentSet::from_configuration( cfg );
 * args.add_alias( "altitude", "a" );
 * args.add_help_flag();
 *
 * // Organizational group for I/O options:
 * auto io = args.group( "I/O Options", "Input and output files." );
 * io.add_required<std::string>( "input", "Input atmosphere file" )
 *     .add_alias( "i" )
 *     .set_metavar( "FILE" );
 * io.add_optional<std::string>( "output", "Output path", "out.dat" );
 *
 * // Operation mode: --sweep enables --min_freq and --max_freq (required in mode):
 * auto modes = args.group( "Run Modes", "Select a propagation mode." );
 * auto sweep = modes.add_mode( "sweep", "Run a frequency sweep." );
 * sweep.add_required<double>( "min_freq", "Starting frequency in Hz" );
 * sweep.add_required<double>( "max_freq", "Ending frequency in Hz" );
 * sweep.add_optional<int>( "steps", "Number of frequency steps", 10 );
 *
 * // Custom preprocessing callback:
 * args.add_argument(
 *     Argument::single<std::string>( "preset", "Solver preset (fast|accurate)" )
 *         .on_apply( []( const Argument& a, Configuration& c ) {
 *             if (a.as<std::string>() == "fast") {
 *                 c.set( "iterations", 25 );
 *             }
 *         } ) );
 * @endcode
 *
 * @see NCPA/configuration/ArgumentParser.hpp for `CommandLineParser`.
 * @see NCPA/configuration/HelpFormatter.hpp for generating help text from `ArgumentSet`.
 */
#pragma once

#include "NCPA/configuration/Configuration.hpp"
#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/exceptions.hpp"
#include "NCPA/configuration/Parameter.hpp"
#include "NCPA/configuration/Validation.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/types.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace NCPA {
    namespace config {

        /**
         * @brief Specification and parsed state of a single external/CLI option.
         *
         * Wraps an underlying `Parameter` with value arity (`value_count_t`),
         * short/long aliases, help-display metadata, token parser, and either a
         * bound `Configuration` parameter tag or a custom `on_apply` action.
         */
        class Argument {
            public:
                /** @brief Callable converting raw CLI value tokens into a `Parameter`. */
                using parser_fn
                    = std::function<void( const std::vector<std::string>&,
                                          Parameter& )>;
                /** @brief Callback applying a parsed `Argument` to a target `Configuration`. */
                using action_fn
                    = std::function<void( const Argument&, Configuration& )>;

                /** @brief Default-constructs an empty optional argument. */
                Argument()                             = default;
                /** @brief Copy-constructs an argument. */
                Argument( const Argument& )            = default;
                /** @brief Move-constructs an argument. */
                Argument( Argument&& ) noexcept        = default;
                /** @brief Copy-assigns an argument. */
                Argument& operator=( const Argument& ) = default;
                /** @brief Move-assigns an argument. */
                Argument& operator=( Argument&& ) noexcept = default;

                /**
                 * @brief Creates a boolean flag argument (`value_count_t::ZERO`).
                 * @param tag Canonical argument name (without leading dashes).
                 * @param description Human-readable help description.
                 * @param default_val Default boolean state when the flag is not provided.
                 * @return Configured flag `Argument`.
                 */
                static Argument flag( std::string_view tag,
                                      std::string_view description = "",
                                      bool default_val             = false ) {
                    Argument a;
                    a._param.set_tag( tag )
                        .set_description( description )
                        .set( default_val );
                    a._value_count = value_count_t::ZERO;
                    a._has_default = true;
                    a._parser      = _make_parser<bool>( value_count_t::ZERO );
                    return a;
                }

                /**
                 * @brief Creates a single-value argument without an explicit default.
                 * @tparam T Expected value type parsed from CLI tokens.
                 * @param tag Canonical argument name.
                 * @param description Human-readable help description.
                 * @param required If `true`, sets arity to `value_count_t::ONE`; otherwise `ZERO_OR_ONE`.
                 * @return Configured single-value `Argument`.
                 */
                template<typename T>
                static Argument single( std::string_view tag,
                                        std::string_view description = "",
                                        bool required                = false ) {
                    Argument a;
                    a._param.set_tag( tag ).set_description( description );
                    if constexpr (std::is_default_constructible_v<T>) {
                        a._param.set( T {} );
                    }
                    a._value_count = required ? value_count_t::ONE
                                              : value_count_t::ZERO_OR_ONE;
                    a._has_default = false;
                    a._parser      = _make_parser<T>( a._value_count );
                    return a;
                }

                /**
                 * @brief Creates a single-value argument with a default value.
                 * @tparam T Expected value type parsed from CLI tokens.
                 * @param tag Canonical argument name.
                 * @param description Human-readable help description.
                 * @param default_val Default value stored on the underlying `Parameter`.
                 * @param required If `true`, requires the option to be supplied even though a default is set.
                 * @return Configured single-value `Argument`.
                 */
                template<typename T>
                static Argument single( std::string_view tag,
                                        std::string_view description,
                                        T default_val,
                                        bool required = false ) {
                    Argument a;
                    a._param.set_tag( tag )
                        .set_description( description )
                        .set( std::move( default_val ) );
                    if constexpr (std::is_enum_v<T>) {
                        a._default_display
                            = enum_to_string( a._param.template as<T>() );
                    }
                    a._value_count = required ? value_count_t::ONE
                                              : value_count_t::ZERO_OR_ONE;
                    a._has_default = true;
                    a._parser      = _make_parser<T>( a._value_count );
                    return a;
                }

                /**
                 * @brief Creates a multi-value (vector) argument without an explicit default.
                 * @tparam Elem Element type of the parsed `std::vector<Elem>`.
                 * @param tag Canonical argument name.
                 * @param description Human-readable help description.
                 * @param required If `true`, sets arity to `AT_LEAST_ONE`; otherwise `ANY`.
                 * @return Configured multi-value `Argument`.
                 */
                template<typename Elem>
                static Argument multi( std::string_view tag,
                                       std::string_view description = "",
                                       bool required                = false ) {
                    Argument a;
                    a._param.set_tag( tag )
                        .set_description( description )
                        .set( std::vector<Elem> {} );
                    a._value_count = required ? value_count_t::AT_LEAST_ONE
                                              : value_count_t::ANY;
                    a._has_default = false;
                    a._parser
                        = _make_parser<std::vector<Elem>>( a._value_count );
                    return a;
                }

                /**
                 * @brief Creates a multi-value (vector) argument with default elements.
                 * @tparam Elem Element type of the parsed `std::vector<Elem>`.
                 * @param tag Canonical argument name.
                 * @param description Human-readable help description.
                 * @param default_vals Default vector value.
                 * @param required If `true`, sets arity to `AT_LEAST_ONE`; otherwise `ANY`.
                 * @return Configured multi-value `Argument`.
                 */
                template<typename Elem>
                static Argument multi( std::string_view tag,
                                       std::string_view description,
                                       std::vector<Elem> default_vals,
                                       bool required = false ) {
                    Argument a;
                    a._param.set_tag( tag )
                        .set_description( description )
                        .set( std::move( default_vals ) );
                    a._value_count = required ? value_count_t::AT_LEAST_ONE
                                              : value_count_t::ANY;
                    a._has_default = true;
                    a._parser
                        = _make_parser<std::vector<Elem>>( a._value_count );
                    return a;
                }

                /**
                 * @brief Generates an `Argument` automatically bound to an existing `Parameter`.
                 *
                 * Deduces value arity and token parser from `param.type_name()`
                 * and binds the argument to `param.tag()`.
                 *
                 * @param param Source parameter whose tag, value, units, description, and validations are copied.
                 * @param required Whether the resulting argument is required on the command line.
                 * @return Bound `Argument`.
                 */
                static Argument from_parameter( const Parameter& param,
                                                bool required = false ) {
                    Argument a;
                    a._param       = param;
                    a._has_default = !required;
                    a._bound_parameter_tag = param.tag();

                    std::string_view tname = param.type_name();
                    if (tname == "bool") {
                        a._value_count = value_count_t::ZERO;
                        a._parser = _make_parser<bool>( a._value_count );
                    } else if (tname == "int") {
                        a._value_count = required ? value_count_t::ONE
                                                  : value_count_t::ZERO_OR_ONE;
                        a._parser = _make_parser<int64_t>( a._value_count );
                    } else if (tname == "uint") {
                        a._value_count = required ? value_count_t::ONE
                                                  : value_count_t::ZERO_OR_ONE;
                        a._parser = _make_parser<uint64_t>( a._value_count );
                    } else if (tname == "double") {
                        a._value_count = required ? value_count_t::ONE
                                                  : value_count_t::ZERO_OR_ONE;
                        a._parser = _make_parser<double>( a._value_count );
                    } else if (tname == "string") {
                        a._value_count = required ? value_count_t::ONE
                                                  : value_count_t::ZERO_OR_ONE;
                        a._parser
                            = _make_parser<std::string>( a._value_count );
                    } else if (tname == "complex") {
                        a._value_count = required ? value_count_t::ONE
                                                  : value_count_t::ZERO_OR_ONE;
                        a._parser = _make_parser<Parameter::complex_t>(
                            a._value_count );
                    } else if (tname == "list<bool>") {
                        a._value_count = required ? value_count_t::AT_LEAST_ONE
                                                  : value_count_t::ANY;
                        a._parser = _make_parser<std::vector<bool>>(
                            a._value_count );
                    } else if (tname == "list<int>") {
                        a._value_count = required ? value_count_t::AT_LEAST_ONE
                                                  : value_count_t::ANY;
                        a._parser = _make_parser<std::vector<int64_t>>(
                            a._value_count );
                    } else if (tname == "list<uint>") {
                        a._value_count = required ? value_count_t::AT_LEAST_ONE
                                                  : value_count_t::ANY;
                        a._parser = _make_parser<std::vector<uint64_t>>(
                            a._value_count );
                    } else if (tname == "list<double>") {
                        a._value_count = required ? value_count_t::AT_LEAST_ONE
                                                  : value_count_t::ANY;
                        a._parser = _make_parser<std::vector<double>>(
                            a._value_count );
                    } else if (tname == "list<string>") {
                        a._value_count = required ? value_count_t::AT_LEAST_ONE
                                                  : value_count_t::ANY;
                        a._parser = _make_parser<std::vector<std::string>>(
                            a._value_count );
                    } else if (tname == "list<complex>") {
                        a._value_count = required ? value_count_t::AT_LEAST_ONE
                                                  : value_count_t::ANY;
                        a._parser
                            = _make_parser<std::vector<Parameter::complex_t>>(
                                a._value_count );
                    } else {
                        a._value_count = required ? value_count_t::ONE
                                                  : value_count_t::ZERO_OR_ONE;
                        a._parser
                            = _make_parser<std::string>( a._value_count );
                    }
                    return a;
                }

                /**
                 * @brief Generates an explicitly typed `Argument` bound to an existing `Parameter`.
                 *
                 * Ideal when `param` stores an `enum class` or `std::vector<Enum>`,
                 * preserving enum string parsing and default display names.
                 *
                 * @tparam T Explicit target type used for parsing tokens.
                 * @param param Source parameter.
                 * @param required Whether the resulting argument is required on the command line.
                 * @return Bound `Argument`.
                 */
                template<typename T>
                static Argument from_parameter( const Parameter& param,
                                                bool required = false ) {
                    Argument a;
                    a._param               = param;
                    a._has_default         = !required;
                    a._bound_parameter_tag = param.tag();
                    if constexpr (std::is_same_v<T, bool>) {
                        a._value_count = value_count_t::ZERO;
                    } else if constexpr (NCPA::types::is_std_vector_v<T>) {
                        a._value_count = required ? value_count_t::AT_LEAST_ONE
                                                  : value_count_t::ANY;
                    } else {
                        a._value_count = required ? value_count_t::ONE
                                                  : value_count_t::ZERO_OR_ONE;
                        if constexpr (std::is_enum_v<T>) {
                            if (a._has_default) {
                                a._default_display
                                    = enum_to_string( param.as<T>() );
                            }
                        }
                    }
                    a._parser = _make_parser<T>( a._value_count );
                    return a;
                }

                /**
                 * @brief Adds a single short or long alias name (without leading dashes).
                 * @param alias Alias string (ignored if empty).
                 * @return Reference to `*this` for method chaining.
                 */
                Argument& add_alias( std::string_view alias ) {
                    if (!alias.empty()) {
                        _aliases.emplace_back( alias );
                    }
                    return *this;
                }

                /**
                 * @brief Adds multiple short or long alias names.
                 * @param aliases Vector of alias strings (empty entries ignored).
                 * @return Reference to `*this` for method chaining.
                 */
                Argument& add_aliases( std::vector<std::string> aliases ) {
                    for (auto& al : aliases) {
                        if (!al.empty()) {
                            _aliases.push_back( std::move( al ) );
                        }
                    }
                    return *this;
                }

                /**
                 * @brief Sets the human-readable description shown in help text.
                 * @param desc Description string.
                 * @return Reference to `*this` for method chaining.
                 */
                Argument& set_description( std::string_view desc ) {
                    _param.set_description( desc );
                    return *this;
                }

                /**
                 * @brief Sets the placeholder metavar rendered in help text (e.g., `"FILE"`).
                 * @param metavar Metavar label.
                 * @return Reference to `*this` for method chaining.
                 */
                Argument& set_metavar( std::string_view metavar ) {
                    _metavar = std::string( metavar );
                    return *this;
                }

                /**
                 * @brief Toggles whether this non-flag argument is required.
                 * @param req `true` to mark required (`ONE` / `AT_LEAST_ONE`); `false` for optional (`ZERO_OR_ONE` / `ANY`).
                 * @return Reference to `*this` for method chaining.
                 */
                Argument& set_required( bool req ) {
                    if (_value_count == value_count_t::ZERO_OR_ONE && req) {
                        _value_count = value_count_t::ONE;
                    } else if (_value_count == value_count_t::ONE && !req) {
                        _value_count = value_count_t::ZERO_OR_ONE;
                    } else if (_value_count == value_count_t::ANY && req) {
                        _value_count = value_count_t::AT_LEAST_ONE;
                    } else if (_value_count == value_count_t::AT_LEAST_ONE
                               && !req) {
                        _value_count = value_count_t::ANY;
                    }
                    return *this;
                }

                /**
                 * @brief Binds this argument to update a named parameter in a `Configuration`.
                 * @param param_tag Target parameter tag in `Configuration`.
                 * @return Reference to `*this` for method chaining.
                 */
                Argument& bind_to_parameter( std::string_view param_tag ) {
                    _bound_parameter_tag = std::string( param_tag );
                    return *this;
                }

                /**
                 * @brief Attaches a custom callback executed by `apply_to()` instead of direct binding.
                 * @param action Callback receiving `(*this, cfg)`.
                 * @return Reference to `*this` for method chaining.
                 */
                Argument& on_apply( action_fn action ) {
                    _action = std::move( action );
                    return *this;
                }

                /**
                 * @brief Attaches a validation rule to the underlying `Parameter`.
                 * @param v Validation predicate to attach.
                 * @return Reference to `*this` for method chaining.
                 */
                Argument& add_validation( Validation v ) {
                    _param.add_validation( std::move( v ) );
                    return *this;
                }

                /**
                 * @brief Parses one or more raw value tokens into the underlying `Parameter`.
                 * @param tokens Value tokens following the option flag.
                 * @throws std::logic_error If no parser callable is configured.
                 * @throws TooFewValues If fewer tokens than required were provided.
                 * @throws TooManyValues If more tokens than allowed were provided.
                 */
                void parse_tokens( const std::vector<std::string>& tokens ) {
                    if (!_parser) {
                        throw std::logic_error(
                            "No parser configured for argument \"" + tag()
                            + "\"" );
                    }
                    _parser( tokens, _param );
                    _was_set = true;
                }

                /**
                 * @brief Parses a single string value token into the underlying `Parameter`.
                 * @param token Single raw value token.
                 */
                void parse_string( std::string_view token ) {
                    parse_tokens( { std::string( token ) } );
                }

                /**
                 * @brief Applies this argument's parsed value or custom action to a `Configuration`.
                 *
                 * Does nothing if `was_set()` is `false`.
                 *
                 * @param cfg Destination configuration to update.
                 */
                void apply_to( Configuration& cfg ) const {
                    if (!_was_set) {
                        return;
                    }
                    if (_action) {
                        _action( *this, cfg );
                    } else if (!_bound_parameter_tag.empty()) {
                        if (cfg.contains( _bound_parameter_tag )) {
                            cfg.parameter( _bound_parameter_tag )
                                .assign_value_from( _param );
                        } else {
                            cfg.set( _bound_parameter_tag, _param );
                        }
                    }
                }

                /**
                 * @brief Returns the canonical argument tag.
                 * @return Const reference to the tag string.
                 */
                const std::string& tag() const noexcept { return _param.tag(); }

                /**
                 * @brief Returns the argument description string.
                 * @return Const reference to the description string.
                 */
                const std::string& description() const noexcept {
                    return _param.description();
                }

                /**
                 * @brief Returns the configured help-text metavar string.
                 * @return Const reference to the metavar string (empty if unset).
                 */
                const std::string& metavar() const noexcept { return _metavar; }

                /**
                 * @brief Returns all registered short and long aliases.
                 * @return Const reference to the alias vector.
                 */
                const std::vector<std::string>& aliases() const noexcept {
                    return _aliases;
                }

                /**
                 * @brief Returns the value arity of this argument.
                 * @return `value_count_t` enumerator.
                 */
                value_count_t value_count() const noexcept {
                    return _value_count;
                }

                /**
                 * @brief Checks whether this argument expects value tokens (`value_count() != ZERO`).
                 * @return `true` for non-flag arguments.
                 */
                bool expects_values() const noexcept {
                    return _value_count != value_count_t::ZERO;
                }

                /**
                 * @brief Checks whether this argument is a boolean flag (`value_count() == ZERO`).
                 * @return `true` if flag.
                 */
                bool is_flag() const noexcept {
                    return _value_count == value_count_t::ZERO;
                }

                /**
                 * @brief Checks whether this argument accepts multiple values (`ANY` or `AT_LEAST_ONE`).
                 * @return `true` if multi-value.
                 */
                bool is_multivalue() const noexcept {
                    return _value_count == value_count_t::ANY
                        || _value_count == value_count_t::AT_LEAST_ONE;
                }

                /**
                 * @brief Checks whether this argument is marked required (`ONE` or `AT_LEAST_ONE`).
                 * @return `true` if required.
                 */
                bool required() const noexcept {
                    return _value_count == value_count_t::ONE
                        || _value_count == value_count_t::AT_LEAST_ONE;
                }

                /**
                 * @brief Checks whether a default value was provided for this argument.
                 * @return `true` if a default value exists.
                 */
                bool has_default() const noexcept { return _has_default; }

                /**
                 * @brief Returns a formatted string representation of the default value for help output.
                 * @return Formatted default value (uses enum name when available).
                 */
                std::string default_display() const {
                    if (!_default_display.empty()) {
                        return _default_display;
                    }
                    return _param.format_value();
                }

                /**
                 * @brief Checks whether this argument was explicitly supplied during parsing.
                 * @return `true` if parsed or marked set.
                 */
                bool was_set() const noexcept { return _was_set; }

                /**
                 * @brief Explicitly sets or clears the `was_set()` state.
                 * @param tf New set flag state.
                 */
                void mark_set( bool tf = true ) noexcept { _was_set = tf; }

                /**
                 * @brief Returns the target `Configuration` parameter tag, if bound.
                 * @return Const reference to the bound parameter tag (empty if unbound).
                 */
                const std::string& bound_parameter_tag() const noexcept {
                    return _bound_parameter_tag;
                }

                /**
                 * @brief Checks whether a custom `on_apply` action callback is installed.
                 * @return `true` if a custom action is set.
                 */
                bool has_custom_action() const noexcept {
                    return static_cast<bool>( _action );
                }

                /**
                 * @brief Returns a mutable reference to the underlying `Parameter`.
                 * @return Reference to the internal `Parameter`.
                 */
                Parameter& parameter() noexcept { return _param; }

                /**
                 * @brief Returns a const reference to the underlying `Parameter`.
                 * @return Const reference to the internal `Parameter`.
                 */
                const Parameter& parameter() const noexcept { return _param; }

                /**
                 * @brief Retrieves the underlying parameter's value converted to type `T`.
                 * @tparam T Desired output type.
                 * @return Converted value of type `T`.
                 */
                template<typename T>
                T as() const {
                    return _param.as<T>();
                }

                /**
                 * @brief Retrieves the underlying parameter's value and units as `WithUnits<T>`.
                 * @tparam T Desired underlying value type.
                 * @return `NCPA::units::WithUnits<T>` instance.
                 */
                template<typename T>
                NCPA::units::WithUnits<T> as_with_units() const {
                    return _param.as_with_units<T>();
                }

                /**
                 * @brief Validates presence (if required) and runs all validations on the underlying `Parameter`.
                 * @return `ValidationResult` summarizing any missing-argument or constraint failures.
                 */
                ValidationResult validate() const {
                    if (required() && !_was_set) {
                        return ValidationResult::fail(
                            "Required argument \"--" + tag()
                            + "\" was not provided" );
                    }
                    if (!_was_set && !_has_default) {
                        return ValidationResult::pass();
                    }
                    return _param.validate();
                }

            private:
                Parameter _param;
                value_count_t _value_count = value_count_t::ZERO_OR_ONE;
                std::vector<std::string> _aliases;
                std::string _metavar;
                std::string _bound_parameter_tag;
                std::string _default_display;
                bool _was_set     = false;
                bool _has_default = false;
                parser_fn _parser;
                action_fn _action;

                template<typename T>
                static parser_fn _make_parser( value_count_t vc ) {
                    return [ vc ]( const std::vector<std::string>& tokens,
                                   Parameter& param ) {
                        if (vc == value_count_t::ZERO) {
                            if (tokens.empty()) {
                                param.set( true );
                            } else if (tokens.size() == 1) {
                                param.set_from_string<bool>( tokens[ 0 ] );
                            } else {
                                throw TooManyValues(
                                    "Flag argument \"" + param.tag()
                                    + "\" received too many values" );
                            }
                            return;
                        }

                        if constexpr (NCPA::types::is_std_vector_v<T>) {
                            using Elem = typename T::value_type;
                            if (tokens.empty()) {
                                if (vc == value_count_t::AT_LEAST_ONE) {
                                    throw TooFewValues(
                                        "Argument \"" + param.tag()
                                        + "\" requires at least one value" );
                                }
                                param.set( T {} );
                                return;
                            }
                            if constexpr (std::is_floating_point_v<Elem>
                                          || NCPA::types::is_complex_v<Elem>) {
                                std::string joined
                                    = NCPA::strings::join( tokens, " " );
                                param.set_from_string<T>( joined );
                            } else {
                                T vals;
                                vals.reserve( tokens.size() );
                                for (const auto& tok : tokens) {
                                    vals.push_back(
                                        Parameter::from_string<Elem>( tok )
                                            .template as<Elem>() );
                                }
                                param.set( std::move( vals ) );
                            }
                        } else {
                            if (tokens.empty()) {
                                throw TooFewValues(
                                    "Argument \"" + param.tag()
                                    + "\" requires a value" );
                            }
                            if (tokens.size() == 1) {
                                param.set_from_string<T>( tokens[ 0 ] );
                            } else if constexpr (std::is_floating_point_v<T>
                                                 || NCPA::types::is_complex_v<
                                                     T>) {
                                // Allow spaced units, e.g. "--alt 120 km"
                                std::string joined
                                    = NCPA::strings::join( tokens, " " );
                                param.set_from_string<T>( joined );
                            } else {
                                throw TooManyValues(
                                    "Argument \"" + param.tag()
                                    + "\" accepts only a single value" );
                            }
                        }
                    };
                }
        };

        /**
         * @brief Visual grouping of arguments for structured help formatting.
         *
         * Organizational groups do not affect CLI parsing or validation rules;
         * they control how arguments are arranged under headings by `HelpFormatter`.
         */
        struct ArgumentGroup {
            std::string title;                  ///< Display title of the group.
            std::string description;            ///< Optional introductory paragraph for the group.
            std::vector<std::string> arguments; ///< Ordered list of canonical argument tags belonging to the group.
        };

        /**
         * @brief Single sub-argument entry within an `ArgumentMode`.
         */
        struct ModeMember {
            std::string tag;                       ///< Canonical tag of the mode-scoped sub-argument.
            std::optional<bool> required_override; ///< Optional override of the argument's required flag within this mode.
        };

        /**
         * @brief Flag-triggered operation mode scoping one or more sub-arguments.
         *
         * Sub-arguments listed in `arguments` are only permitted when `flag_tag`
         * is active, and become required if their effective requiredness is `true`.
         */
        struct ArgumentMode {
            std::string flag_tag;              ///< Canonical tag of the boolean trigger flag.
            std::vector<ModeMember> arguments; ///< Ordered sub-arguments governed by this mode.
        };

        /**
         * @brief Registry of external `Argument` definitions, aliases, groups, and operation modes.
         *
         * Maintains insertion order, resolves short and long aliases to canonical
         * tags, manages visual `ArgumentGroup`s and flag-gated `ArgumentMode`s,
         * applies parsed values to a `Configuration`, and validates all active
         * arguments.
         */
        class ArgumentSet {
            public:
                /** @brief Underlying map from canonical argument tag to `Argument`. */
                using map_type = std::map<std::string, Argument, std::less<>>;

                /** @brief Default-constructs an empty argument set. */
                ArgumentSet()                                  = default;
                /** @brief Copy-constructs an argument set. */
                ArgumentSet( const ArgumentSet& )              = default;
                /** @brief Move-constructs an argument set. */
                ArgumentSet( ArgumentSet&& ) noexcept          = default;
                /** @brief Copy-assigns an argument set. */
                ArgumentSet& operator=( const ArgumentSet& )   = default;
                /** @brief Move-assigns an argument set. */
                ArgumentSet& operator=( ArgumentSet&& ) noexcept = default;

                /**
                 * @brief Builds an `ArgumentSet` with one bound argument for every parameter in `cfg`.
                 * @param cfg Source configuration.
                 * @return Newly populated `ArgumentSet`.
                 */
                static ArgumentSet from_configuration(
                    const Configuration& cfg ) {
                    ArgumentSet set;
                    set.add_from_configuration( cfg );
                    return set;
                }

                /**
                 * @brief Adds bound arguments for every parameter in `cfg` to this set.
                 * @param cfg Source configuration.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentSet& add_from_configuration(
                    const Configuration& cfg ) {
                    for (const auto& kv : cfg) {
                        add_argument( Argument::from_parameter( kv.second ) );
                    }
                    return *this;
                }

                /**
                 * @brief Adds or replaces an `Argument` and registers its aliases.
                 * @param arg Argument with a non-empty tag.
                 * @return Mutable reference to the stored `Argument`.
                 * @throws UnnamedParameter If `arg.tag()` is empty.
                 */
                Argument& add_argument( Argument arg ) {
                    if (arg.tag().empty()) {
                        throw UnnamedParameter(
                            "Attempted to add nameless argument" );
                    }
                    std::string key = arg.tag();
                    bool existed    = ( _args.find( key ) != _args.end() );
                    auto aliases    = arg.aliases();
                    _args[ key ]    = std::move( arg );
                    if (!existed) {
                        _key_order.push_back( key );
                    }
                    for (const auto& al : aliases) {
                        _alias_map[ al ] = key;
                    }
                    return _args.at( key );
                }

                /**
                 * @brief Adds a boolean flag argument (`Argument::flag`).
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param default_val Default boolean state.
                 * @return Mutable reference to the stored `Argument`.
                 */
                Argument& add_flag( std::string_view tag,
                                    std::string_view description = "",
                                    bool default_val             = false ) {
                    return add_argument(
                        Argument::flag( tag, description, default_val ) );
                }

                /**
                 * @brief Adds a standard `--help` / `-h` flag argument.
                 * @param tag Canonical flag tag (defaults to `"help"`).
                 * @return Mutable reference to the stored help `Argument`.
                 */
                Argument& add_help_flag( std::string_view tag = "help" ) {
                    return add_argument(
                        Argument::flag( tag, "Display help text and exit" )
                            .add_alias( "h" ) );
                }

                /**
                 * @brief Adds an optional single-value argument without a default value.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @return Mutable reference to the stored `Argument`.
                 */
                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description = "" ) {
                    return add_argument(
                        Argument::single<T>( tag, description, false ) );
                }

                /**
                 * @brief Adds an optional single-value argument with a default value.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param default_val Default value.
                 * @return Mutable reference to the stored `Argument`.
                 */
                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description,
                                        T default_val ) {
                    return add_argument( Argument::single<T>(
                        tag, description, std::move( default_val ), false ) );
                }

                /**
                 * @brief Adds a required single-value argument.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @return Mutable reference to the stored `Argument`.
                 */
                template<typename T>
                Argument& add_required( std::string_view tag,
                                        std::string_view description = "" ) {
                    return add_argument(
                        Argument::single<T>( tag, description, true ) );
                }

                /**
                 * @brief Adds a multi-value argument without a default vector.
                 * @tparam Elem Element type of the parsed vector.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param required If `true`, requires at least one value.
                 * @return Mutable reference to the stored `Argument`.
                 */
                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description = "",
                                          bool required = false ) {
                    return add_argument(
                        Argument::multi<Elem>( tag, description, required ) );
                }

                /**
                 * @brief Adds a multi-value argument with default elements.
                 * @tparam Elem Element type of the parsed vector.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param default_vals Default vector elements.
                 * @param required If `true`, requires at least one value.
                 * @return Mutable reference to the stored `Argument`.
                 */
                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description,
                                          std::vector<Elem> default_vals,
                                          bool required = false ) {
                    return add_argument( Argument::multi<Elem>(
                        tag, description, std::move( default_vals ),
                        required ) );
                }

                /**
                 * @brief Registers a short or long alias for an existing argument.
                 * @param canonical_tag Existing argument name or alias.
                 * @param alias New alias name (without leading dashes).
                 * @return Reference to `*this` for method chaining.
                 * @throws ArgumentNotDefined If `canonical_tag` is not defined.
                 */
                ArgumentSet& add_alias( std::string_view canonical_tag,
                                        std::string_view alias ) {
                    Argument& a = argument( canonical_tag );
                    a.add_alias( alias );
                    _alias_map[ std::string( alias ) ] = a.tag();
                    return *this;
                }

                /**
                 * @brief Adds an existing argument to a visual `ArgumentGroup` (creating the group if needed).
                 * @param title Group title.
                 * @param tag Existing argument name or alias.
                 * @return Reference to `*this` for method chaining.
                 * @throws ArgumentNotDefined If `tag` is not defined.
                 */
                ArgumentSet& add_to_group( std::string_view title,
                                           std::string_view tag ) {
                    std::string canonical = resolve_name( tag );
                    ArgumentGroup& grp    = _get_or_create_group( title );
                    if (std::find( grp.arguments.begin(), grp.arguments.end(),
                                   canonical )
                        == grp.arguments.end()) {
                        grp.arguments.push_back( std::move( canonical ) );
                    }
                    return *this;
                }

                /**
                 * @brief Creates or appends to an organizational group with a list of argument tags.
                 * @param title Group title.
                 * @param tags Existing argument tags or aliases to include in the group.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentSet& add_group(
                    std::string_view title,
                    const std::vector<std::string>& tags ) {
                    (void)_get_or_create_group( title );
                    for (const auto& tag : tags) {
                        add_to_group( title, tag );
                    }
                    return *this;
                }

                /**
                 * @brief Creates or appends to an organizational group with a description and argument tags.
                 * @param title Group title.
                 * @param description Introductory group description shown in help output.
                 * @param tags Existing argument tags or aliases to include in the group.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentSet& add_group(
                    std::string_view title, std::string_view description,
                    const std::vector<std::string>& tags ) {
                    ArgumentGroup& grp = _get_or_create_group( title );
                    if (!description.empty()) {
                        grp.description = std::string( description );
                    }
                    for (const auto& tag : tags) {
                        add_to_group( title, tag );
                    }
                    return *this;
                }

                /**
                 * @brief Returns a fluent `ArgumentGroupBuilder` for creating or extending a visual group.
                 * @param title Group title.
                 * @param description Optional group description.
                 * @return `ArgumentGroupBuilder` bound to this `ArgumentSet`.
                 */
                inline ArgumentGroupBuilder group(
                    std::string_view title, std::string_view description = "" );

                /**
                 * @brief Returns all defined organizational groups in creation order.
                 * @return Const reference to the vector of `ArgumentGroup` objects.
                 */
                const std::vector<ArgumentGroup>& groups() const noexcept {
                    return _groups;
                }

                /**
                 * @brief Checks whether any organizational groups have been defined.
                 * @return `true` if at least one group exists.
                 */
                bool has_groups() const noexcept { return !_groups.empty(); }

                /**
                 * @brief Checks whether a group with the given title exists.
                 * @param title Group title to search for.
                 * @return `true` if found.
                 */
                bool has_group( std::string_view title ) const {
                    for (const auto& grp : _groups) {
                        if (grp.title == title) {
                            return true;
                        }
                    }
                    return false;
                }

                /**
                 * @brief Looks up an organizational group by exact title.
                 * @param title Group title.
                 * @return Const reference to the matching `ArgumentGroup`.
                 * @throws std::out_of_range If no group with `title` exists.
                 */
                const ArgumentGroup& find_group(
                    std::string_view title ) const {
                    for (const auto& grp : _groups) {
                        if (grp.title == title) {
                            return grp;
                        }
                    }
                    throw std::out_of_range( "Argument group \""
                                             + std::string( title )
                                             + "\" not defined" );
                }

                /**
                 * @brief Checks whether an argument belongs to any organizational group.
                 * @param name Argument tag or alias.
                 * @return `true` if `name` is defined and listed in at least one group.
                 */
                bool is_in_any_group( std::string_view name ) const {
                    if (!contains( name )) {
                        return false;
                    }
                    std::string canonical = resolve_name( name );
                    for (const auto& grp : _groups) {
                        if (std::find( grp.arguments.begin(),
                                       grp.arguments.end(), canonical )
                            != grp.arguments.end()) {
                            return true;
                        }
                    }
                    return false;
                }

                /**
                 * @brief Associates an existing sub-argument with a flag-triggered operation mode.
                 * @param flag_tag Tag or alias of an existing boolean flag argument acting as mode trigger.
                 * @param sub_tag Tag or alias of an existing sub-argument scoped to this mode.
                 * @param required_override Optional override of whether `sub_tag` is required when this mode is active.
                 * @return Reference to `*this` for method chaining.
                 * @throws ArgumentNotDefined If `flag_tag` or `sub_tag` is not defined.
                 * @throws std::invalid_argument If `flag_tag` is not a flag or adding `sub_tag` would form a cycle.
                 */
                ArgumentSet& add_to_mode(
                    std::string_view flag_tag, std::string_view sub_tag,
                    std::optional<bool> required_override = std::nullopt ) {
                    std::string canonical_flag = resolve_name( flag_tag );
                    if (!_args.at( canonical_flag ).is_flag()) {
                        throw std::invalid_argument(
                            "Mode trigger \"--" + canonical_flag
                            + "\" must be a flag argument" );
                    }
                    std::string canonical_sub = resolve_name( sub_tag );
                    if (canonical_flag == canonical_sub
                        || _is_descendant_mode( canonical_sub,
                                                canonical_flag )) {
                        throw std::invalid_argument(
                            "Cyclic mode dependency between \"--"
                            + canonical_flag + "\" and \"--" + canonical_sub
                            + "\"" );
                    }
                    ArgumentMode& m = _get_or_create_mode( canonical_flag );
                    for (auto& mem : m.arguments) {
                        if (mem.tag == canonical_sub) {
                            if (required_override.has_value()) {
                                mem.required_override = required_override;
                            }
                            return *this;
                        }
                    }
                    m.arguments.push_back(
                        ModeMember { std::move( canonical_sub ),
                                     required_override } );
                    return *this;
                }

                /**
                 * @brief Defines or extends an operation mode on an existing flag with sub-argument tags.
                 * @param flag_tag Existing boolean flag tag or alias.
                 * @param sub_tags Existing argument tags or aliases scoped to this mode.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::invalid_argument If `flag_tag` is not a flag or a cyclic dependency is created.
                 */
                ArgumentSet& add_mode(
                    std::string_view flag_tag,
                    const std::vector<std::string>& sub_tags ) {
                    std::string canonical_flag = resolve_name( flag_tag );
                    if (!_args.at( canonical_flag ).is_flag()) {
                        throw std::invalid_argument(
                            "Mode trigger \"--" + canonical_flag
                            + "\" must be a flag argument" );
                    }
                    (void)_get_or_create_mode( canonical_flag );
                    for (const auto& sub : sub_tags) {
                        add_to_mode( canonical_flag, sub );
                    }
                    return *this;
                }

                /**
                 * @brief Defines or extends an operation mode, creating the trigger flag if absent.
                 * @param flag_tag Mode trigger flag tag (or existing flag alias).
                 * @param description Description applied to the trigger flag.
                 * @param sub_tags Existing argument tags or aliases scoped to this mode.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::invalid_argument If an existing `flag_tag` is not a flag or a cycle is created.
                 */
                ArgumentSet& add_mode(
                    std::string_view flag_tag, std::string_view description,
                    const std::vector<std::string>& sub_tags ) {
                    std::string canonical_flag;
                    if (contains( flag_tag )) {
                        canonical_flag = resolve_name( flag_tag );
                        if (!_args.at( canonical_flag ).is_flag()) {
                            throw std::invalid_argument(
                                "Mode trigger \"--" + canonical_flag
                                + "\" must be a flag argument" );
                        }
                        if (!description.empty()) {
                            _args.at( canonical_flag )
                                .set_description( description );
                        }
                    } else {
                        canonical_flag
                            = add_flag( flag_tag, description ).tag();
                    }
                    (void)_get_or_create_mode( canonical_flag );
                    for (const auto& sub : sub_tags) {
                        add_to_mode( canonical_flag, sub );
                    }
                    return *this;
                }

                /**
                 * @brief Returns a fluent `ArgumentModeBuilder` for defining or extending an operation mode.
                 *
                 * Creates the trigger flag if it does not already exist.
                 *
                 * @param flag_tag Mode trigger flag tag (or existing flag alias).
                 * @param description Optional description for the mode trigger flag.
                 * @return `ArgumentModeBuilder` bound to this `ArgumentSet`.
                 * @throws std::invalid_argument If an existing `flag_tag` is not a boolean flag.
                 */
                inline ArgumentModeBuilder mode(
                    std::string_view flag_tag,
                    std::string_view description = "" );

                /**
                 * @brief Returns all defined operation modes in creation order.
                 * @return Const reference to the vector of `ArgumentMode` definitions.
                 */
                const std::vector<ArgumentMode>& modes() const noexcept {
                    return _modes;
                }

                /**
                 * @brief Checks whether any operation modes have been defined.
                 * @return `true` if at least one mode exists.
                 */
                bool has_modes() const noexcept { return !_modes.empty(); }

                /**
                 * @brief Finds the `ArgumentMode` triggered by `flag_tag`, if any.
                 * @param flag_tag Flag name or alias.
                 * @return Pointer to the matching `ArgumentMode`, or `nullptr` if not a mode flag.
                 */
                const ArgumentMode *find_mode(
                    std::string_view flag_tag ) const {
                    if (!contains( flag_tag )) {
                        return nullptr;
                    }
                    std::string canonical = resolve_name( flag_tag );
                    for (const auto& m : _modes) {
                        if (m.flag_tag == canonical) {
                            return &m;
                        }
                    }
                    return nullptr;
                }

                /**
                 * @brief Checks whether `name` is the trigger flag of any defined operation mode.
                 * @param name Argument tag or alias.
                 * @return `true` if `name` triggers a mode.
                 */
                bool is_mode_flag( std::string_view name ) const {
                    return find_mode( name ) != nullptr;
                }

                /**
                 * @brief Checks whether a mode trigger flag is currently active (true and allowed by any parent mode).
                 * @param flag_tag Flag name or alias.
                 * @return `true` if the flag is set to `true` and any enclosing parent modes are also active.
                 * @throws ArgumentNotDefined If `flag_tag` is not defined.
                 */
                bool is_mode_active( std::string_view flag_tag ) const {
                    std::string canonical = resolve_name( flag_tag );
                    if (!_args.at( canonical ).is_flag()) {
                        return false;
                    }
                    if (!_args.at( canonical ).as<bool>()) {
                        return false;
                    }
                    return is_argument_allowed( canonical );
                }

                /**
                 * @brief Returns all parent mode trigger flags that scope the given argument.
                 * @param name Argument tag or alias.
                 * @return Vector of canonical parent mode flag tags (empty if top-level).
                 */
                std::vector<std::string> parent_modes(
                    std::string_view name ) const {
                    std::vector<std::string> out;
                    if (!contains( name )) {
                        return out;
                    }
                    std::string canonical = resolve_name( name );
                    for (const auto& m : _modes) {
                        for (const auto& mem : m.arguments) {
                            if (mem.tag == canonical) {
                                out.push_back( m.flag_tag );
                                break;
                            }
                        }
                    }
                    return out;
                }

                /**
                 * @brief Checks whether an argument is scoped to at least one operation mode.
                 * @param name Argument tag or alias.
                 * @return `true` if `parent_modes(name)` is non-empty.
                 */
                bool is_mode_argument( std::string_view name ) const {
                    return !parent_modes( name ).empty();
                }

                /**
                 * @brief Checks whether `arg_name` is effectively required when mode `flag_tag` is active.
                 * @param flag_tag Mode trigger flag tag or alias.
                 * @param arg_name Sub-argument tag or alias.
                 * @return `true` if `arg_name` belongs to `flag_tag` and its override (or base) requiredness is `true`.
                 */
                bool is_required_in_mode( std::string_view flag_tag,
                                          std::string_view arg_name ) const {
                    const ArgumentMode *m = find_mode( flag_tag );
                    if (m == nullptr || !contains( arg_name )) {
                        return false;
                    }
                    std::string canonical = resolve_name( arg_name );
                    for (const auto& mem : m->arguments) {
                        if (mem.tag == canonical) {
                            return mem.required_override.value_or(
                                _args.at( canonical ).required() );
                        }
                    }
                    return false;
                }

                /**
                 * @brief Checks whether an argument is currently allowed given active operation modes.
                 * @param name Argument tag or alias.
                 * @return `true` if top-level or at least one parent mode is active.
                 * @throws ArgumentNotDefined If `name` is not defined.
                 */
                bool is_argument_allowed( std::string_view name ) const {
                    std::string canonical = resolve_name( name );
                    auto parents          = parent_modes( canonical );
                    if (parents.empty()) {
                        return true;
                    }
                    for (const auto& p : parents) {
                        if (is_mode_active( p )) {
                            return true;
                        }
                    }
                    return false;
                }

                /**
                 * @brief Returns all currently active modes that require `name`.
                 * @param name Argument tag or alias.
                 * @return Vector of active parent mode flag tags requiring `name`.
                 * @throws ArgumentNotDefined If `name` is not defined.
                 */
                std::vector<std::string> active_requiring_modes(
                    std::string_view name ) const {
                    std::vector<std::string> out;
                    std::string canonical = resolve_name( name );
                    for (const auto& m : _modes) {
                        for (const auto& mem : m.arguments) {
                            if (mem.tag == canonical) {
                                bool req = mem.required_override.value_or(
                                    _args.at( canonical ).required() );
                                if (req && is_mode_active( m.flag_tag )) {
                                    out.push_back( m.flag_tag );
                                }
                                break;
                            }
                        }
                    }
                    return out;
                }

                /**
                 * @brief Checks whether an argument is currently required, taking active modes into account.
                 * @param name Argument tag or alias.
                 * @return `true` if top-level required, or required by at least one active mode.
                 * @throws ArgumentNotDefined If `name` is not defined.
                 */
                bool is_argument_required( std::string_view name ) const {
                    std::string canonical = resolve_name( name );
                    if (!is_mode_argument( canonical )) {
                        return _args.at( canonical ).required();
                    }
                    return !active_requiring_modes( canonical ).empty();
                }

                /**
                 * @brief Returns top-level argument keys that belong to neither a group nor a parent mode.
                 * @return Ordered vector of canonical argument tags.
                 */
                std::vector<std::string> ungrouped_keys() const {
                    std::vector<std::string> out;
                    out.reserve( _key_order.size() );
                    for (const auto& key : _key_order) {
                        if (!is_in_any_group( key )
                            && !is_mode_argument( key )) {
                            out.push_back( key );
                        }
                    }
                    return out;
                }

                /**
                 * @brief Checks whether `name` matches any defined argument tag or alias.
                 * @param name Canonical tag or alias (without leading dashes).
                 * @return `true` if recognized.
                 */
                bool contains( std::string_view name ) const {
                    if (_args.find( name ) != _args.end()) {
                        return true;
                    }
                    if (_alias_map.find( name ) != _alias_map.end()) {
                        return true;
                    }
                    for (const auto& kv : _args) {
                        for (const auto& al : kv.second.aliases()) {
                            if (al == name) {
                                return true;
                            }
                        }
                    }
                    return false;
                }

                /**
                 * @brief Resolves a canonical tag or alias to its canonical argument tag.
                 * @param name Argument tag or alias.
                 * @return Canonical tag string.
                 * @throws ArgumentNotDefined If `name` does not match any argument or alias.
                 */
                std::string resolve_name( std::string_view name ) const {
                    auto it = _args.find( name );
                    if (it != _args.end()) {
                        return it->first;
                    }
                    auto ait = _alias_map.find( name );
                    if (ait != _alias_map.end()) {
                        return ait->second;
                    }
                    for (const auto& kv : _args) {
                        for (const auto& al : kv.second.aliases()) {
                            if (al == name) {
                                return kv.first;
                            }
                        }
                    }
                    throw ArgumentNotDefined( "Argument \""
                                              + std::string( name )
                                              + "\" not defined" );
                }

                /**
                 * @brief Retrieves a mutable reference to an argument by tag or alias.
                 * @param name Canonical tag or alias.
                 * @return Mutable reference to the `Argument`.
                 * @throws ArgumentNotDefined If `name` is not defined.
                 */
                Argument& argument( std::string_view name ) {
                    std::string key = resolve_name( name );
                    return _args.at( key );
                }

                /**
                 * @brief Retrieves a const reference to an argument by tag or alias.
                 * @param name Canonical tag or alias.
                 * @return Const reference to the `Argument`.
                 * @throws ArgumentNotDefined If `name` is not defined.
                 */
                const Argument& argument( std::string_view name ) const {
                    std::string key = resolve_name( name );
                    return _args.at( key );
                }

                /**
                 * @brief Returns the underlying map of canonical tags to `Argument` objects.
                 * @return Const reference to the argument map.
                 */
                const map_type& arguments() const noexcept { return _args; }

                /**
                 * @brief Returns all canonical argument tags in insertion order.
                 * @return Const reference to the ordered key vector.
                 */
                const std::vector<std::string>& keys() const noexcept {
                    return _key_order;
                }

                /**
                 * @brief Returns the number of defined arguments.
                 * @return Argument count.
                 */
                size_t count() const noexcept { return _args.size(); }

                /**
                 * @brief Checks whether no arguments have been defined.
                 * @return `true` if empty.
                 */
                bool empty() const noexcept { return _args.empty(); }

                /**
                 * @brief Applies all set arguments to `cfg` in insertion order.
                 * @param cfg Destination `Configuration`.
                 */
                void apply_to( Configuration& cfg ) const {
                    for (const auto& key : _key_order) {
                        _args.at( key ).apply_to( cfg );
                    }
                }

                /**
                 * @brief Applies set arguments to `cfg` in an explicit key order (e.g., CLI appearance order).
                 * @param cfg Destination `Configuration`.
                 * @param order Ordered list of canonical argument tags to apply.
                 */
                void apply_to( Configuration& cfg,
                               const std::vector<std::string>& order ) const {
                    for (const auto& key : order) {
                        auto it = _args.find( key );
                        if (it != _args.end()) {
                            it->second.apply_to( cfg );
                        }
                    }
                }

                /**
                 * @brief Validates all arguments, enforcing mode scoping, required arguments, and parameter constraints.
                 * @return Aggregated `ValidationResult`.
                 */
                ValidationResult validate() const {
                    ValidationResult result = ValidationResult::pass();
                    for (const auto& key : _key_order) {
                        const Argument& a = _args.at( key );
                        if (!is_mode_argument( key )) {
                            result.merge( a.validate() );
                            continue;
                        }
                        if (a.was_set() && !is_argument_allowed( key )) {
                            auto parents = parent_modes( key );
                            if (parents.size() == 1) {
                                result.merge( ValidationResult::fail(
                                    "Argument \"--" + key + "\" requires \"--"
                                    + parents[ 0 ] + "\"" ) );
                            } else {
                                std::string msg = "Argument \"--" + key
                                                + "\" requires one of: ";
                                for (size_t i = 0; i < parents.size(); ++i) {
                                    if (i > 0) {
                                        msg += ", ";
                                    }
                                    msg += "--" + parents[ i ];
                                }
                                result.merge( ValidationResult::fail( msg ) );
                            }
                            continue;
                        }
                        auto req_modes = active_requiring_modes( key );
                        if (!req_modes.empty() && !a.was_set()) {
                            if (req_modes.size() == 1) {
                                result.merge( ValidationResult::fail(
                                    "Required argument \"--" + key
                                    + "\" (for mode \"--" + req_modes[ 0 ]
                                    + "\") was not provided" ) );
                            } else {
                                std::string msg = "Required argument \"--"
                                                + key
                                                + "\" (for active modes: ";
                                for (size_t i = 0; i < req_modes.size(); ++i) {
                                    if (i > 0) {
                                        msg += ", ";
                                    }
                                    msg += "--" + req_modes[ i ];
                                }
                                msg += ") was not provided";
                                result.merge( ValidationResult::fail( msg ) );
                            }
                            continue;
                        }
                        if (!a.was_set() && !is_argument_allowed( key )) {
                            continue;
                        }
                        if (a.was_set() || a.has_default()) {
                            result.merge( a.parameter().validate() );
                        }
                    }
                    return result;
                }

            private:
                map_type _args;
                std::map<std::string, std::string, std::less<>> _alias_map;
                std::vector<std::string> _key_order;
                std::vector<ArgumentGroup> _groups;
                std::vector<ArgumentMode> _modes;

                ArgumentGroup& _get_or_create_group( std::string_view title ) {
                    for (auto& grp : _groups) {
                        if (grp.title == title) {
                            return grp;
                        }
                    }
                    _groups.push_back(
                        ArgumentGroup { std::string( title ), "", {} } );
                    return _groups.back();
                }

                ArgumentMode& _get_or_create_mode(
                    const std::string& canonical_flag ) {
                    for (auto& m : _modes) {
                        if (m.flag_tag == canonical_flag) {
                            return m;
                        }
                    }
                    _modes.push_back( ArgumentMode { canonical_flag, {} } );
                    return _modes.back();
                }

                bool _is_descendant_mode( const std::string& start,
                                          const std::string& target ) const {
                    std::set<std::string> visited;
                    std::vector<std::string> stack { start };
                    while (!stack.empty()) {
                        std::string cur = std::move( stack.back() );
                        stack.pop_back();
                        if (!visited.insert( cur ).second) {
                            continue;
                        }
                        const ArgumentMode *m = find_mode( cur );
                        if (m == nullptr) {
                            continue;
                        }
                        for (const auto& mem : m->arguments) {
                            if (mem.tag == target) {
                                return true;
                            }
                            stack.push_back( mem.tag );
                        }
                    }
                    return false;
                }
        };

        /**
         * @brief Fluent builder for attaching sub-arguments and nested modes to an operation mode.
         *
         * Obtained via `ArgumentSet::mode()` or `ArgumentGroupBuilder::add_mode()`.
         * Every argument added through this builder is registered in the owning
         * `ArgumentSet` and scoped to `flag_tag()`.
         */
        class ArgumentModeBuilder {
            public:
                /**
                 * @brief Constructs a mode builder bound to an `ArgumentSet` and mode trigger tag.
                 * @param set Non-owning pointer to the owning `ArgumentSet`.
                 * @param flag_tag Canonical tag of the mode trigger flag.
                 */
                ArgumentModeBuilder( ArgumentSet *set,
                                     std::string flag_tag ) :
                    _set { set }, _flag_tag { std::move( flag_tag ) } {}

                /**
                 * @brief Returns the canonical tag of this mode's trigger flag.
                 * @return Const reference to the flag tag.
                 */
                const std::string& flag_tag() const noexcept {
                    return _flag_tag;
                }

                /**
                 * @brief Adds an existing argument to this mode.
                 * @param tag Existing argument tag or alias.
                 * @param required_override Optional override of whether `tag` is required in this mode.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentModeBuilder& add(
                    std::string_view tag,
                    std::optional<bool> required_override = std::nullopt ) {
                    _set->add_to_mode( _flag_tag, tag, required_override );
                    return *this;
                }

                /**
                 * @brief Adds multiple existing arguments to this mode.
                 * @param tags Vector of existing argument tags or aliases.
                 * @param required_override Optional requiredness override applied to all listed tags.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentModeBuilder& add(
                    const std::vector<std::string>& tags,
                    std::optional<bool> required_override = std::nullopt ) {
                    for (const auto& tag : tags) {
                        _set->add_to_mode( _flag_tag, tag, required_override );
                    }
                    return *this;
                }

                /**
                 * @brief Adds a new `Argument` to the `ArgumentSet` and scopes it to this mode.
                 * @param arg Argument to add.
                 * @param required_override Optional override of requiredness within this mode.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                Argument& add_argument(
                    Argument arg,
                    std::optional<bool> required_override = std::nullopt ) {
                    Argument& a = _set->add_argument( std::move( arg ) );
                    _set->add_to_mode( _flag_tag, a.tag(), required_override );
                    return a;
                }

                /**
                 * @brief Adds a new boolean flag scoped to this mode.
                 * @param tag Canonical flag tag.
                 * @param description Help description.
                 * @param default_val Default boolean state.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                Argument& add_flag( std::string_view tag,
                                    std::string_view description = "",
                                    bool default_val             = false ) {
                    Argument& a
                        = _set->add_flag( tag, description, default_val );
                    _set->add_to_mode( _flag_tag, a.tag(), false );
                    return a;
                }

                /**
                 * @brief Adds a new optional single-value argument scoped to this mode.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description = "" ) {
                    Argument& a = _set->add_optional<T>( tag, description );
                    _set->add_to_mode( _flag_tag, a.tag(), false );
                    return a;
                }

                /**
                 * @brief Adds a new optional single-value argument with a default value scoped to this mode.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param default_val Default value.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description,
                                        T default_val ) {
                    Argument& a = _set->add_optional<T>(
                        tag, description, std::move( default_val ) );
                    _set->add_to_mode( _flag_tag, a.tag(), false );
                    return a;
                }

                /**
                 * @brief Adds a new single-value argument that is required whenever this mode is active.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename T>
                Argument& add_required( std::string_view tag,
                                        std::string_view description = "" ) {
                    Argument& a = _set->add_required<T>( tag, description );
                    _set->add_to_mode( _flag_tag, a.tag(), true );
                    return a;
                }

                /**
                 * @brief Adds a new multi-value argument scoped to this mode.
                 * @tparam Elem Element type of the parsed vector.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param required If `true`, requires at least one value when this mode is active.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description = "",
                                          bool required = false ) {
                    Argument& a = _set->add_multivalue<Elem>( tag, description,
                                                              required );
                    _set->add_to_mode( _flag_tag, a.tag(), required );
                    return a;
                }

                /**
                 * @brief Adds a new multi-value argument with default elements scoped to this mode.
                 * @tparam Elem Element type of the parsed vector.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param default_vals Default vector elements.
                 * @param required If `true`, requires at least one value when this mode is active.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description,
                                          std::vector<Elem> default_vals,
                                          bool required = false ) {
                    Argument& a = _set->add_multivalue<Elem>(
                        tag, description, std::move( default_vals ),
                        required );
                    _set->add_to_mode( _flag_tag, a.tag(), required );
                    return a;
                }

                /**
                 * @brief Creates a nested sub-mode whose trigger flag is only allowed when this mode is active.
                 * @param nested_flag_tag Trigger flag tag for the nested mode.
                 * @param description Optional description for the nested mode flag.
                 * @return `ArgumentModeBuilder` for the nested child mode.
                 */
                ArgumentModeBuilder add_mode(
                    std::string_view nested_flag_tag,
                    std::string_view description = "" ) {
                    ArgumentModeBuilder child
                        = _set->mode( nested_flag_tag, description );
                    _set->add_to_mode( _flag_tag, child.flag_tag(), false );
                    return child;
                }

            private:
                ArgumentSet *_set;
                std::string _flag_tag;
        };

        /**
         * @brief Fluent builder for populating a visual `ArgumentGroup`.
         *
         * Obtained via `ArgumentSet::group()`. Arguments and modes added
         * through this builder are registered in the owning `ArgumentSet` and
         * listed under `title()` when formatted by `HelpFormatter`.
         */
        class ArgumentGroupBuilder {
            public:
                /**
                 * @brief Constructs a group builder bound to an `ArgumentSet` and group title.
                 * @param set Non-owning pointer to the owning `ArgumentSet`.
                 * @param title Group heading title.
                 */
                ArgumentGroupBuilder( ArgumentSet *set, std::string title ) :
                    _set { set }, _title { std::move( title ) } {}

                /**
                 * @brief Returns the title of this organizational group.
                 * @return Const reference to the group title.
                 */
                const std::string& title() const noexcept { return _title; }

                /**
                 * @brief Sets or updates the introductory description for this group.
                 * @param description Group description text.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentGroupBuilder& set_description(
                    std::string_view description ) {
                    _set->add_group( _title, description, {} );
                    return *this;
                }

                /**
                 * @brief Adds an existing argument tag or alias to this group.
                 * @param tag Existing argument tag or alias.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentGroupBuilder& add( std::string_view tag ) {
                    _set->add_to_group( _title, tag );
                    return *this;
                }

                /**
                 * @brief Adds multiple existing argument tags or aliases to this group.
                 * @param tags Vector of existing argument tags or aliases.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentGroupBuilder& add(
                    const std::vector<std::string>& tags ) {
                    _set->add_group( _title, tags );
                    return *this;
                }

                /**
                 * @brief Adds a new `Argument` to the `ArgumentSet` and places it in this group.
                 * @param arg Argument to add.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                Argument& add_argument( Argument arg ) {
                    Argument& a = _set->add_argument( std::move( arg ) );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                /**
                 * @brief Adds a new boolean flag to the `ArgumentSet` and places it in this group.
                 * @param tag Canonical flag tag.
                 * @param description Help description.
                 * @param default_val Default boolean state.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                Argument& add_flag( std::string_view tag,
                                    std::string_view description = "",
                                    bool default_val             = false ) {
                    Argument& a
                        = _set->add_flag( tag, description, default_val );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                /**
                 * @brief Adds a new optional single-value argument to the `ArgumentSet` and this group.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description = "" ) {
                    Argument& a = _set->add_optional<T>( tag, description );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                /**
                 * @brief Adds a new optional single-value argument with a default to the `ArgumentSet` and this group.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param default_val Default value.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description,
                                        T default_val ) {
                    Argument& a = _set->add_optional<T>(
                        tag, description, std::move( default_val ) );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                /**
                 * @brief Adds a new required single-value argument to the `ArgumentSet` and this group.
                 * @tparam T Expected value type.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename T>
                Argument& add_required( std::string_view tag,
                                        std::string_view description = "" ) {
                    Argument& a = _set->add_required<T>( tag, description );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                /**
                 * @brief Adds a new multi-value argument to the `ArgumentSet` and this group.
                 * @tparam Elem Element type of the parsed vector.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param required If `true`, requires at least one value.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description = "",
                                          bool required = false ) {
                    Argument& a = _set->add_multivalue<Elem>( tag, description,
                                                              required );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                /**
                 * @brief Adds a new multi-value argument with default elements to the `ArgumentSet` and this group.
                 * @tparam Elem Element type of the parsed vector.
                 * @param tag Canonical argument tag.
                 * @param description Help description.
                 * @param default_vals Default vector elements.
                 * @param required If `true`, requires at least one value.
                 * @return Mutable reference to the newly stored `Argument`.
                 */
                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description,
                                          std::vector<Elem> default_vals,
                                          bool required = false ) {
                    Argument& a = _set->add_multivalue<Elem>(
                        tag, description, std::move( default_vals ),
                        required );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                /**
                 * @brief Creates or opens an operation mode and places its trigger flag in this group.
                 * @param flag_tag Mode trigger flag tag.
                 * @param description Optional description for the trigger flag.
                 * @return `ArgumentModeBuilder` for attaching sub-arguments to the mode.
                 */
                ArgumentModeBuilder add_mode(
                    std::string_view flag_tag,
                    std::string_view description = "" ) {
                    ArgumentModeBuilder m
                        = _set->mode( flag_tag, description );
                    _set->add_to_group( _title, m.flag_tag() );
                    return m;
                }

                /**
                 * @brief Registers an existing mode trigger flag with sub-tags and places the flag in this group.
                 * @param flag_tag Existing mode trigger flag tag or alias.
                 * @param sub_tags Existing sub-argument tags scoped to the mode.
                 * @return Reference to `*this` for method chaining.
                 */
                ArgumentGroupBuilder& add_mode(
                    std::string_view flag_tag,
                    const std::vector<std::string>& sub_tags ) {
                    _set->add_mode( flag_tag, sub_tags );
                    _set->add_to_group( _title, flag_tag );
                    return *this;
                }

            private:
                ArgumentSet *_set;
                std::string _title;
        };

        inline ArgumentGroupBuilder ArgumentSet::group(
            std::string_view title, std::string_view description ) {
            ArgumentGroup& grp = _get_or_create_group( title );
            if (!description.empty()) {
                grp.description = std::string( description );
            }
            return ArgumentGroupBuilder( this, grp.title );
        }

        inline ArgumentModeBuilder ArgumentSet::mode(
            std::string_view flag_tag, std::string_view description ) {
            std::string canonical_flag;
            if (contains( flag_tag )) {
                canonical_flag = resolve_name( flag_tag );
                if (!_args.at( canonical_flag ).is_flag()) {
                    throw std::invalid_argument(
                        "Mode trigger \"--" + canonical_flag
                        + "\" must be a flag argument" );
                }
                if (!description.empty()) {
                    _args.at( canonical_flag ).set_description( description );
                }
            } else {
                canonical_flag = add_flag( flag_tag, description ).tag();
            }
            (void)_get_or_create_mode( canonical_flag );
            return ArgumentModeBuilder( this, canonical_flag );
        }

    }  // namespace config
}  // namespace NCPA

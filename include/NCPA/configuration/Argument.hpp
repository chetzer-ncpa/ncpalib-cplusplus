/**
 * @file Argument.hpp
 * @brief External input argument definitions (`Argument` and `ArgumentSet`)
 *        bridging command-line/external options with `Configuration`.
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
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 *
 * using namespace NCPA::config;
 * using namespace NCPA::units;
 *
 * // 1. Generate an ArgumentSet from a Configurable object's Configuration:
 * ArgumentSet args = ArgumentSet::from_configuration( cfg );
 * args.add_alias( "altitude", "a" );
 * args.add_help_flag();
 *
 * // 2. Add a required standalone argument and a preprocessing argument:
 * args.add_required<std::string>( "input", "Input atmosphere file" )
 *     .add_alias( "i" )
 *     .set_metavar( "FILE" );
 *
 * args.add_argument(
 *     Argument::single<std::string>( "preset", "Solver preset (fast|accurate)" )
 *         .on_apply( []( const Argument& a, Configuration& c ) {
 *             if (a.as<std::string>() == "fast") {
 *                 c.set( "iterations", 25 );
 *             }
 *         } ) );
 *
 * // 3. Parse CLI tokens and apply updates to Configuration in CLI order:
 * CommandLineParser parser( argc, argv );
 * ArgumentParseResult res = parser.parse_and_apply( args, cfg );
 * if (res.help_requested()) {
 *     std::cout << format_help_text( args );
 * } else if (!res.ok()) {
 *     std::cerr << res.summary( "\n" ) << '\n';
 * }
 * @endcode
 *
 * @see ArgumentParser.hpp for `CommandLineParser`.
 * @see HelpFormatter.hpp for generating help text from `ArgumentSet`.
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

        class Argument {
            public:
                using parser_fn
                    = std::function<void( const std::vector<std::string>&,
                                          Parameter& )>;
                using action_fn
                    = std::function<void( const Argument&, Configuration& )>;

                Argument()                             = default;
                Argument( const Argument& )            = default;
                Argument( Argument&& ) noexcept        = default;
                Argument& operator=( const Argument& ) = default;
                Argument& operator=( Argument&& ) noexcept = default;

                // ---------------------------------------------------------
                // Static factory constructors
                // ---------------------------------------------------------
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

                // Auto-generate an Argument from an existing Parameter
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

                // Explicit typed version of from_parameter (ideal for enum
                // class or std::vector<Enum>)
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

                // ---------------------------------------------------------
                // Fluent configuration
                // ---------------------------------------------------------
                Argument& add_alias( std::string_view alias ) {
                    if (!alias.empty()) {
                        _aliases.emplace_back( alias );
                    }
                    return *this;
                }

                Argument& add_aliases( std::vector<std::string> aliases ) {
                    for (auto& al : aliases) {
                        if (!al.empty()) {
                            _aliases.push_back( std::move( al ) );
                        }
                    }
                    return *this;
                }

                Argument& set_description( std::string_view desc ) {
                    _param.set_description( desc );
                    return *this;
                }

                Argument& set_metavar( std::string_view metavar ) {
                    _metavar = std::string( metavar );
                    return *this;
                }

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

                Argument& bind_to_parameter( std::string_view param_tag ) {
                    _bound_parameter_tag = std::string( param_tag );
                    return *this;
                }

                Argument& on_apply( action_fn action ) {
                    _action = std::move( action );
                    return *this;
                }

                Argument& add_validation( Validation v ) {
                    _param.add_validation( std::move( v ) );
                    return *this;
                }

                // ---------------------------------------------------------
                // Parsing & applying
                // ---------------------------------------------------------
                void parse_tokens( const std::vector<std::string>& tokens ) {
                    if (!_parser) {
                        throw std::logic_error(
                            "No parser configured for argument \"" + tag()
                            + "\"" );
                    }
                    _parser( tokens, _param );
                    _was_set = true;
                }

                void parse_string( std::string_view token ) {
                    parse_tokens( { std::string( token ) } );
                }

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

                // ---------------------------------------------------------
                // Inspection & accessors
                // ---------------------------------------------------------
                const std::string& tag() const noexcept { return _param.tag(); }

                const std::string& description() const noexcept {
                    return _param.description();
                }

                const std::string& metavar() const noexcept { return _metavar; }

                const std::vector<std::string>& aliases() const noexcept {
                    return _aliases;
                }

                value_count_t value_count() const noexcept {
                    return _value_count;
                }

                bool expects_values() const noexcept {
                    return _value_count != value_count_t::ZERO;
                }

                bool is_flag() const noexcept {
                    return _value_count == value_count_t::ZERO;
                }

                bool is_multivalue() const noexcept {
                    return _value_count == value_count_t::ANY
                        || _value_count == value_count_t::AT_LEAST_ONE;
                }

                bool required() const noexcept {
                    return _value_count == value_count_t::ONE
                        || _value_count == value_count_t::AT_LEAST_ONE;
                }

                bool has_default() const noexcept { return _has_default; }

                std::string default_display() const {
                    if (!_default_display.empty()) {
                        return _default_display;
                    }
                    return _param.format_value();
                }

                bool was_set() const noexcept { return _was_set; }

                void mark_set( bool tf = true ) noexcept { _was_set = tf; }

                const std::string& bound_parameter_tag() const noexcept {
                    return _bound_parameter_tag;
                }

                bool has_custom_action() const noexcept {
                    return static_cast<bool>( _action );
                }

                Parameter& parameter() noexcept { return _param; }

                const Parameter& parameter() const noexcept { return _param; }

                template<typename T>
                T as() const {
                    return _param.as<T>();
                }

                template<typename T>
                NCPA::units::WithUnits<T> as_with_units() const {
                    return _param.as_with_units<T>();
                }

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

        struct ArgumentGroup {
            std::string title;
            std::string description;
            std::vector<std::string> arguments;
        };

        struct ModeMember {
            std::string tag;
            std::optional<bool> required_override;
        };

        struct ArgumentMode {
            std::string flag_tag;
            std::vector<ModeMember> arguments;
        };

        class ArgumentSet {
            public:
                using map_type = std::map<std::string, Argument, std::less<>>;

                ArgumentSet()                                  = default;
                ArgumentSet( const ArgumentSet& )              = default;
                ArgumentSet( ArgumentSet&& ) noexcept          = default;
                ArgumentSet& operator=( const ArgumentSet& )   = default;
                ArgumentSet& operator=( ArgumentSet&& ) noexcept = default;

                static ArgumentSet from_configuration(
                    const Configuration& cfg ) {
                    ArgumentSet set;
                    set.add_from_configuration( cfg );
                    return set;
                }

                ArgumentSet& add_from_configuration(
                    const Configuration& cfg ) {
                    for (const auto& kv : cfg) {
                        add_argument( Argument::from_parameter( kv.second ) );
                    }
                    return *this;
                }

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

                Argument& add_flag( std::string_view tag,
                                    std::string_view description = "",
                                    bool default_val             = false ) {
                    return add_argument(
                        Argument::flag( tag, description, default_val ) );
                }

                Argument& add_help_flag( std::string_view tag = "help" ) {
                    return add_argument(
                        Argument::flag( tag, "Display help text and exit" )
                            .add_alias( "h" ) );
                }

                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description = "" ) {
                    return add_argument(
                        Argument::single<T>( tag, description, false ) );
                }

                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description,
                                        T default_val ) {
                    return add_argument( Argument::single<T>(
                        tag, description, std::move( default_val ), false ) );
                }

                template<typename T>
                Argument& add_required( std::string_view tag,
                                        std::string_view description = "" ) {
                    return add_argument(
                        Argument::single<T>( tag, description, true ) );
                }

                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description = "",
                                          bool required = false ) {
                    return add_argument(
                        Argument::multi<Elem>( tag, description, required ) );
                }

                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description,
                                          std::vector<Elem> default_vals,
                                          bool required = false ) {
                    return add_argument( Argument::multi<Elem>(
                        tag, description, std::move( default_vals ),
                        required ) );
                }

                ArgumentSet& add_alias( std::string_view canonical_tag,
                                        std::string_view alias ) {
                    Argument& a = argument( canonical_tag );
                    a.add_alias( alias );
                    _alias_map[ std::string( alias ) ] = a.tag();
                    return *this;
                }

                // ---------------------------------------------------------
                // Organizational groups
                // ---------------------------------------------------------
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

                ArgumentSet& add_group(
                    std::string_view title,
                    const std::vector<std::string>& tags ) {
                    (void)_get_or_create_group( title );
                    for (const auto& tag : tags) {
                        add_to_group( title, tag );
                    }
                    return *this;
                }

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

                inline ArgumentGroupBuilder group(
                    std::string_view title, std::string_view description = "" );

                const std::vector<ArgumentGroup>& groups() const noexcept {
                    return _groups;
                }

                bool has_groups() const noexcept { return !_groups.empty(); }

                bool has_group( std::string_view title ) const {
                    for (const auto& grp : _groups) {
                        if (grp.title == title) {
                            return true;
                        }
                    }
                    return false;
                }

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

                // ---------------------------------------------------------
                // Operation modes
                // ---------------------------------------------------------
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

                inline ArgumentModeBuilder mode(
                    std::string_view flag_tag,
                    std::string_view description = "" );

                const std::vector<ArgumentMode>& modes() const noexcept {
                    return _modes;
                }

                bool has_modes() const noexcept { return !_modes.empty(); }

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

                bool is_mode_flag( std::string_view name ) const {
                    return find_mode( name ) != nullptr;
                }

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

                bool is_mode_argument( std::string_view name ) const {
                    return !parent_modes( name ).empty();
                }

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

                bool is_argument_required( std::string_view name ) const {
                    std::string canonical = resolve_name( name );
                    if (!is_mode_argument( canonical )) {
                        return _args.at( canonical ).required();
                    }
                    return !active_requiring_modes( canonical ).empty();
                }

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

                Argument& argument( std::string_view name ) {
                    std::string key = resolve_name( name );
                    return _args.at( key );
                }

                const Argument& argument( std::string_view name ) const {
                    std::string key = resolve_name( name );
                    return _args.at( key );
                }

                const map_type& arguments() const noexcept { return _args; }

                const std::vector<std::string>& keys() const noexcept {
                    return _key_order;
                }

                size_t count() const noexcept { return _args.size(); }

                bool empty() const noexcept { return _args.empty(); }

                void apply_to( Configuration& cfg ) const {
                    for (const auto& key : _key_order) {
                        _args.at( key ).apply_to( cfg );
                    }
                }

                void apply_to( Configuration& cfg,
                               const std::vector<std::string>& order ) const {
                    for (const auto& key : order) {
                        auto it = _args.find( key );
                        if (it != _args.end()) {
                            it->second.apply_to( cfg );
                        }
                    }
                }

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

        class ArgumentModeBuilder {
            public:
                ArgumentModeBuilder( ArgumentSet *set,
                                     std::string flag_tag ) :
                    _set { set }, _flag_tag { std::move( flag_tag ) } {}

                const std::string& flag_tag() const noexcept {
                    return _flag_tag;
                }

                ArgumentModeBuilder& add(
                    std::string_view tag,
                    std::optional<bool> required_override = std::nullopt ) {
                    _set->add_to_mode( _flag_tag, tag, required_override );
                    return *this;
                }

                ArgumentModeBuilder& add(
                    const std::vector<std::string>& tags,
                    std::optional<bool> required_override = std::nullopt ) {
                    for (const auto& tag : tags) {
                        _set->add_to_mode( _flag_tag, tag, required_override );
                    }
                    return *this;
                }

                Argument& add_argument(
                    Argument arg,
                    std::optional<bool> required_override = std::nullopt ) {
                    Argument& a = _set->add_argument( std::move( arg ) );
                    _set->add_to_mode( _flag_tag, a.tag(), required_override );
                    return a;
                }

                Argument& add_flag( std::string_view tag,
                                    std::string_view description = "",
                                    bool default_val             = false ) {
                    Argument& a
                        = _set->add_flag( tag, description, default_val );
                    _set->add_to_mode( _flag_tag, a.tag(), false );
                    return a;
                }

                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description = "" ) {
                    Argument& a = _set->add_optional<T>( tag, description );
                    _set->add_to_mode( _flag_tag, a.tag(), false );
                    return a;
                }

                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description,
                                        T default_val ) {
                    Argument& a = _set->add_optional<T>(
                        tag, description, std::move( default_val ) );
                    _set->add_to_mode( _flag_tag, a.tag(), false );
                    return a;
                }

                template<typename T>
                Argument& add_required( std::string_view tag,
                                        std::string_view description = "" ) {
                    Argument& a = _set->add_required<T>( tag, description );
                    _set->add_to_mode( _flag_tag, a.tag(), true );
                    return a;
                }

                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description = "",
                                          bool required = false ) {
                    Argument& a = _set->add_multivalue<Elem>( tag, description,
                                                              required );
                    _set->add_to_mode( _flag_tag, a.tag(), required );
                    return a;
                }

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

        class ArgumentGroupBuilder {
            public:
                ArgumentGroupBuilder( ArgumentSet *set, std::string title ) :
                    _set { set }, _title { std::move( title ) } {}

                const std::string& title() const noexcept { return _title; }

                ArgumentGroupBuilder& set_description(
                    std::string_view description ) {
                    _set->add_group( _title, description, {} );
                    return *this;
                }

                ArgumentGroupBuilder& add( std::string_view tag ) {
                    _set->add_to_group( _title, tag );
                    return *this;
                }

                ArgumentGroupBuilder& add(
                    const std::vector<std::string>& tags ) {
                    _set->add_group( _title, tags );
                    return *this;
                }

                Argument& add_argument( Argument arg ) {
                    Argument& a = _set->add_argument( std::move( arg ) );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                Argument& add_flag( std::string_view tag,
                                    std::string_view description = "",
                                    bool default_val             = false ) {
                    Argument& a
                        = _set->add_flag( tag, description, default_val );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description = "" ) {
                    Argument& a = _set->add_optional<T>( tag, description );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                template<typename T>
                Argument& add_optional( std::string_view tag,
                                        std::string_view description,
                                        T default_val ) {
                    Argument& a = _set->add_optional<T>(
                        tag, description, std::move( default_val ) );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                template<typename T>
                Argument& add_required( std::string_view tag,
                                        std::string_view description = "" ) {
                    Argument& a = _set->add_required<T>( tag, description );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

                template<typename Elem>
                Argument& add_multivalue( std::string_view tag,
                                          std::string_view description = "",
                                          bool required = false ) {
                    Argument& a = _set->add_multivalue<Elem>( tag, description,
                                                              required );
                    _set->add_to_group( _title, a.tag() );
                    return a;
                }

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

                ArgumentModeBuilder add_mode(
                    std::string_view flag_tag,
                    std::string_view description = "" ) {
                    ArgumentModeBuilder m
                        = _set->mode( flag_tag, description );
                    _set->add_to_group( _title, m.flag_tag() );
                    return m;
                }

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

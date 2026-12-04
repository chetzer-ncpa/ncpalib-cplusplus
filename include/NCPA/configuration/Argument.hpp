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

#include <functional>
#include <map>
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
                        result.merge( _args.at( key ).validate() );
                    }
                    return result;
                }

            private:
                map_type _args;
                std::map<std::string, std::string, std::less<>> _alias_map;
                std::vector<std::string> _key_order;
        };

    }  // namespace config
}  // namespace NCPA

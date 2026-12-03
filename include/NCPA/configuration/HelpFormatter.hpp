/**
 * @file HelpFormatter.hpp
 * @brief Structured, word-wrapped help text generator for `Configuration`,
 *        `ArgumentSet`, and hierarchical `HelpSection` documents.
 *
 * Defines `NCPA::config::HelpOptions`, `NCPA::config::HelpSection`,
 * `NCPA::config::HelpFormatter`, and the `format_help_text()` convenience
 * functions. Automatically renders option names and short/long aliases,
 * metavars or value types, units, required/optional groupings, enum-aware
 * default values, word-wrapped descriptions, and attached `Validation`
 * constraint summaries.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 *
 * using namespace NCPA::config;
 *
 * // 1. Quick help text directly from a Configuration or Configurable:
 * HelpOptions quick_opts;
 * quick_opts.title    = "Solver Options";
 * quick_opts.preamble = "Configure iterative solver parameters.";
 * std::cout << format_help_text( solver.config(), quick_opts );
 *
 * // 2. Composable multi-section help document from an ArgumentSet:
 * HelpSection doc( "NCPA Propagation Tool" );
 * doc.add_paragraph( "Runs atmospheric acoustic propagation simulations." );
 *
 * HelpSection io_sec( "I/O Options" );
 * io_sec.add_arguments( args, { "input", "help" } );
 *
 * HelpSection solver_sec( "Solver Options" );
 * solver_sec.add_arguments( args, { "altitude", "iterations", "mode" } );
 *
 * doc.add_subsection( io_sec ).add_subsection( solver_sec );
 *
 * HelpOptions opts;
 * opts.box_style         = help_box_t::HEADER;
 * opts.title_align       = help_align_t::CENTER;
 * opts.separate_required = true;
 * opts.line_width        = 76;
 *
 * std::cout << HelpFormatter( opts ).format( doc );
 * @endcode
 */
#pragma once

#include "NCPA/configuration/Argument.hpp"
#include "NCPA/configuration/Configuration.hpp"
#include "NCPA/configuration/declarations.hpp"
#include "NCPA/configuration/Parameter.hpp"

#include <algorithm>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace NCPA {
    namespace config {

        enum class help_align_t { LEFT, CENTER, RIGHT };
        enum class help_box_t { NONE, HEADER };

        struct HelpOptions {
            std::string title             = "";
            std::string preamble          = "";
            std::string tag_prefix        = "--";
            std::string short_prefix      = "-";
            size_t line_width             = 78;
            size_t indent                 = 2;
            size_t description_indent     = 6;
            size_t subsection_indent      = 2;
            bool indent_subsections       = false;
            bool separate_required        = false;
            bool show_type                = true;
            bool show_default             = true;
            bool show_units               = true;
            bool show_constraints         = true;
            bool show_aliases             = true;
            bool show_required            = true;
            help_align_t title_align         = help_align_t::LEFT;
            help_align_t section_title_align = help_align_t::LEFT;
            help_box_t box_style             = help_box_t::NONE;
            char box_horizontal           = '-';
            char box_vertical             = '|';
            char box_corner               = '+';
        };

        class HelpSection {
            public:
                HelpSection() = default;

                explicit HelpSection( std::string_view title ) :
                    _title { title } {}

                HelpSection( std::string_view title,
                             std::string_view paragraph ) :
                    _title { title } {
                    add_paragraph( paragraph );
                }

                HelpSection& set_title( std::string_view title ) {
                    _title = std::string( title );
                    return *this;
                }

                const std::string& title() const noexcept { return _title; }

                HelpSection& add_paragraph( std::string_view text ) {
                    _paragraphs.emplace_back( text );
                    return *this;
                }

                const std::vector<std::string>& paragraphs() const noexcept {
                    return _paragraphs;
                }

                HelpSection& add_argument( Argument arg ) {
                    _arguments.push_back( std::move( arg ) );
                    return *this;
                }

                HelpSection& add_arguments( const ArgumentSet& argset ) {
                    for (const auto& key : argset.keys()) {
                        _arguments.push_back( argset.argument( key ) );
                    }
                    return *this;
                }

                HelpSection& add_arguments(
                    const ArgumentSet& argset,
                    const std::vector<std::string>& tags ) {
                    for (const auto& tag : tags) {
                        _arguments.push_back( argset.argument( tag ) );
                    }
                    return *this;
                }

                HelpSection& add_configuration( const Configuration& cfg ) {
                    for (const auto& kv : cfg) {
                        _arguments.push_back(
                            Argument::from_parameter( kv.second ) );
                    }
                    return *this;
                }

                HelpSection& add_configuration(
                    const Configuration& cfg,
                    const std::vector<std::string>& tags ) {
                    for (const auto& tag : tags) {
                        _arguments.push_back(
                            Argument::from_parameter( cfg.parameter( tag ) ) );
                    }
                    return *this;
                }

                const std::vector<Argument>& arguments() const noexcept {
                    return _arguments;
                }

                HelpSection& add_subsection( HelpSection sub ) {
                    _subsections.push_back( std::move( sub ) );
                    return *this;
                }

                HelpSection& subsection( std::string_view title ) {
                    for (auto& sub : _subsections) {
                        if (sub.title() == title) {
                            return sub;
                        }
                    }
                    throw std::out_of_range( "No subsection titled \""
                                             + std::string( title ) + "\"" );
                }

                const HelpSection& subsection( std::string_view title ) const {
                    for (const auto& sub : _subsections) {
                        if (sub.title() == title) {
                            return sub;
                        }
                    }
                    throw std::out_of_range( "No subsection titled \""
                                             + std::string( title ) + "\"" );
                }

                std::vector<HelpSection>& subsections() noexcept {
                    return _subsections;
                }

                const std::vector<HelpSection>& subsections() const noexcept {
                    return _subsections;
                }

            private:
                std::string _title;
                std::vector<std::string> _paragraphs;
                std::vector<Argument> _arguments;
                std::vector<HelpSection> _subsections;
        };

        namespace details {
            inline std::string align_line( std::string_view text, size_t width,
                                           help_align_t align ) {
                if (text.size() >= width || align == help_align_t::LEFT) {
                    return std::string( text );
                }
                size_t spare = width - text.size();
                if (align == help_align_t::RIGHT) {
                    return std::string( spare, ' ' ) + std::string( text );
                }
                size_t left = spare / 2;
                return std::string( left, ' ' ) + std::string( text );
            }

            inline void write_wrapped( std::ostream& os,
                                       std::string_view text, size_t indent,
                                       size_t line_width ) {
                const std::string pad( indent, ' ' );
                const size_t max_content
                    = ( line_width > indent + 10 ) ? ( line_width - indent )
                                                   : 10;

                size_t start = 0;
                while (start <= text.size()) {
                    size_t nl = text.find( '\n', start );
                    std::string_view line
                        = ( nl == std::string_view::npos )
                            ? text.substr( start )
                            : text.substr( start, nl - start );

                    if (line.empty()) {
                        os << '\n';
                    } else {
                        std::string current;
                        size_t pos = 0;
                        while (pos < line.size()) {
                            while (pos < line.size() && line[ pos ] == ' ') {
                                ++pos;
                            }
                            if (pos >= line.size()) {
                                break;
                            }
                            size_t end = line.find( ' ', pos );
                            if (end == std::string_view::npos) {
                                end = line.size();
                            }
                            std::string_view word
                                = line.substr( pos, end - pos );
                            if (current.empty()) {
                                current.assign( word );
                            } else if (current.size() + 1 + word.size()
                                       <= max_content) {
                                current.push_back( ' ' );
                                current.append( word );
                            } else {
                                os << pad << current << '\n';
                                current.assign( word );
                            }
                            pos = end;
                        }
                        if (!current.empty()) {
                            os << pad << current << '\n';
                        }
                    }

                    if (nl == std::string_view::npos) {
                        break;
                    }
                    start = nl + 1;
                }
            }

            inline void write_title( std::ostream& os, std::string_view title,
                                     size_t base_indent, size_t depth,
                                     const HelpOptions& opts ) {
                if (title.empty()) {
                    return;
                }
                const std::string pad( base_indent, ' ' );
                const size_t avail
                    = ( opts.line_width > base_indent )
                        ? ( opts.line_width - base_indent )
                        : title.size();

                if (depth == 0 && opts.box_style == help_box_t::HEADER) {
                    const size_t inner = std::max( title.size() + 2,
                                                   std::min( avail,
                                                             opts.line_width )
                                                       - 2 );
                    std::string border
                        = std::string( 1, opts.box_corner )
                        + std::string( inner, opts.box_horizontal )
                        + std::string( 1, opts.box_corner );
                    size_t text_space
                        = ( inner >= 2 ) ? ( inner - 2 ) : title.size();
                    std::string aligned
                        = align_line( title, text_space, opts.title_align );
                    if (aligned.size() < text_space) {
                        aligned.append( text_space - aligned.size(), ' ' );
                    }
                    os << pad << border << '\n'
                       << pad << opts.box_vertical << ' ' << aligned << ' '
                       << opts.box_vertical << '\n'
                       << pad << border << '\n';
                    return;
                }

                help_align_t eff_align
                    = ( depth == 0 ) ? opts.title_align
                                     : opts.section_title_align;
                std::string aligned = align_line( title, avail, eff_align );
                os << pad << aligned << '\n';
                if (depth <= 1) {
                    char rule = ( depth == 0 ) ? '=' : '-';
                    size_t lead = aligned.find_first_not_of( ' ' );
                    if (lead == std::string::npos) {
                        lead = 0;
                    }
                    os << pad << std::string( lead, ' ' )
                       << std::string( title.size(), rule ) << '\n';
                }
            }

            inline std::string format_arg_spec( const Argument& arg,
                                                const HelpOptions& opts ) {
                std::string spec;
                // Put short aliases first (e.g. "-a, --altitude"), long aliases
                // after
                std::vector<std::string> shorts, longs;
                if (opts.show_aliases) {
                    for (const auto& al : arg.aliases()) {
                        if (al.size() == 1) {
                            shorts.push_back( opts.short_prefix + al );
                        } else {
                            longs.push_back( opts.tag_prefix + al );
                        }
                    }
                }
                for (const auto& s : shorts) {
                    spec += s + ", ";
                }
                spec += opts.tag_prefix + arg.tag();
                for (const auto& l : longs) {
                    spec += ", " + l;
                }

                const Parameter& p = arg.parameter();
                if (!arg.is_flag()) {
                    if (!arg.metavar().empty()) {
                        spec += " <" + arg.metavar()
                              + ( arg.is_multivalue() ? " ..." : "" ) + ">";
                    } else if (opts.show_type) {
                        spec += " <" + std::string( p.type_name() ) + ">";
                    }
                }

                if (opts.show_units && p.has_units()) {
                    spec += " [units: " + p.units()->to_string() + "]";
                }
                if (opts.show_required && arg.required()) {
                    spec += " [required]";
                }
                return spec;
            }

            inline void write_argument_entry( std::ostream& os,
                                              const Argument& arg,
                                              size_t base_indent,
                                              const HelpOptions& opts ) {
                const Parameter& p    = arg.parameter();
                const size_t tag_ind  = base_indent + opts.indent;
                const size_t desc_ind = base_indent + opts.description_indent;

                os << std::string( tag_ind, ' ' )
                   << format_arg_spec( arg, opts ) << '\n';

                if (!p.description().empty()) {
                    write_wrapped( os, p.description(), desc_ind,
                                   opts.line_width );
                }
                if (opts.show_default && arg.has_default()) {
                    write_wrapped( os, "Default: " + arg.default_display(),
                                   desc_ind, opts.line_width );
                }
                if (opts.show_constraints && !p.validations().empty()) {
                    std::vector<std::string> descs;
                    descs.reserve( p.validations().size() );
                    for (const auto& v : p.validations()) {
                        if (!v.description().empty()) {
                            descs.push_back( v.description() );
                        }
                    }
                    if (!descs.empty()) {
                        std::string joined = "Constraints: ";
                        for (size_t i = 0; i < descs.size(); ++i) {
                            if (i > 0) {
                                joined += ", ";
                            }
                            joined += descs[ i ];
                        }
                        write_wrapped( os, joined, desc_ind, opts.line_width );
                    }
                }
            }

            inline void write_argument_list(
                std::ostream& os, const std::vector<Argument>& args,
                size_t base_indent, const HelpOptions& opts ) {
                if (args.empty()) {
                    return;
                }
                if (!opts.separate_required) {
                    for (size_t i = 0; i < args.size(); ++i) {
                        if (i > 0) {
                            os << '\n';
                        }
                        write_argument_entry( os, args[ i ], base_indent,
                                              opts );
                    }
                    return;
                }

                std::vector<const Argument *> req, opt;
                for (const auto& a : args) {
                    if (a.required()) {
                        req.push_back( &a );
                    } else {
                        opt.push_back( &a );
                    }
                }
                const std::string pad( base_indent, ' ' );
                if (!req.empty()) {
                    os << pad << "Required:\n";
                    for (size_t i = 0; i < req.size(); ++i) {
                        if (i > 0) {
                            os << '\n';
                        }
                        write_argument_entry( os, *req[ i ], base_indent,
                                              opts );
                    }
                }
                if (!opt.empty()) {
                    if (!req.empty()) {
                        os << '\n';
                    }
                    os << pad << "Optional:\n";
                    for (size_t i = 0; i < opt.size(); ++i) {
                        if (i > 0) {
                            os << '\n';
                        }
                        write_argument_entry( os, *opt[ i ], base_indent,
                                              opts );
                    }
                }
            }

            inline void write_section( std::ostream& os,
                                       const HelpSection& section,
                                       size_t depth,
                                       const HelpOptions& opts ) {
                const size_t base_indent
                    = opts.indent_subsections
                        ? ( depth * opts.subsection_indent )
                        : 0;

                if (!section.title().empty()) {
                    write_title( os, section.title(), base_indent, depth,
                                 opts );
                }

                bool wrote_body = false;
                for (const auto& para : section.paragraphs()) {
                    if (wrote_body) {
                        os << '\n';
                    }
                    write_wrapped( os, para, base_indent, opts.line_width );
                    wrote_body = true;
                }

                if (!section.arguments().empty()) {
                    if (wrote_body) {
                        os << '\n';
                    }
                    write_argument_list( os, section.arguments(), base_indent,
                                         opts );
                    wrote_body = true;
                }

                for (const auto& sub : section.subsections()) {
                    if (wrote_body || !section.title().empty()) {
                        os << '\n';
                    }
                    write_section( os, sub, depth + 1, opts );
                    wrote_body = true;
                }
            }
        }  // namespace details

        class HelpFormatter {
            public:
                HelpFormatter() = default;

                explicit HelpFormatter( HelpOptions options ) :
                    _options { std::move( options ) } {}

                HelpOptions& options() noexcept { return _options; }

                const HelpOptions& options() const noexcept { return _options; }

                std::ostream& format( const HelpSection& root,
                                      std::ostream& os ) const {
                    details::write_section( os, root, 0, _options );
                    return os;
                }

                std::string format( const HelpSection& root ) const {
                    std::ostringstream oss;
                    format( root, oss );
                    return oss.str();
                }

                std::ostream& format( const ArgumentSet& argset,
                                      std::ostream& os ) const {
                    HelpSection root( _options.title );
                    if (!_options.preamble.empty()) {
                        root.add_paragraph( _options.preamble );
                    }
                    root.add_arguments( argset );
                    return format( root, os );
                }

                std::string format( const ArgumentSet& argset ) const {
                    std::ostringstream oss;
                    format( argset, oss );
                    return oss.str();
                }

                std::ostream& format( const Configuration& cfg,
                                      std::ostream& os ) const {
                    HelpSection root( _options.title );
                    if (!_options.preamble.empty()) {
                        root.add_paragraph( _options.preamble );
                    }
                    root.add_configuration( cfg );
                    return format( root, os );
                }

                std::string format( const Configuration& cfg ) const {
                    std::ostringstream oss;
                    format( cfg, oss );
                    return oss.str();
                }

            private:
                HelpOptions _options;
        };

        inline std::ostream& format_help_text( const Configuration& cfg,
                                               std::ostream& os,
                                               const HelpOptions& opts = {} ) {
            return HelpFormatter( opts ).format( cfg, os );
        }

        inline std::string format_help_text( const Configuration& cfg,
                                             const HelpOptions& opts = {} ) {
            return HelpFormatter( opts ).format( cfg );
        }

        inline std::ostream& format_help_text( const ArgumentSet& argset,
                                               std::ostream& os,
                                               const HelpOptions& opts = {} ) {
            return HelpFormatter( opts ).format( argset, os );
        }

        inline std::string format_help_text( const ArgumentSet& argset,
                                             const HelpOptions& opts = {} ) {
            return HelpFormatter( opts ).format( argset );
        }

    }  // namespace config
}  // namespace NCPA

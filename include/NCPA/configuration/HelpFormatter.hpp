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
#include <cmath>
#include <iterator>
#include <optional>
#include <ostream>
#include <set>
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
        enum class help_layout_t { TWO_COLUMN, STACKED };

        struct HelpOptions {
            std::string title               = "";
            std::string preamble            = "";
            std::string tag_prefix          = "--";
            std::string short_prefix        = "-";
            size_t line_width               = 78;
            size_t indent                   = 2;
            size_t mode_indent              = 4;
            size_t description_indent       = 6;
            size_t subsection_indent        = 2;
            size_t column_gap               = 2;
            double flag_column_max_fraction = 0.40;
            bool indent_subsections         = false;
            bool underline_group_titles     = false;
            bool separate_required          = false;
            bool show_type                  = true;
            bool show_default               = true;
            bool show_units                 = true;
            bool show_constraints           = true;
            bool show_aliases               = true;
            bool show_required              = true;
            bool blank_line_between_entries = false;
            help_layout_t layout            = help_layout_t::TWO_COLUMN;
            help_align_t title_align         = help_align_t::LEFT;
            help_align_t section_title_align = help_align_t::LEFT;
            help_box_t box_style             = help_box_t::NONE;
            char box_horizontal             = '-';
            char box_vertical               = '|';
            char box_corner                 = '+';
        };

        struct HelpArgumentItem {
            Argument argument;
            std::optional<bool> required_override;
            std::vector<HelpArgumentItem> children;
        };

        struct HelpArgumentGroup {
            std::string title;
            std::string description;
            std::vector<HelpArgumentItem> items;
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
                    _arguments.push_back( arg );
                    _items.push_back( HelpArgumentItem {
                        std::move( arg ), std::nullopt, {} } );
                    return *this;
                }

                HelpSection& add_arguments( const ArgumentSet& argset ) {
                    std::set<std::string> active_path;
                    for (const auto& key : argset.ungrouped_keys()) {
                        _arguments.push_back( argset.argument( key ) );
                        _items.push_back( _build_item( argset, key,
                                                       std::nullopt,
                                                       active_path ) );
                    }
                    for (const auto& grp : argset.groups()) {
                        HelpArgumentGroup hgrp;
                        hgrp.title       = grp.title;
                        hgrp.description = grp.description;
                        for (const auto& tag : grp.arguments) {
                            hgrp.items.push_back( _build_item(
                                argset, tag, std::nullopt, active_path ) );
                        }
                        _groups.push_back( std::move( hgrp ) );
                    }
                    return *this;
                }

                HelpSection& add_arguments(
                    const ArgumentSet& argset,
                    const std::vector<std::string>& tags ) {
                    std::set<std::string> active_path;
                    for (const auto& tag : tags) {
                        std::string canonical = argset.resolve_name( tag );
                        _arguments.push_back( argset.argument( canonical ) );
                        _items.push_back( _build_item( argset, canonical,
                                                       std::nullopt,
                                                       active_path ) );
                    }
                    return *this;
                }

                HelpSection& add_group( const ArgumentSet& argset,
                                        std::string_view group_title ) {
                    const ArgumentGroup& grp = argset.find_group( group_title );
                    std::set<std::string> active_path;
                    HelpArgumentGroup hgrp;
                    hgrp.title       = grp.title;
                    hgrp.description = grp.description;
                    for (const auto& tag : grp.arguments) {
                        hgrp.items.push_back( _build_item(
                            argset, tag, std::nullopt, active_path ) );
                    }
                    _groups.push_back( std::move( hgrp ) );
                    return *this;
                }

                HelpSection& add_configuration( const Configuration& cfg ) {
                    for (const auto& kv : cfg) {
                        add_argument( Argument::from_parameter( kv.second ) );
                    }
                    return *this;
                }

                HelpSection& add_configuration(
                    const Configuration& cfg,
                    const std::vector<std::string>& tags ) {
                    for (const auto& tag : tags) {
                        add_argument(
                            Argument::from_parameter( cfg.parameter( tag ) ) );
                    }
                    return *this;
                }

                const std::vector<Argument>& arguments() const noexcept {
                    return _arguments;
                }

                const std::vector<HelpArgumentItem>& items() const noexcept {
                    return _items;
                }

                const std::vector<HelpArgumentGroup>& groups() const noexcept {
                    return _groups;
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
                std::vector<HelpArgumentItem> _items;
                std::vector<HelpArgumentGroup> _groups;
                std::vector<HelpSection> _subsections;

                static HelpArgumentItem _build_item(
                    const ArgumentSet& argset,
                    const std::string& canonical_tag,
                    std::optional<bool> required_override,
                    std::set<std::string>& active_path ) {
                    HelpArgumentItem item { argset.argument( canonical_tag ),
                                            required_override,
                                            {} };
                    const ArgumentMode *mode
                        = argset.find_mode( canonical_tag );
                    if (mode != nullptr
                        && active_path.insert( canonical_tag ).second) {
                        for (const auto& mem : mode->arguments) {
                            item.children.push_back(
                                _build_item( argset, mem.tag,
                                             mem.required_override,
                                             active_path ) );
                        }
                        active_path.erase( canonical_tag );
                    }
                    return item;
                }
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

            inline std::vector<std::string> wrap_text_lines(
                std::string_view text, size_t max_content ) {
                std::vector<std::string> out;
                const size_t limit = std::max<size_t>( max_content, 10 );

                size_t start = 0;
                while (start <= text.size()) {
                    size_t nl = text.find( '\n', start );
                    std::string_view line
                        = ( nl == std::string_view::npos )
                            ? text.substr( start )
                            : text.substr( start, nl - start );

                    if (line.empty()) {
                        out.emplace_back();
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
                                       <= limit) {
                                current.push_back( ' ' );
                                current.append( word );
                            } else {
                                out.push_back( std::move( current ) );
                                current.assign( word );
                            }
                            pos = end;
                        }
                        if (!current.empty()) {
                            out.push_back( std::move( current ) );
                        }
                    }

                    if (nl == std::string_view::npos) {
                        break;
                    }
                    start = nl + 1;
                }
                return out;
            }

            inline void write_wrapped( std::ostream& os,
                                       std::string_view text, size_t indent,
                                       size_t line_width ) {
                const std::string pad( indent, ' ' );
                const size_t max_content
                    = ( line_width > indent + 10 ) ? ( line_width - indent )
                                                   : 10;

                for (const auto& ln : wrap_text_lines( text, max_content )) {
                    if (ln.empty()) {
                        os << '\n';
                    } else {
                        os << pad << ln << '\n';
                    }
                }
            }

            inline void write_title( std::ostream& os, std::string_view title,
                                     size_t base_indent, size_t depth,
                                     const HelpOptions& opts ) {
                if (title.empty()) {
                    return;
                }
                std::vector<std::string_view> lines;
                size_t max_line_len = 0;
                size_t start        = 0;
                while (start <= title.size()) {
                    size_t nl = title.find( '\n', start );
                    std::string_view ln
                        = ( nl == std::string_view::npos )
                            ? title.substr( start )
                            : title.substr( start, nl - start );
                    if (!ln.empty() && ln.back() == '\r') {
                        ln.remove_suffix( 1 );
                    }
                    max_line_len = std::max( max_line_len, ln.size() );
                    lines.push_back( ln );
                    if (nl == std::string_view::npos) {
                        break;
                    }
                    start = nl + 1;
                }

                const std::string pad( base_indent, ' ' );
                const size_t avail
                    = ( opts.line_width > base_indent )
                        ? ( opts.line_width - base_indent )
                        : max_line_len;

                if (depth == 0 && opts.box_style == help_box_t::HEADER) {
                    const size_t box_target = std::min( avail, opts.line_width );
                    const size_t min_inner
                        = ( box_target > 2 ) ? ( box_target - 2 ) : 0;
                    const size_t inner
                        = std::max( max_line_len + 2, min_inner );
                    std::string border
                        = std::string( 1, opts.box_corner )
                        + std::string( inner, opts.box_horizontal )
                        + std::string( 1, opts.box_corner );
                    const size_t text_space = inner - 2;

                    os << pad << border << '\n';
                    for (std::string_view ln : lines) {
                        std::string aligned
                            = align_line( ln, text_space, opts.title_align );
                        if (aligned.size() < text_space) {
                            aligned.append( text_space - aligned.size(), ' ' );
                        }
                        os << pad << opts.box_vertical << ' ' << aligned << ' '
                           << opts.box_vertical << '\n';
                    }
                    os << pad << border << '\n';
                    return;
                }

                help_align_t eff_align
                    = ( depth == 0 ) ? opts.title_align
                                     : opts.section_title_align;
                size_t min_lead = std::string::npos;
                for (std::string_view ln : lines) {
                    std::string aligned = align_line( ln, avail, eff_align );
                    os << pad << aligned << '\n';
                    size_t lead = aligned.find_first_not_of( ' ' );
                    if (lead != std::string::npos) {
                        min_lead = std::min( min_lead, lead );
                    }
                }
                if (depth <= 1) {
                    char rule = ( depth == 0 ) ? '=' : '-';
                    if (min_lead == std::string::npos) {
                        min_lead = 0;
                    }
                    os << pad << std::string( min_lead, ' ' )
                       << std::string( max_line_len, rule ) << '\n';
                }
            }

            inline std::string format_arg_spec(
                const Argument& arg, const HelpOptions& opts,
                std::optional<bool> required_override = std::nullopt ) {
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
                const bool is_req
                    = required_override.value_or( arg.required() );
                if (opts.show_required && is_req) {
                    spec += " [required]";
                }
                return spec;
            }

            inline std::vector<std::string> format_arg_description_lines(
                const Argument& arg, size_t max_width,
                const HelpOptions& opts ) {
                const Parameter& p = arg.parameter();
                std::vector<std::string> lines;
                auto append_wrapped = [ & ]( std::string_view text ) {
                    auto wrapped = wrap_text_lines( text, max_width );
                    lines.insert( lines.end(),
                                  std::make_move_iterator( wrapped.begin() ),
                                  std::make_move_iterator( wrapped.end() ) );
                };

                if (!p.description().empty()) {
                    append_wrapped( p.description() );
                }
                if (opts.show_default && arg.has_default()) {
                    append_wrapped( "Default: " + arg.default_display() );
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
                        append_wrapped( joined );
                    }
                }
                return lines;
            }

            inline size_t compute_flag_column_width_from_max(
                size_t longest_spec, size_t base_indent,
                const HelpOptions& opts ) {
                const double frac
                    = std::clamp( opts.flag_column_max_fraction, 0.0, 1.0 );
                const size_t frac_cap = static_cast<size_t>(
                    std::floor( static_cast<double>( opts.line_width )
                                * frac ) );
                const size_t tag_ind        = base_indent + opts.indent;
                const size_t min_desc_width = 10;
                const size_t hard_cap
                    = ( opts.line_width
                        > tag_ind + opts.column_gap + min_desc_width )
                        ? ( opts.line_width - tag_ind - opts.column_gap
                            - min_desc_width )
                        : 1;
                const size_t max_flag_width
                    = std::max<size_t>( 1, std::min( frac_cap, hard_cap ) );
                return std::min( longest_spec, max_flag_width );
            }

            inline size_t longest_spec_in_items(
                const std::vector<HelpArgumentItem>& items, size_t mode_depth,
                const HelpOptions& opts ) {
                size_t longest = 0;
                const size_t rel_ind = mode_depth * opts.mode_indent;
                for (const auto& item : items) {
                    const size_t len
                        = rel_ind
                        + format_arg_spec( item.argument, opts,
                                           item.required_override )
                              .size();
                    longest = std::max( longest, len );
                    if (!item.children.empty()) {
                        longest = std::max(
                            longest,
                            longest_spec_in_items( item.children,
                                                   mode_depth + 1, opts ) );
                    }
                }
                return longest;
            }

            inline size_t compute_flag_column_width(
                const std::vector<Argument>& args, size_t base_indent,
                const HelpOptions& opts ) {
                size_t longest_spec = 0;
                for (const auto& a : args) {
                    longest_spec = std::max(
                        longest_spec, format_arg_spec( a, opts ).size() );
                }
                return compute_flag_column_width_from_max(
                    longest_spec, base_indent, opts );
            }

            inline void write_argument_entry_two_column(
                std::ostream& os, const Argument& arg, size_t base_indent,
                size_t flag_col_width, const HelpOptions& opts,
                size_t mode_depth                     = 0,
                std::optional<bool> required_override = std::nullopt ) {
                const size_t tag_ind = base_indent + opts.indent;
                const size_t rel_ind = mode_depth * opts.mode_indent;
                const size_t desc_col
                    = tag_ind + flag_col_width + opts.column_gap;
                const size_t desc_width
                    = ( opts.line_width > desc_col + 10 )
                        ? ( opts.line_width - desc_col )
                        : 10;

                const std::string tag_pad( tag_ind + rel_ind, ' ' );
                const std::string desc_pad( desc_col, ' ' );
                const std::string spec
                    = format_arg_spec( arg, opts, required_override );
                const size_t eff_len = rel_ind + spec.size();
                const std::vector<std::string> right_lines
                    = format_arg_description_lines( arg, desc_width, opts );

                if (right_lines.empty()) {
                    os << tag_pad << spec << '\n';
                    return;
                }

                size_t start_idx = 0;
                if (eff_len <= flag_col_width) {
                    os << tag_pad << spec;
                    if (!right_lines[ 0 ].empty()) {
                        os << std::string( flag_col_width - eff_len
                                               + opts.column_gap,
                                           ' ' )
                           << right_lines[ 0 ];
                    }
                    os << '\n';
                    start_idx = 1;
                } else {
                    os << tag_pad << spec << '\n';
                    start_idx = 0;
                }

                for (size_t i = start_idx; i < right_lines.size(); ++i) {
                    if (right_lines[ i ].empty()) {
                        os << '\n';
                    } else {
                        os << desc_pad << right_lines[ i ] << '\n';
                    }
                }
            }

            inline void write_argument_entry(
                std::ostream& os, const Argument& arg, size_t base_indent,
                const HelpOptions& opts, size_t mode_depth = 0,
                std::optional<bool> required_override = std::nullopt ) {
                const size_t rel_ind  = mode_depth * opts.mode_indent;
                const size_t tag_ind  = base_indent + opts.indent + rel_ind;
                const size_t desc_ind
                    = base_indent + opts.description_indent + rel_ind;
                const size_t desc_width
                    = ( opts.line_width > desc_ind + 10 )
                        ? ( opts.line_width - desc_ind )
                        : 10;

                os << std::string( tag_ind, ' ' )
                   << format_arg_spec( arg, opts, required_override ) << '\n';

                const std::string desc_pad( desc_ind, ' ' );
                for (const auto& ln :
                     format_arg_description_lines( arg, desc_width, opts )) {
                    if (ln.empty()) {
                        os << '\n';
                    } else {
                        os << desc_pad << ln << '\n';
                    }
                }
            }

            inline void write_argument_item( std::ostream& os,
                                             const HelpArgumentItem& item,
                                             size_t base_indent,
                                             size_t flag_col_width,
                                             bool two_col,
                                             const HelpOptions& opts,
                                             size_t mode_depth = 0 ) {
                if (two_col) {
                    write_argument_entry_two_column(
                        os, item.argument, base_indent, flag_col_width, opts,
                        mode_depth, item.required_override );
                } else {
                    write_argument_entry( os, item.argument, base_indent, opts,
                                          mode_depth, item.required_override );
                }
                for (const auto& child : item.children) {
                    write_argument_item( os, child, base_indent,
                                         flag_col_width, two_col, opts,
                                         mode_depth + 1 );
                }
            }

            inline void write_item_list(
                std::ostream& os, const std::vector<HelpArgumentItem>& items,
                size_t base_indent, size_t flag_col_width, bool two_col,
                const HelpOptions& opts ) {
                if (items.empty()) {
                    return;
                }

                if (!opts.separate_required) {
                    for (size_t i = 0; i < items.size(); ++i) {
                        if (i > 0 && opts.blank_line_between_entries) {
                            os << '\n';
                        }
                        write_argument_item( os, items[ i ], base_indent,
                                             flag_col_width, two_col, opts );
                    }
                    return;
                }

                std::vector<const HelpArgumentItem *> req, opt;
                for (const auto& item : items) {
                    bool is_req = item.required_override.value_or(
                        item.argument.required() );
                    if (is_req) {
                        req.push_back( &item );
                    } else {
                        opt.push_back( &item );
                    }
                }
                const std::string pad( base_indent, ' ' );
                if (!req.empty()) {
                    os << pad << "Required:\n";
                    for (size_t i = 0; i < req.size(); ++i) {
                        if (i > 0 && opts.blank_line_between_entries) {
                            os << '\n';
                        }
                        write_argument_item( os, *req[ i ], base_indent,
                                             flag_col_width, two_col, opts );
                    }
                }
                if (!opt.empty()) {
                    if (!req.empty()) {
                        os << '\n';
                    }
                    os << pad << "Optional:\n";
                    for (size_t i = 0; i < opt.size(); ++i) {
                        if (i > 0 && opts.blank_line_between_entries) {
                            os << '\n';
                        }
                        write_argument_item( os, *opt[ i ], base_indent,
                                             flag_col_width, two_col, opts );
                    }
                }
            }

            inline void write_argument_list(
                std::ostream& os, const std::vector<Argument>& args,
                size_t base_indent, const HelpOptions& opts ) {
                if (args.empty()) {
                    return;
                }
                std::vector<HelpArgumentItem> items;
                items.reserve( args.size() );
                for (const auto& a : args) {
                    items.push_back(
                        HelpArgumentItem { a, std::nullopt, {} } );
                }
                const bool two_col
                    = ( opts.layout == help_layout_t::TWO_COLUMN );
                const size_t flag_col_width
                    = two_col
                        ? compute_flag_column_width( args, base_indent, opts )
                        : 0;
                write_item_list( os, items, base_indent, flag_col_width,
                                 two_col, opts );
            }

            inline void write_group_title( std::ostream& os,
                                           std::string_view title,
                                           size_t base_indent,
                                           const HelpOptions& opts ) {
                if (title.empty()) {
                    return;
                }
                const std::string pad( base_indent, ' ' );
                const size_t avail
                    = ( opts.line_width > base_indent )
                        ? ( opts.line_width - base_indent )
                        : title.size();
                std::string aligned
                    = align_line( title, avail, opts.section_title_align );
                os << pad << aligned << '\n';
                if (opts.underline_group_titles) {
                    size_t lead = aligned.find_first_not_of( ' ' );
                    if (lead == std::string::npos) {
                        lead = 0;
                    }
                    os << pad << std::string( lead, ' ' )
                       << std::string( title.size(), '-' ) << '\n';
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

                const bool two_col
                    = ( opts.layout == help_layout_t::TWO_COLUMN );
                size_t flag_col_width = 0;
                if (two_col
                    && ( !section.items().empty()
                         || !section.groups().empty() )) {
                    size_t longest
                        = longest_spec_in_items( section.items(), 0, opts );
                    for (const auto& grp : section.groups()) {
                        longest = std::max(
                            longest,
                            longest_spec_in_items( grp.items, 0, opts ) );
                    }
                    flag_col_width = compute_flag_column_width_from_max(
                        longest, base_indent, opts );
                }

                if (!section.items().empty()) {
                    if (wrote_body) {
                        os << '\n';
                    }
                    write_item_list( os, section.items(), base_indent,
                                     flag_col_width, two_col, opts );
                    wrote_body = true;
                }

                for (const auto& grp : section.groups()) {
                    if (grp.items.empty() && grp.description.empty()) {
                        continue;
                    }
                    if (wrote_body || !section.title().empty()) {
                        os << '\n';
                    }
                    write_group_title( os, grp.title, base_indent, opts );
                    if (!grp.description.empty()) {
                        write_wrapped( os, grp.description, base_indent,
                                       opts.line_width );
                    }
                    if (!grp.items.empty()) {
                        write_item_list( os, grp.items, base_indent,
                                         flag_col_width, two_col, opts );
                    }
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

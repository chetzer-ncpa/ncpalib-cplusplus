/**
 * @file NCPA/configuration/HelpFormatter.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.1.0
 * @brief Structured, word-wrapped help text generator for `Configuration`,
 *        `ArgumentSet`, organizational groups, operation modes, and
 *        hierarchical `HelpSection` documents.
 *
 * Defines `NCPA::config::HelpOptions`, `NCPA::config::HelpArgumentItem`,
 * `NCPA::config::HelpArgumentGroup`, `NCPA::config::HelpSection`,
 * `NCPA::config::HelpFormatter`, and the `format_help_text()` convenience
 * functions. Automatically renders option names and short/long aliases,
 * metavars or value types, units, required/optional groupings, enum-aware
 * default values, word-wrapped descriptions, attached `Validation` constraint
 * summaries, organizational `ArgumentGroup` headings, and indented sub-options
 * for `ArgumentMode` hierarchies.
 *
 * @code{.cpp}
 * #include "NCPA/configuration.hpp"
 * #include <iostream>
 *
 * using namespace NCPA::config;
 *
 * // 1. Build an ArgumentSet with organizational groups and an operation mode:
 * ArgumentSet args;
 * args.add_help_flag();
 *
 * auto io = args.group( "I/O Options", "Input and output file locations." );
 * io.add_required<std::string>( "input", "Input atmosphere profile" )
 *     .add_alias( "i" )
 *     .set_metavar( "FILE" );
 * io.add_optional<std::string>( "output", "Output path", "results.dat" );
 *
 * auto modes = args.group( "Run Modes", "Select an execution mode." );
 * auto sweep = modes.add_mode( "sweep", "Run a multi-frequency sweep." );
 * sweep.add_required<double>( "min_freq", "Minimum frequency (Hz)" );
 * sweep.add_required<double>( "max_freq", "Maximum frequency (Hz)" );
 *
 * // 2. Format directly from ArgumentSet (groups & indented mode sub-options):
 * HelpOptions opts;
 * opts.title                  = "NCPA Propagation Tool";
 * opts.preamble               = "Runs atmospheric acoustic propagation simulations.";
 * opts.box_style              = help_box_t::HEADER;
 * opts.title_align            = help_align_t::CENTER;
 * opts.underline_group_titles = true;
 * opts.mode_indent            = 4;
 * opts.line_width             = 76;
 *
 * std::cout << format_help_text( args, opts );
 *
 * // 3. Or assemble a custom multi-section HelpSection document:
 * HelpSection doc( "Custom Help" );
 * doc.add_group( args, "I/O Options" )
 *    .add_group( args, "Run Modes" );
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

        /**
         * @brief Horizontal alignment for document and section titles.
         */
        enum class help_align_t {
            LEFT,   ///< Align text to the left margin.
            CENTER, ///< Center text within the available line width.
            RIGHT   ///< Align text to the right margin.
        };

        /**
         * @brief Decorative border style for the root document header.
         */
        enum class help_box_t {
            NONE,  ///< Plain underlined title without a box border.
            HEADER ///< Draw an ASCII box around the top-level title.
        };

        /**
         * @brief Layout mode for option specifications and descriptions.
         */
        enum class help_layout_t {
            TWO_COLUMN, ///< Option specification in the left column, description aligned in the right column.
            STACKED     ///< Option specification on its own line with indented description below.
        };

        /**
         * @brief Configuration options controlling `HelpFormatter` output styling.
         */
        struct HelpOptions {
            std::string title               = "";                         ///< Optional top-level title used when formatting `ArgumentSet` or `Configuration`.
            std::string preamble            = "";                         ///< Optional introductory paragraph shown below the top-level title.
            std::string tag_prefix          = "--";                       ///< Prefix prepended to long option names.
            std::string short_prefix        = "-";                        ///< Prefix prepended to single-character aliases.
            size_t line_width               = 78;                         ///< Target maximum line width in columns for word wrapping.
            size_t indent                   = 2;                          ///< Base indentation (spaces) for option entries.
            size_t mode_indent              = 4;                          ///< Additional indentation per nested `ArgumentMode` level.
            size_t description_indent       = 6;                          ///< Description indentation (spaces) in `STACKED` layout.
            size_t subsection_indent        = 2;                          ///< Additional indentation per subsection depth when `indent_subsections` is `true`.
            size_t command_indent           = 2;                          ///< First-line indentation (spaces) for command blocks added via `HelpSection::add_command()`.
            size_t command_continuation_indent = 4;                       ///< Additional hanging indentation (spaces) for wrapped command continuation lines.
            std::string command_continuation   = " \\";                   ///< Line-continuation suffix appended before newlines on wrapped command lines.
            size_t column_gap               = 2;                          ///< Minimum whitespace gap between flag and description columns in `TWO_COLUMN` layout.
            double flag_column_max_fraction = 0.40;                       ///< Maximum fraction of `line_width` allocated to the left flag column.
            bool indent_subsections         = false;                      ///< Whether nested `HelpSection` subsections are progressively indented.
            bool underline_group_titles     = false;                      ///< Whether organizational `ArgumentGroup` titles are underlined with dashes.
            bool separate_required          = false;                      ///< Whether to split option lists into `"Required:"` and `"Optional:"` sublists.
            bool show_type                  = true;                       ///< Whether to show `<type>` when no custom metavar is set.
            bool show_default               = true;                       ///< Whether to display default values for arguments that have defaults.
            bool show_units                 = true;                       ///< Whether to display `[units: ...]` for unit-bearing parameters.
            bool show_constraints           = true;                       ///< Whether to render attached `Validation` constraint descriptions.
            bool show_aliases               = true;                       ///< Whether to include short and long aliases alongside the canonical tag.
            bool show_required              = true;                       ///< Whether to append `[required]` to required arguments.
            bool blank_line_between_entries = false;                      ///< Whether to insert a blank line between consecutive argument entries.
            help_layout_t layout            = help_layout_t::TWO_COLUMN;  ///< Column layout style (`TWO_COLUMN` or `STACKED`).
            help_align_t title_align         = help_align_t::LEFT;        ///< Alignment of the root document title.
            help_align_t section_title_align = help_align_t::LEFT;        ///< Alignment of subsection and group titles.
            help_box_t box_style             = help_box_t::NONE;          ///< Header border style (`NONE` or `HEADER`).
            char box_horizontal             = '-';                        ///< Horizontal border character for `help_box_t::HEADER`.
            char box_vertical               = '|';                        ///< Vertical border character for `help_box_t::HEADER`.
            char box_corner                 = '+';                        ///< Corner character for `help_box_t::HEADER`.
        };

        /**
         * @brief Tree node representing an `Argument` and any nested mode sub-arguments for help output.
         */
        struct HelpArgumentItem {
            Argument argument;                      ///< Copy of the argument to display.
            std::optional<bool> required_override;  ///< Optional per-mode requiredness override.
            std::vector<HelpArgumentItem> children; ///< Nested sub-arguments if `argument` is a mode trigger flag.
        };

        /**
         * @brief Named group of `HelpArgumentItem` entries rendered under a group heading.
         */
        struct HelpArgumentGroup {
            std::string title;                   ///< Group heading title.
            std::string description;             ///< Optional group description paragraph.
            std::vector<HelpArgumentItem> items; ///< Ordered argument items (including mode trees) in this group.
        };

        /**
         * @brief Kind of text or command block stored in a `HelpSection`.
         */
        enum class help_block_t {
            PARAGRAPH, ///< Word-wrapped descriptive prose paragraph.
            COMMAND    ///< Shell-copyable command wrapped with line-continuation escapes.
        };

        /**
         * @brief Ordered prose or command block within a `HelpSection`.
         */
        struct HelpTextBlock {
            help_block_t kind = help_block_t::PARAGRAPH; ///< Whether this block is prose or a command.
            std::string text;                             ///< Raw paragraph or command text.
        };

        /**
         * @brief Composable help document node containing a title, paragraphs, commands, arguments, groups, and subsections.
         */
        class HelpSection {
            public:
                /** @brief Default-constructs an empty untitled help section. */
                HelpSection() = default;

                /**
                 * @brief Constructs a help section with a title.
                 * @param title Section heading text.
                 */
                explicit HelpSection( std::string_view title ) :
                    _title { title } {}

                /**
                 * @brief Constructs a help section with a title and initial paragraph.
                 * @param title Section heading text.
                 * @param paragraph Initial body paragraph.
                 */
                HelpSection( std::string_view title,
                             std::string_view paragraph ) :
                    _title { title } {
                    add_paragraph( paragraph );
                }

                /**
                 * @brief Sets or replaces the section title.
                 * @param title New heading text.
                 * @return Reference to `*this` for method chaining.
                 */
                HelpSection& set_title( std::string_view title ) {
                    _title = std::string( title );
                    return *this;
                }

                /**
                 * @brief Returns the section title.
                 * @return Const reference to the title string.
                 */
                const std::string& title() const noexcept { return _title; }

                /**
                 * @brief Appends a word-wrapped descriptive paragraph to this section.
                 * @param text Paragraph text (embedded newlines are preserved).
                 * @return Reference to `*this` for method chaining.
                 */
                HelpSection& add_paragraph( std::string_view text ) {
                    _paragraphs.emplace_back( text );
                    _blocks.push_back(
                        HelpTextBlock { help_block_t::PARAGRAPH,
                                        std::string( text ) } );
                    return *this;
                }

                /**
                 * @brief Appends a shell-copyable command wrapped with line-continuation escapes.
                 * @param command Command string to wrap for display and copy/paste execution.
                 * @return Reference to `*this` for method chaining.
                 */
                HelpSection& add_command( std::string_view command ) {
                    _blocks.push_back(
                        HelpTextBlock { help_block_t::COMMAND,
                                        std::string( command ) } );
                    return *this;
                }

                /**
                 * @brief Appends an explanatory paragraph immediately followed by a shell-copyable command.
                 * @param command Command string to wrap for display and copy/paste execution.
                 * @param description Optional prose description shown directly above the command.
                 * @return Reference to `*this` for method chaining.
                 */
                HelpSection& add_command( std::string_view command,
                                          std::string_view description ) {
                    if (!description.empty()) {
                        add_paragraph( description );
                    }
                    return add_command( command );
                }

                /**
                 * @brief Returns all paragraphs added to this section.
                 * @return Const reference to the paragraph vector.
                 */
                const std::vector<std::string>& paragraphs() const noexcept {
                    return _paragraphs;
                }

                /**
                 * @brief Returns all prose and command blocks in insertion order.
                 * @return Const reference to the ordered block vector.
                 */
                const std::vector<HelpTextBlock>& blocks() const noexcept {
                    return _blocks;
                }

                /**
                 * @brief Returns all command strings added to this section in insertion order.
                 * @return Vector of raw command strings.
                 */
                std::vector<std::string> commands() const {
                    std::vector<std::string> out;
                    for (const auto& blk : _blocks) {
                        if (blk.kind == help_block_t::COMMAND) {
                            out.push_back( blk.text );
                        }
                    }
                    return out;
                }

                /**
                 * @brief Appends a standalone `Argument` entry to this section.
                 * @param arg Argument to display.
                 * @return Reference to `*this` for method chaining.
                 */
                HelpSection& add_argument( Argument arg ) {
                    _arguments.push_back( arg );
                    _items.push_back( HelpArgumentItem {
                        std::move( arg ), std::nullopt, {} } );
                    return *this;
                }

                /**
                 * @brief Imports all ungrouped arguments, organizational groups, and nested mode hierarchies from `argset`.
                 * @param argset Source `ArgumentSet`.
                 * @return Reference to `*this` for method chaining.
                 */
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

                /**
                 * @brief Imports a specific subset of arguments (and any mode sub-arguments under them) from `argset`.
                 * @param argset Source `ArgumentSet`.
                 * @param tags Ordered list of argument tags or aliases to include.
                 * @return Reference to `*this` for method chaining.
                 * @throws ArgumentNotDefined If any tag in `tags` is not defined in `argset`.
                 */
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

                /**
                 * @brief Imports a single named `ArgumentGroup` (with any nested modes) from `argset`.
                 * @param argset Source `ArgumentSet`.
                 * @param group_title Exact title of the group to import.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If `group_title` is not defined in `argset`.
                 */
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

                /**
                 * @brief Adds all parameters from a `Configuration` as argument entries.
                 * @param cfg Source configuration.
                 * @return Reference to `*this` for method chaining.
                 */
                HelpSection& add_configuration( const Configuration& cfg ) {
                    for (const auto& kv : cfg) {
                        add_argument( Argument::from_parameter( kv.second ) );
                    }
                    return *this;
                }

                /**
                 * @brief Adds selected parameters from a `Configuration` as argument entries.
                 * @param cfg Source configuration.
                 * @param tags Ordered list of parameter names to include.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::out_of_range If any tag in `tags` is not present in `cfg`.
                 */
                HelpSection& add_configuration(
                    const Configuration& cfg,
                    const std::vector<std::string>& tags ) {
                    for (const auto& tag : tags) {
                        add_argument(
                            Argument::from_parameter( cfg.parameter( tag ) ) );
                    }
                    return *this;
                }

                /**
                 * @brief Returns the flat list of top-level arguments added directly to this section.
                 * @return Const reference to the argument vector.
                 */
                const std::vector<Argument>& arguments() const noexcept {
                    return _arguments;
                }

                /**
                 * @brief Returns the top-level `HelpArgumentItem` entries (with any nested mode children).
                 * @return Const reference to the item vector.
                 */
                const std::vector<HelpArgumentItem>& items() const noexcept {
                    return _items;
                }

                /**
                 * @brief Returns all `HelpArgumentGroup` entries attached to this section.
                 * @return Const reference to the group vector.
                 */
                const std::vector<HelpArgumentGroup>& groups() const noexcept {
                    return _groups;
                }

                /**
                 * @brief Appends a nested child `HelpSection`.
                 * @param sub Child section to move in.
                 * @return Reference to `*this` for method chaining.
                 */
                HelpSection& add_subsection( HelpSection sub ) {
                    _subsections.push_back( std::move( sub ) );
                    return *this;
                }

                /**
                 * @brief Looks up a mutable child subsection by exact title.
                 * @param title Subsection title.
                 * @return Mutable reference to the matching `HelpSection`.
                 * @throws std::out_of_range If no child subsection has the given title.
                 */
                HelpSection& subsection( std::string_view title ) {
                    for (auto& sub : _subsections) {
                        if (sub.title() == title) {
                            return sub;
                        }
                    }
                    throw std::out_of_range( "No subsection titled \""
                                             + std::string( title ) + "\"" );
                }

                /**
                 * @brief Looks up a const child subsection by exact title.
                 * @param title Subsection title.
                 * @return Const reference to the matching `HelpSection`.
                 * @throws std::out_of_range If no child subsection has the given title.
                 */
                const HelpSection& subsection( std::string_view title ) const {
                    for (const auto& sub : _subsections) {
                        if (sub.title() == title) {
                            return sub;
                        }
                    }
                    throw std::out_of_range( "No subsection titled \""
                                             + std::string( title ) + "\"" );
                }

                /**
                 * @brief Returns mutable access to all child subsections.
                 * @return Reference to the subsection vector.
                 */
                std::vector<HelpSection>& subsections() noexcept {
                    return _subsections;
                }

                /**
                 * @brief Returns const access to all child subsections.
                 * @return Const reference to the subsection vector.
                 */
                const std::vector<HelpSection>& subsections() const noexcept {
                    return _subsections;
                }

            private:
                std::string _title;
                std::vector<std::string> _paragraphs;
                std::vector<HelpTextBlock> _blocks;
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

            inline std::vector<std::string> tokenize_command(
                std::string_view cmd ) {
                std::vector<std::string> tokens;
                auto is_ws = []( char c ) {
                    return c == ' ' || c == '\t' || c == '\n' || c == '\r';
                };

                size_t i = 0;
                const size_t n = cmd.size();
                while (i < n) {
                    while (i < n && is_ws( cmd[ i ] )) {
                        ++i;
                    }
                    if (i >= n) {
                        break;
                    }
                    // Skip existing unquoted line-continuation backslashes
                    if (cmd[ i ] == '\\' && i + 1 < n
                        && ( cmd[ i + 1 ] == '\n'
                             || ( cmd[ i + 1 ] == '\r' && i + 2 < n
                                  && cmd[ i + 2 ] == '\n' ) )) {
                        i += ( cmd[ i + 1 ] == '\r' ) ? 3 : 2;
                        continue;
                    }

                    std::string tok;
                    while (i < n && !is_ws( cmd[ i ] )) {
                        char c = cmd[ i ];
                        if (c == '\\' && i + 1 < n) {
                            if (cmd[ i + 1 ] == '\n') {
                                i += 2;
                                break;
                            }
                            if (cmd[ i + 1 ] == '\r' && i + 2 < n
                                && cmd[ i + 2 ] == '\n') {
                                i += 3;
                                break;
                            }
                            tok.push_back( c );
                            tok.push_back( cmd[ i + 1 ] );
                            i += 2;
                        } else if (c == '\'') {
                            tok.push_back( c );
                            ++i;
                            while (i < n) {
                                tok.push_back( cmd[ i ] );
                                if (cmd[ i++ ] == '\'') {
                                    break;
                                }
                            }
                        } else if (c == '"') {
                            tok.push_back( c );
                            ++i;
                            while (i < n) {
                                if (cmd[ i ] == '\\' && i + 1 < n) {
                                    tok.push_back( cmd[ i ] );
                                    tok.push_back( cmd[ i + 1 ] );
                                    i += 2;
                                    continue;
                                }
                                tok.push_back( cmd[ i ] );
                                if (cmd[ i++ ] == '"') {
                                    break;
                                }
                            }
                        } else {
                            tok.push_back( c );
                            ++i;
                        }
                    }
                    if (!tok.empty()) {
                        tokens.push_back( std::move( tok ) );
                    }
                }
                return tokens;
            }

            inline bool is_command_option_token( std::string_view tok ) {
                return tok.size() >= 2 && tok[ 0 ] == '-' && tok != "--"
                    && tok.find( '=' ) == std::string_view::npos;
            }

            inline bool looks_like_command_value_token( std::string_view tok ) {
                if (tok.empty()) {
                    return false;
                }
                if (tok[ 0 ] != '-') {
                    return true;
                }
                // Negative numeric literal like -5 or -.25
                return tok.size() >= 2
                    && ( ( tok[ 1 ] >= '0' && tok[ 1 ] <= '9' )
                         || tok[ 1 ] == '.' );
            }

            inline std::vector<std::string> wrap_command_lines(
                std::string_view cmd, size_t first_avail, size_t cont_avail,
                size_t cont_suffix_len ) {
                const auto raw_tokens = tokenize_command( cmd );
                if (raw_tokens.empty()) {
                    return {};
                }

                // Group --flag value pairs together when the pair fits within a
                // continuation line budget so breaks prefer falling before flags
                const size_t pair_budget
                    = ( cont_avail > cont_suffix_len )
                        ? ( cont_avail - cont_suffix_len )
                        : 1;
                std::vector<std::string> units;
                units.reserve( raw_tokens.size() );
                for (size_t i = 0; i < raw_tokens.size(); ++i) {
                    if (i + 1 < raw_tokens.size()
                        && is_command_option_token( raw_tokens[ i ] )
                        && looks_like_command_value_token(
                            raw_tokens[ i + 1 ] )
                        && raw_tokens[ i ].size() + 1
                                   + raw_tokens[ i + 1 ].size()
                               <= pair_budget) {
                        units.push_back( raw_tokens[ i ] + " "
                                         + raw_tokens[ i + 1 ] );
                        ++i;
                    } else {
                        units.push_back( raw_tokens[ i ] );
                    }
                }

                std::vector<std::string> lines;
                size_t idx = 0;
                while (idx < units.size()) {
                    const size_t avail
                        = lines.empty() ? first_avail : cont_avail;
                    size_t remaining = 0;
                    for (size_t k = idx; k < units.size(); ++k) {
                        if (k > idx) {
                            ++remaining;
                        }
                        remaining += units[ k ].size();
                    }

                    if (remaining <= avail) {
                        std::string line;
                        line.reserve( remaining );
                        for (size_t k = idx; k < units.size(); ++k) {
                            if (k > idx) {
                                line.push_back( ' ' );
                            }
                            line.append( units[ k ] );
                        }
                        lines.push_back( std::move( line ) );
                        break;
                    }

                    const size_t budget
                        = ( avail > cont_suffix_len )
                            ? ( avail - cont_suffix_len )
                            : 1;
                    std::string line = units[ idx++ ];
                    while (idx < units.size()
                           && line.size() + 1 + units[ idx ].size() <= budget) {
                        line.push_back( ' ' );
                        line.append( units[ idx++ ] );
                    }
                    lines.push_back( std::move( line ) );
                }
                return lines;
            }

            inline void write_command( std::ostream& os, std::string_view cmd,
                                       size_t base_indent,
                                       const HelpOptions& opts ) {
                const size_t first_ind = base_indent + opts.command_indent;
                const size_t cont_ind
                    = first_ind + opts.command_continuation_indent;
                const size_t first_avail
                    = ( opts.line_width > first_ind + 10 )
                        ? ( opts.line_width - first_ind )
                        : 10;
                const size_t cont_avail
                    = ( opts.line_width > cont_ind + 10 )
                        ? ( opts.line_width - cont_ind )
                        : 10;

                const auto lines = wrap_command_lines(
                    cmd, first_avail, cont_avail,
                    opts.command_continuation.size() );
                const std::string first_pad( first_ind, ' ' );
                const std::string cont_pad( cont_ind, ' ' );

                for (size_t i = 0; i < lines.size(); ++i) {
                    os << ( i == 0 ? first_pad : cont_pad ) << lines[ i ];
                    if (i + 1 < lines.size()) {
                        os << opts.command_continuation;
                    }
                    os << '\n';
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
                std::optional<help_block_t> prev_block_kind;
                for (const auto& blk : section.blocks()) {
                    if (wrote_body) {
                        const bool para_to_cmd
                            = prev_block_kind.has_value()
                           && *prev_block_kind == help_block_t::PARAGRAPH
                           && blk.kind == help_block_t::COMMAND;
                        if (!para_to_cmd) {
                            os << '\n';
                        }
                    }
                    if (blk.kind == help_block_t::COMMAND) {
                        write_command( os, blk.text, base_indent, opts );
                    } else {
                        write_wrapped( os, blk.text, base_indent,
                                       opts.line_width );
                    }
                    wrote_body      = true;
                    prev_block_kind = blk.kind;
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

        /**
         * @brief Renders `HelpSection`, `ArgumentSet`, or `Configuration` objects as word-wrapped help text.
         */
        class HelpFormatter {
            public:
                /** @brief Default-constructs a formatter with default `HelpOptions`. */
                HelpFormatter() = default;

                /**
                 * @brief Constructs a formatter with custom display options.
                 * @param options Formatting options controlling layout, width, alignment, and visible fields.
                 */
                explicit HelpFormatter( HelpOptions options ) :
                    _options { std::move( options ) } {}

                /**
                 * @brief Returns mutable access to the formatter's `HelpOptions`.
                 * @return Reference to the active `HelpOptions`.
                 */
                HelpOptions& options() noexcept { return _options; }

                /**
                 * @brief Returns const access to the formatter's `HelpOptions`.
                 * @return Const reference to the active `HelpOptions`.
                 */
                const HelpOptions& options() const noexcept { return _options; }

                /**
                 * @brief Renders a `HelpSection` document hierarchy to an output stream.
                 * @param root Root help section.
                 * @param os Destination output stream.
                 * @return Reference to `os`.
                 */
                std::ostream& format( const HelpSection& root,
                                      std::ostream& os ) const {
                    details::write_section( os, root, 0, _options );
                    return os;
                }

                /**
                 * @brief Renders a `HelpSection` document hierarchy to a string.
                 * @param root Root help section.
                 * @return Formatted help text string.
                 */
                std::string format( const HelpSection& root ) const {
                    std::ostringstream oss;
                    format( root, oss );
                    return oss.str();
                }

                /**
                 * @brief Renders an `ArgumentSet` (including groups and mode trees) to an output stream.
                 * @param argset Argument set to format.
                 * @param os Destination output stream.
                 * @return Reference to `os`.
                 */
                std::ostream& format( const ArgumentSet& argset,
                                      std::ostream& os ) const {
                    HelpSection root( _options.title );
                    if (!_options.preamble.empty()) {
                        root.add_paragraph( _options.preamble );
                    }
                    root.add_arguments( argset );
                    return format( root, os );
                }

                /**
                 * @brief Renders an `ArgumentSet` (including groups and mode trees) to a string.
                 * @param argset Argument set to format.
                 * @return Formatted help text string.
                 */
                std::string format( const ArgumentSet& argset ) const {
                    std::ostringstream oss;
                    format( argset, oss );
                    return oss.str();
                }

                /**
                 * @brief Renders all parameters of a `Configuration` to an output stream.
                 * @param cfg Configuration to format.
                 * @param os Destination output stream.
                 * @return Reference to `os`.
                 */
                std::ostream& format( const Configuration& cfg,
                                      std::ostream& os ) const {
                    HelpSection root( _options.title );
                    if (!_options.preamble.empty()) {
                        root.add_paragraph( _options.preamble );
                    }
                    root.add_configuration( cfg );
                    return format( root, os );
                }

                /**
                 * @brief Renders all parameters of a `Configuration` to a string.
                 * @param cfg Configuration to format.
                 * @return Formatted help text string.
                 */
                std::string format( const Configuration& cfg ) const {
                    std::ostringstream oss;
                    format( cfg, oss );
                    return oss.str();
                }

                /**
                 * @brief Renders a single command wrapped with line-continuation escapes to an output stream.
                 * @param command Command string to format.
                 * @param os Destination output stream.
                 * @return Reference to `os`.
                 */
                std::ostream& format_command( std::string_view command,
                                              std::ostream& os ) const {
                    details::write_command( os, command, 0, _options );
                    return os;
                }

                /**
                 * @brief Renders a single command wrapped with line-continuation escapes to a string.
                 * @param command Command string to format.
                 * @return Formatted copy-pasteable command string.
                 */
                std::string format_command( std::string_view command ) const {
                    std::ostringstream oss;
                    format_command( command, oss );
                    return oss.str();
                }

            private:
                HelpOptions _options;
        };

        /**
         * @brief Convenience wrapper formatting a `Configuration` into an output stream.
         * @param cfg Configuration to format.
         * @param os Destination output stream.
         * @param opts Optional formatting options.
         * @return Reference to `os`.
         */
        inline std::ostream& format_help_text( const Configuration& cfg,
                                               std::ostream& os,
                                               const HelpOptions& opts = {} ) {
            return HelpFormatter( opts ).format( cfg, os );
        }

        /**
         * @brief Convenience wrapper formatting a `Configuration` as a string.
         * @param cfg Configuration to format.
         * @param opts Optional formatting options.
         * @return Formatted help text string.
         */
        inline std::string format_help_text( const Configuration& cfg,
                                             const HelpOptions& opts = {} ) {
            return HelpFormatter( opts ).format( cfg );
        }

        /**
         * @brief Convenience wrapper formatting an `ArgumentSet` into an output stream.
         * @param argset Argument set to format.
         * @param os Destination output stream.
         * @param opts Optional formatting options.
         * @return Reference to `os`.
         */
        inline std::ostream& format_help_text( const ArgumentSet& argset,
                                               std::ostream& os,
                                               const HelpOptions& opts = {} ) {
            return HelpFormatter( opts ).format( argset, os );
        }

        /**
         * @brief Convenience wrapper formatting an `ArgumentSet` as a string.
         * @param argset Argument set to format.
         * @param opts Optional formatting options.
         * @return Formatted help text string.
         */
        inline std::string format_help_text( const ArgumentSet& argset,
                                             const HelpOptions& opts = {} ) {
            return HelpFormatter( opts ).format( argset );
        }

    }  // namespace config
}  // namespace NCPA

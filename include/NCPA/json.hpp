/**
 * @file NCPA/json.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Conditional wrapper and typed metadata item utilities for
 *        @c nlohmann/json.
 *
 * Detects the presence of @c nlohmann/json.hpp at compile time and defines
 * @ref HAVE_NCPA_JSON accordingly. When available, exposes the
 * `NCPA::json::JSON` alias, schema descriptors
 * (`NCPA::json::json_form_t` and `NCPA::json::json_type_t`), string
 * conversion helpers, and the `NCPA::json::JSONItem` helper class for
 * constructing annotated JSON parameter entries.
 *
 * @code{.cpp}
 * #include "NCPA/json.hpp"
 * #include <iostream>
 *
 * #if HAVE_NCPA_JSON
 * using namespace NCPA::json;
 * JSONItem entry( "frequency", 1.5, json_form_t::SCALAR,
 *                 json_type_t::FLOAT, "Center frequency in Hz" );
 * std::cout << entry.dump( 2 ) << '\n';
 * #endif
 * @endcode
 */
#pragma once

/**
 * @def HAVE_NCPA_JSON
 * @brief Evaluates to @c true if @c "nlohmann/json.hpp" was found and the
 *        `NCPA::json` utilities are enabled, or @c false otherwise.
 */
#ifdef HAVE_NCPA_JSON
#  undef HAVE_NCPA_JSON
#endif

#if __has_include( "nlohmann/json.hpp" )
#  define HAVE_NCPA_JSON true

#  include "NCPA/cloneable.hpp"
#  include "nlohmann/json.hpp"

#  include <map>
#  include <string>

namespace NCPA {
    /**
     * @namespace NCPA::json
     * @brief JSON type aliases and annotated JSON item utilities built on
     *        @c nlohmann::json.
     */
    namespace json {
        /** @brief Alias for @c nlohmann::json. */
        using JSON = nlohmann::json;

        /**
         * @brief Describes whether a JSON item stores a scalar or vector
         *        value.
         */
        enum class json_form_t {
            SCALAR = 0,  ///< Single scalar value.
            VECTOR       ///< Array / vector of values.
        };

        /**
         * @brief Describes the logical data type of a JSON item's value.
         */
        enum class json_type_t {
            INTEGER,  ///< Integral numeric value.
            FLOAT,    ///< Floating-point numeric value.
            STRING,   ///< Character string value.
            BOOLEAN   ///< Boolean value.
        };

        /**
         * @brief Converts a @ref json_form_t enumerator to its lowercase
         *        string representation.
         * @param t Form enumerator to convert.
         * @return @c "scalar" or @c "vector".
         * @throws std::out_of_range If @p t is not a supported enumerator.
         */
        std::string to_string( json_form_t t ) {
            switch (t) {
                case json_form_t::SCALAR:
                    return "scalar";
                case json_form_t::VECTOR:
                    return "vector";
                default:
                    throw std::out_of_range( "unsupported JSON form" );
            }
        }

        /**
         * @brief Converts a @ref json_type_t enumerator to its lowercase
         *        string representation.
         * @param t Type enumerator to convert.
         * @return @c "integer", @c "float", @c "string", or @c "boolean".
         * @throws std::out_of_range If @p t is not a supported enumerator.
         */
        std::string to_string( json_type_t t ) {
            switch (t) {
                case json_type_t::INTEGER:
                    return "integer";
                case json_type_t::FLOAT:
                    return "float";
                case json_type_t::STRING:
                    return "string";
                case json_type_t::BOOLEAN:
                    return "boolean";
                default:
                    throw std::out_of_range( "unsupported JSON type" );
            }
        }

        /**
         * @brief Annotated JSON entry storing a keyed value alongside its
         *        form, type, and optional comment metadata.
         *
         * Inherits from @c nlohmann::json and populates an object of the form
         * @c { key: { "form": ..., "type": ..., "value": ..., "comment": ... } }.
         */
        class JSONItem : public nlohmann::json {
            public:
                /**
                 * @brief Constructs an annotated JSON item under @p key.
                 * @tparam T Value type assignable to @c nlohmann::json.
                 * @param key Top-level key name for the item.
                 * @param val Value to store under @c "value".
                 * @param valform Dimensional form (@ref json_form_t).
                 * @param valtype Logical data type (@ref json_type_t).
                 * @param comment Optional descriptive comment string.
                 * @throws std::out_of_range If @p valform or @p valtype is
                 *         unsupported.
                 */
                template<typename T>
                JSONItem( const std::string& key, const T& val,
                          json_form_t valform, json_type_t valtype,
                          const std::string& comment = "" ) :
                    nlohmann::json() {
                    ( *this )[ key ][ "form" ]    = to_string( valform );
                    ( *this )[ key ][ "type" ]    = to_string( valtype );
                    ( *this )[ key ][ "value" ]   = val;
                    ( *this )[ key ][ "comment" ] = comment;
                }

                /** @brief Virtual destructor. */
                virtual ~JSONItem() = default;

                /**
                 * @brief Copy constructor.
                 * @param other Instance to copy from.
                 */
                JSONItem( const JSONItem& other ) = default;

                /**
                 * @brief Move constructor.
                 * @param other Instance to move from.
                 */
                JSONItem( JSONItem&& other ) noexcept = default;
        };
    }  // namespace json
}  // namespace NCPA
#else
#  define HAVE_NCPA_JSON false
#endif

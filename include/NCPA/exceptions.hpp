/**
 * @file NCPA/exceptions.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Exception definition macros and common NCPA exception classes.
 *
 * Defines the @ref NCPA_DEFINE_EXCEPTION helper macro for declaring custom
 * exception subclasses, the @ref NCPA::NotImplementedError exception type,
 * and the @ref THROW_METHOD_NOT_IMPLEMENTED convenience macro.
 *
 * @code{.cpp}
 * #include "NCPA/exceptions.hpp"
 * #include <stdexcept>
 *
 * NCPA_DEFINE_EXCEPTION( CustomParseError, std::runtime_error )
 *
 * void unimplemented_feature() {
 *     THROW_METHOD_NOT_IMPLEMENTED;
 * }
 * @endcode
 */
#pragma once

#include <stdexcept>
#include <string>

/**
 * @brief Declares a custom exception class inheriting from a standard
 *        exception base class.
 *
 * Generates a class named `_EXCEPTION_NAME_` publicly inheriting from
 * `_EXCEPTION_BASE_` with an explicit constructor accepting an optional
 * message string. The formatted message is prefixed with the exception class
 * name.
 *
 * @param \_EXCEPTION_NAME\_ Identifier of the new exception class.
 * @param \_EXCEPTION_BASE\_ Base exception class accepting a @c std::string
 *        constructor argument (e.g., @c std::runtime_error or
 *        @c std::logic_error).
 */
#define NCPA_DEFINE_EXCEPTION( _EXCEPTION_NAME_, _EXCEPTION_BASE_ )           \
    class _EXCEPTION_NAME_ : public _EXCEPTION_BASE_ {                        \
        public:                                                               \
            explicit _EXCEPTION_NAME_( const std::string& msg = "" ) :        \
                _EXCEPTION_BASE_( msg.empty()                                 \
                                      ? std::string( #_EXCEPTION_NAME_ )      \
                                      : std::string( #_EXCEPTION_NAME_ )      \
                                            + ": " + msg ) {}                 \
    };

/**
 * @namespace NCPA
 * @brief Root namespace for the NCPA C++ scientific computing and utility
 *        library.
 */
namespace NCPA {
    /**
     * @brief Exception thrown when an invoked method or operation is not
     *        implemented.
     *
     * Inherits from @c std::logic_error and formats messages with the
     * @c "NotImplementedError" prefix.
     */
    NCPA_DEFINE_EXCEPTION( NotImplementedError, std::logic_error )
    // class NotImplementedError : public std::logic_error {
    //     public:
    //         NotImplementedError( const std::string& message
    //                              = "Not implemented" ) :
    //             std::logic_error( message ) {}
    // };
}  // namespace NCPA

/**
 * @def THROW_METHOD_NOT_IMPLEMENTED
 * @brief Throws an @ref NCPA::NotImplementedError annotated with the enclosing
 *        function name (@c __func__).
 */
#ifndef THROW_METHOD_NOT_IMPLEMENTED
#  define THROW_METHOD_NOT_IMPLEMENTED                         \
      throw NCPA::NotImplementedError( std::string( __func__ ) \
                                       + ": Not implemented" )
#endif

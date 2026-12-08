/**
 * @file NCPA/logging.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Multi-sink severity-filtered logging framework and null stream
 *        utilities.
 *
 * Provides the singleton @ref NCPA::logging::Logger class supporting multiple
 * named stream and file sinks with independent @ref NCPA::logging::log_level_t
 * thresholds, stream-style logging macros (@ref NCPA_DEBUG, @ref NCPA_INFO,
 * @ref NCPA_WARNING, @ref NCPA_ERROR, @ref NCPA_CRITICAL), and the
 * @ref NCPA::logging::NullStream sink for discarding output.
 *
 * @code{.cpp}
 * #include "NCPA/logging.hpp"
 * #include <iostream>
 *
 * NCPA::logging::logger.set_level( NCPA::logging::log_level_t::DEBUG );
 * NCPA::logging::logger.add_logger( "file", NCPA::logging::log_level_t::WARNING );
 * NCPA::logging::logger.set_output( "file", "warnings.log" );
 *
 * NCPA_INFO << "Starting simulation" << std::endl;
 * NCPA_WARNING << "Low resolution grid detected" << std::endl;
 * @endcode
 */
#pragma once

#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace NCPA {
    /**
     * @namespace NCPA::logging
     * @brief Severity-based logging facilities and no-op output streams.
     */
    namespace logging {
        /**
         * @brief Logging verbosity and severity levels ordered from silent to
         *        most verbose.
         */
        enum class log_level_t {
            NONE = 0,  ///< Suppress all log output.
            CRITICAL,  ///< Critical errors causing imminent failure.
            ERROR,     ///< Recoverable or fatal error messages.
            WARNING,   ///< Non-fatal warning messages.
            INFO,      ///< General informational messages.
            DEBUG      ///< Detailed diagnostic and debugging messages.
        };

        namespace details {
            class _logger;
            class _file_logger;
        }  // namespace details
        class Logger;
    }  // namespace logging
}  // namespace NCPA

namespace NCPA {
    namespace logging {
        namespace details {
            constexpr char _default_logger_name[] = "default";
#ifdef NCPA_DEFAULT_LOG_LEVEL
            constexpr log_level_t _default_log_level = NCPA_DEFAULT_LOG_LEVEL;
#else
            constexpr log_level_t _default_log_level = log_level_t::INFO;
#endif

            class _logger {
                public:
                    _logger( log_level_t level, std::ostream& stream ) :
                        _level { level },
                        _current_level { log_level_t::INFO },
                        _stream { &stream } {}

                    explicit _logger( log_level_t level ) :
                        _logger( level, std::cout ) {}

                    _logger() : _logger( log_level_t::INFO, std::cout ) {}

                    virtual ~_logger() = default;

                    virtual void flush() { stream().flush(); }

                    log_level_t level() const { return _level; }

                    template<typename T>
                    _logger& log( log_level_t level, const T& message ) {
                        if (level <= _level) {
                            stream() << message;
                        }
                        return *this;
                    }

                    virtual _logger& set_level( log_level_t newlevel ) {
                        _level = newlevel;
                        return *this;
                    }

                    virtual _logger& set_stream( std::ostream& newstream ) {
                        _stream = &newstream;
                        return *this;
                    }

                    virtual std::ostream& stream() { return *_stream; }

                    template<typename T>
                    _logger& operator<<( const T& msg ) {
                        if (_current_level <= _level) {
                            stream() << msg;
                        }
                        return *this;
                    }

                    _logger& operator<<(
                        NCPA::logging::log_level_t new_level ) {
                        _current_level = new_level;
                        return *this;
                    }

                private:
                    NCPA::logging::log_level_t _level, _current_level;
                    std::ostream *_stream;
            };

            class _file_logger : public _logger {
                public:
                    _file_logger( const std::string& filename,
                                  log_level_t level = _default_log_level ) :
                        _logger( level ), _filename { filename } {
                        _open_stream();
                        set_stream( _fstream );
                    }

                    ~_file_logger() override { _close_stream(); }

                private:
                    std::string _filename;
                    std::ofstream _fstream;

                    void _close_stream() {
                        if (_fstream.is_open()) {
                            _fstream.close();
                        }
                    }

                    void _open_stream() {
                        _fstream.open( _filename, std::ios_base::out
                                                      | std::ios_base::app );
                        if (!_fstream.is_open()) {
                            throw std::runtime_error( "Failed to open file "
                                                      + _filename );
                        }
                    }
            };
        }  // namespace details

        /**
         * @brief Singleton multi-sink logger dispatching messages to named
         *        stream and file targets based on per-sink severity levels.
         *
         * Access the global instance via @ref Logger::logger() or the
         * @ref NCPA::logging::logger reference. Each named sink filters
         * incoming messages according to its configured @ref log_level_t.
         */
        class Logger {
            public:
                /** @brief Deleted copy constructor (singleton). */
                Logger( const Logger& )            = delete;
                /** @brief Deleted copy assignment operator (singleton). */
                Logger& operator=( const Logger& ) = delete;
                /** @brief Deleted move constructor (singleton). */
                Logger( Logger&& )                 = delete;
                /** @brief Deleted move assignment operator (singleton). */
                Logger& operator=( Logger&& )      = delete;

                /**
                 * @brief Returns the global singleton @c Logger instance.
                 * @return Reference to the unique @c Logger instance.
                 */
                static Logger& logger() {
                    static Logger instance;
                    return instance;
                }

                /**
                 * @brief Ensures the default logger sink is initialized.
                 *
                 * If the default logger sink does not yet exist, registers it
                 * writing to @c std::cout with verbosity @p loglevel.
                 *
                 * @param loglevel Initial severity threshold for the default
                 *        sink (defaults to @ref default_level()).
                 */
                void init( log_level_t loglevel
                           = details::_default_log_level ) {
                    if (_loggers.count( _default ) == 0) {
                        add_logger( _default, loglevel );
                    }
                }

                /**
                 * @brief Registers a new named logger sink writing to
                 *        @c std::cout.
                 * @param loggername Unique name identifying the new sink.
                 * @param loglevel Severity threshold for the new sink
                 *        (defaults to @ref default_level()).
                 * @return Reference to this @c Logger for method chaining.
                 * @throws std::range_error If a logger named @p loggername
                 *         already exists.
                 */
                Logger& add_logger( const std::string& loggername,
                                    log_level_t loglevel
                                    = details::_default_log_level ) {
                    assert_not_set( loggername );
                    _loggers[ loggername ]
                        = std::make_unique<details::_logger>( loglevel );
                    return *this;
                }

                /**
                 * @brief Sets the severity threshold for a named logger sink.
                 * @param loggername Name of an existing logger sink.
                 * @param newlevel New severity threshold to apply.
                 * @return Reference to this @c Logger for method chaining.
                 * @throws std::range_error If no logger named @p loggername
                 *         exists.
                 */
                Logger& set_level( const std::string& loggername,
                                   log_level_t newlevel ) {
                    assert_set( loggername );
                    _loggers.at( loggername )->set_level( newlevel );
                    return *this;
                }

                /**
                 * @brief Sets the severity threshold for the default logger
                 *        sink.
                 * @param newlevel New severity threshold to apply.
                 * @return Reference to this @c Logger for method chaining.
                 */
                Logger& set_level( log_level_t newlevel ) {
                    init();
                    return set_level( _default, newlevel );
                }

                /**
                 * @brief Redirects a named logger sink to an existing
                 *        @c std::ostream, preserving its current level.
                 * @param loggername Name of an existing logger sink.
                 * @param stream Output stream to write to (must outlive the
                 *        logger binding).
                 * @return Reference to this @c Logger for method chaining.
                 * @throws std::range_error If no logger named @p loggername
                 *         exists.
                 */
                Logger& set_output( const std::string& loggername,
                                    std::ostream& stream ) {
                    assert_set( loggername );
                    log_level_t lvl = _loggers.at( loggername )->level();
                    _loggers[ loggername ]
                        = std::make_unique<details::_logger>( lvl, stream );
                    return *this;
                }

                /**
                 * @brief Redirects the default logger sink to an existing
                 *        @c std::ostream.
                 * @param stream Output stream to write to (must outlive the
                 *        logger binding).
                 * @return Reference to this @c Logger for method chaining.
                 */
                Logger& set_output( std::ostream& stream ) {
                    init();
                    return set_output( _default, stream );
                }

                /**
                 * @brief Directs a named logger sink to append output to a
                 *        file.
                 *
                 * If @p loggername already exists, its severity threshold is
                 * preserved; otherwise a new file sink is created using
                 * @ref default_level().
                 *
                 * @param loggername Name of the logger sink to configure or
                 *        create.
                 * @param filename Path to the output log file (opened in
                 *        append mode).
                 * @return Reference to this @c Logger for method chaining.
                 * @throws std::runtime_error If @p filename cannot be opened.
                 */
                Logger& set_output( const std::string& loggername,
                                    const std::string& filename ) {
                    log_level_t lvl = details::_default_log_level;
                    auto it         = _loggers.find( loggername );
                    if (it != _loggers.end()) {
                        lvl = it->second->level();
                    }
                    _loggers[ loggername ]
                        = std::make_unique<details::_file_logger>( filename,
                                                                   lvl );
                    return *this;
                }

                /**
                 * @brief Directs the default logger sink to append output to a
                 *        file.
                 * @param filename Path to the output log file (opened in
                 *        append mode).
                 * @return Reference to this @c Logger for method chaining.
                 * @throws std::runtime_error If @p filename cannot be opened.
                 */
                Logger& set_output( const std::string& filename ) {
                    return set_output( _default, filename );
                }

                /**
                 * @brief Inserts a value or @ref log_level_t into all
                 *        registered logger sinks.
                 * @tparam T Type of the value or level being inserted.
                 * @param log Target @c Logger instance.
                 * @param msg Message fragment or @ref log_level_t to forward.
                 * @return Reference to @p log.
                 */
                template<typename T>
                friend Logger& operator<<( Logger& log, const T& msg ) {
                    return log.pass_on( msg );
                }

                /**
                 * @brief Applies an @c std::ostream manipulator (such as
                 *        @c std::endl or @c std::flush) to all sinks.
                 * @param log Target @c Logger instance.
                 * @param f Stream manipulator function pointer.
                 * @return Reference to @p log.
                 */
                friend Logger& operator<<(
                    Logger& log, std::ostream& ( *f )(std::ostream&)) {
                    return log.pass_on( f );
                }

                /**
                 * @brief Applies an @c std::ios_base manipulator (such as
                 *        @c std::fixed or @c std::hex) to all sinks.
                 * @param log Target @c Logger instance.
                 * @param f Stream format flag manipulator function pointer.
                 * @return Reference to @p log.
                 */
                friend Logger& operator<<(
                    Logger& log, std::ios_base& ( *f )(std::ios_base&)) {
                    return log.pass_on( f );
                }

                /**
                 * @brief Forwards a message or manipulator to every registered
                 *        sink.
                 * @tparam T Type of the item to forward.
                 * @param msg Item to insert into each sink.
                 * @return Reference to this @c Logger for method chaining.
                 */
                template<typename T>
                Logger& pass_on( const T& msg ) {
                    init();
                    for (auto& kv : _loggers) {
                        *( kv.second ) << msg;
                    }
                    return *this;
                }

                /**
                 * @brief Verifies that a logger sink with the given name is
                 *        registered.
                 * @param loggername Name of the logger sink to verify.
                 * @throws std::range_error If no logger named @p loggername
                 *         exists.
                 */
                void assert_set( const std::string& loggername ) const {
                    if (_loggers.count( loggername ) == 0) {
                        throw std::range_error( "No logger named " + loggername
                                                + " has been set" );
                    }
                }

                /**
                 * @brief Verifies that no logger sink with the given name is
                 *        registered.
                 * @param loggername Name of the logger sink to check.
                 * @throws std::range_error If a logger named @p loggername
                 *         is already registered.
                 */
                void assert_not_set( const std::string& loggername ) const {
                    if (_loggers.count( loggername ) == 1) {
                        throw std::range_error( "A logger named " + loggername
                                                + " has already been set" );
                    }
                }

                /**
                 * @brief Flushes the output streams of all registered logger
                 *        sinks.
                 * @return Reference to this @c Logger for method chaining.
                 */
                Logger& flush() {
                    for (auto& kv : _loggers) {
                        kv.second->flush();
                    }
                    return *this;
                }

            private:
                Logger() : _default { details::_default_logger_name } {
                    init();
                }

                std::unordered_map<std::string,
                                   std::unique_ptr<details::_logger>>
                    _loggers;
                std::string _default;
        };

        /**
         * @brief Returns the compile-time default logging severity level.
         *
         * Defaults to @ref log_level_t::INFO unless overridden by defining
         * @c NCPA_DEFAULT_LOG_LEVEL prior to including this header.
         *
         * @return The default @ref log_level_t.
         */
        inline constexpr log_level_t default_level() {
            return details::_default_log_level;
        }

        /**
         * @brief Reports whether the compile-time default log level is
         *        @ref log_level_t::DEBUG.
         * @return @c true if @ref default_level() equals
         *         @ref log_level_t::DEBUG, @c false otherwise.
         */
        inline constexpr bool default_level_is_debug() {
            return ( default_level() == log_level_t::DEBUG );
        }

        /**
         * @brief Convenience global reference to the singleton
         *        @ref Logger instance.
         */
        inline Logger& logger = Logger::logger();

        /**
         * @brief Stream buffer that silently discards all written characters.
         */
        struct NullBuffer : std::streambuf {
            /**
             * @brief Consumes and discards a single character.
             * @param c Character value passed by @c std::streambuf.
             * @return @p c unchanged to indicate success.
             */
            int overflow( int c ) override { return c; }
        };

        namespace details {
            struct _NullBufferBase {
                NullBuffer m_buf;
            };
        }  // namespace details

        /**
         * @brief Output stream that silently discards all data inserted into
         *        it.
         */
        class NullStream : private details::_NullBufferBase,
                           public std::ostream {
            public:
                /** @brief Constructs a @c NullStream backed by a @ref NullBuffer. */
                NullStream() : std::ostream( &m_buf ) {}
        };

    }  // namespace logging
}  // namespace NCPA

/** @brief Streams subsequent output to @ref NCPA::logging::logger at @ref NCPA::logging::log_level_t::DEBUG. */
#define NCPA_DEBUG    NCPA::logging::logger << NCPA::logging::log_level_t::DEBUG
/** @brief Streams subsequent output to @ref NCPA::logging::logger at @ref NCPA::logging::log_level_t::INFO. */
#define NCPA_INFO     NCPA::logging::logger << NCPA::logging::log_level_t::INFO
/** @brief Streams subsequent output to @ref NCPA::logging::logger at @ref NCPA::logging::log_level_t::ERROR. */
#define NCPA_ERROR    NCPA::logging::logger << NCPA::logging::log_level_t::ERROR
/** @brief Streams subsequent output to @ref NCPA::logging::logger at @ref NCPA::logging::log_level_t::WARNING. */
#define NCPA_WARNING  NCPA::logging::logger << NCPA::logging::log_level_t::WARNING
/** @brief Streams subsequent output to @ref NCPA::logging::logger at @ref NCPA::logging::log_level_t::CRITICAL. */
#define NCPA_CRITICAL NCPA::logging::logger << NCPA::logging::log_level_t::CRITICAL

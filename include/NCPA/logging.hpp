#pragma once

#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace NCPA {
    namespace logging {
        enum class log_level_t {
            NONE = 0,
            CRITICAL,
            ERROR,
            WARNING,
            INFO,
            DEBUG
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

        class Logger {
            public:
                Logger( const Logger& )            = delete;
                Logger& operator=( const Logger& ) = delete;
                Logger( Logger&& )                 = delete;
                Logger& operator=( Logger&& )      = delete;

                static Logger& logger() {
                    static Logger instance;
                    return instance;
                }

                void init( log_level_t loglevel
                           = details::_default_log_level ) {
                    if (_loggers.count( _default ) == 0) {
                        add_logger( _default, loglevel );
                    }
                }

                Logger& add_logger( const std::string& loggername,
                                    log_level_t loglevel
                                    = details::_default_log_level ) {
                    assert_not_set( loggername );
                    _loggers[ loggername ]
                        = std::make_unique<details::_logger>( loglevel );
                    return *this;
                }

                Logger& set_level( const std::string& loggername,
                                   log_level_t newlevel ) {
                    assert_set( loggername );
                    _loggers.at( loggername )->set_level( newlevel );
                    return *this;
                }

                Logger& set_level( log_level_t newlevel ) {
                    init();
                    return set_level( _default, newlevel );
                }

                Logger& set_output( const std::string& loggername,
                                    std::ostream& stream ) {
                    assert_set( loggername );
                    log_level_t lvl = _loggers.at( loggername )->level();
                    _loggers[ loggername ]
                        = std::make_unique<details::_logger>( lvl, stream );
                    return *this;
                }

                Logger& set_output( std::ostream& stream ) {
                    init();
                    return set_output( _default, stream );
                }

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

                Logger& set_output( const std::string& filename ) {
                    return set_output( _default, filename );
                }

                template<typename T>
                friend Logger& operator<<( Logger& log, const T& msg ) {
                    return log.pass_on( msg );
                }

                friend Logger& operator<<(
                    Logger& log, std::ostream& ( *f )(std::ostream&)) {
                    return log.pass_on( f );
                }

                friend Logger& operator<<(
                    Logger& log, std::ios_base& ( *f )(std::ios_base&)) {
                    return log.pass_on( f );
                }

                template<typename T>
                Logger& pass_on( const T& msg ) {
                    init();
                    for (auto& kv : _loggers) {
                        *( kv.second ) << msg;
                    }
                    return *this;
                }

                void assert_set( const std::string& loggername ) const {
                    if (_loggers.count( loggername ) == 0) {
                        throw std::range_error( "No logger named " + loggername
                                                + " has been set" );
                    }
                }

                void assert_not_set( const std::string& loggername ) const {
                    if (_loggers.count( loggername ) == 1) {
                        throw std::range_error( "A logger named " + loggername
                                                + " has already been set" );
                    }
                }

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

        inline constexpr log_level_t default_level() {
            return details::_default_log_level;
        }

        inline constexpr bool default_level_is_debug() {
            return ( default_level() == log_level_t::DEBUG );
        }

        inline Logger& logger = Logger::logger();

        struct NullBuffer : std::streambuf {
            int overflow( int c ) override { return c; }
        };

        namespace details {
            struct _NullBufferBase {
                NullBuffer m_buf;
            };
        }  // namespace details

        class NullStream : private details::_NullBufferBase,
                           public std::ostream {
            public:
                NullStream() : std::ostream( &m_buf ) {}
        };

    }  // namespace logging
}  // namespace NCPA

#define NCPA_DEBUG    NCPA::logging::logger << NCPA::logging::log_level_t::DEBUG
#define NCPA_INFO     NCPA::logging::logger << NCPA::logging::log_level_t::INFO
#define NCPA_ERROR    NCPA::logging::logger << NCPA::logging::log_level_t::ERROR
#define NCPA_WARNING  NCPA::logging::logger << NCPA::logging::log_level_t::WARNING
#define NCPA_CRITICAL NCPA::logging::logger << NCPA::logging::log_level_t::CRITICAL

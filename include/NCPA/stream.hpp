/**
 * @file NCPA/stream.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Tee-style output stream and stream buffer forwarding to multiple
 *        destinations.
 *
 * Provides @ref NCPA::stream::MultiStreamBuffer and
 * @ref NCPA::stream::MultiOStream for writing a single formatted output
 * stream simultaneously to multiple underlying @c std::ostream or
 * @c std::streambuf destinations (e.g., console and log file).
 *
 * @code{.cpp}
 * #include "NCPA/stream.hpp"
 * #include <fstream>
 * #include <iostream>
 *
 * std::ofstream logfile( "run.log" );
 * NCPA::stream::MultiOStream tee;
 * tee.add( std::cout );
 * tee.add( logfile );
 * tee << "Written to both stdout and run.log" << std::endl;
 * @endcode
 */
#pragma once

#include <algorithm>
#include <ostream>
#include <streambuf>
#include <vector>

namespace NCPA {
    /**
     * @namespace NCPA::stream
     * @brief Custom stream buffer and output stream adapters.
     */
    namespace stream {
        /**
         * @brief A @c std::streambuf that duplicates all written characters to
         *        a collection of target stream buffers.
         *
         * Target buffers are non-owning pointers and must remain valid while
         * registered in the @c MultiStreamBuffer.
         */
        class MultiStreamBuffer : public std::streambuf {
            public:
                /** @brief Default constructor creating an empty buffer fan-out. */
                MultiStreamBuffer() = default;

                /**
                 * @brief Registers the underlying buffer of an output stream as
                 *        a target.
                 * @param os Output stream whose @c rdbuf() will receive output.
                 */
                void add( std::ostream& os ) { add( os.rdbuf() ); }

                /**
                 * @brief Registers a raw stream buffer as a target.
                 *
                 * Null pointers are safely ignored.
                 *
                 * @param buf Non-owning pointer to a target @c std::streambuf.
                 */
                void add( std::streambuf *buf ) {
                    if (buf != nullptr) {
                        _buffers.push_back( buf );
                    }
                }

                /** @brief Removes all registered target stream buffers. */
                void clear() { _buffers.clear(); }

            protected:
                /**
                 * @brief Writes a single character to all registered buffers.
                 * @param c Character to write (or @c traits_type::eof()).
                 * @return @p c on success (or @c traits_type::not_eof(c) for
                 *         EOF), or @c traits_type::eof() if any target failed.
                 */
                int_type overflow( int_type c ) override {
                    if (traits_type::eq_int_type( c, traits_type::eof() )) {
                        return traits_type::not_eof( c );
                    }
                    bool failed        = false;
                    const char ch      = traits_type::to_char_type( c );
                    for (auto *buf : _buffers) {
                        if (traits_type::eq_int_type(
                                buf->sputc( ch ), traits_type::eof() )) {
                            failed = true;
                        }
                    }
                    return failed ? traits_type::eof() : c;
                }

                /**
                 * @brief Writes a character sequence to all registered buffers.
                 * @param s Pointer to the character array to write.
                 * @param n Number of characters to write.
                 * @return Minimum number of characters written across all
                 *         targets (or @p n if no targets are registered).
                 */
                std::streamsize xsputn( const char *s,
                                        std::streamsize n ) override {
                    std::streamsize min_written = n;
                    for (auto *buf : _buffers) {
                        min_written
                            = std::min( min_written, buf->sputn( s, n ) );
                    }
                    return min_written;
                }

                /**
                 * @brief Synchronizes (flushes) all registered buffers.
                 * @return @c 0 if all buffers flushed successfully, or @c -1
                 *         if any target buffer failed to flush.
                 */
                int sync() override {
                    int result = 0;
                    for (auto *buf : _buffers) {
                        if (buf->pubsync() == -1) {
                            result = -1;
                        }
                    }
                    return result;
                }

            private:
                std::vector<std::streambuf *> _buffers;
        };

        namespace details {
            struct _MultiStreamBufferBase {
                MultiStreamBuffer _buffer;
            };
        }  // namespace details

        /**
         * @brief Output stream that broadcasts formatted output to multiple
         *        registered @c std::ostream or @c std::streambuf targets.
         */
        class MultiOStream : private details::_MultiStreamBufferBase,
                             public std::ostream {
            public:
                /** @brief Constructs an empty @c MultiOStream with no targets. */
                MultiOStream() : std::ostream( &_buffer ) {}

                /**
                 * @brief Adds an output stream as a broadcast destination.
                 * @param os Output stream to receive copies of written output
                 *        (must outlive its registration).
                 */
                void add( std::ostream& os ) { _buffer.add( os ); }

                /**
                 * @brief Adds a stream buffer as a broadcast destination.
                 * @param buf Non-owning pointer to a target @c std::streambuf.
                 */
                void add( std::streambuf *buf ) { _buffer.add( buf ); }

                /** @brief Removes all registered output destinations. */
                void clear() { _buffer.clear(); }
        };

    }  // namespace stream
}  // namespace NCPA

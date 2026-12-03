#pragma once

#include <algorithm>
#include <ostream>
#include <streambuf>
#include <vector>

namespace NCPA {
    namespace stream {
        class MultiStreamBuffer : public std::streambuf {
            public:
                MultiStreamBuffer() = default;

                void add( std::ostream& os ) { add( os.rdbuf() ); }

                void add( std::streambuf *buf ) {
                    if (buf != nullptr) {
                        _buffers.push_back( buf );
                    }
                }

                void clear() { _buffers.clear(); }

            protected:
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

                std::streamsize xsputn( const char *s,
                                        std::streamsize n ) override {
                    std::streamsize min_written = n;
                    for (auto *buf : _buffers) {
                        min_written
                            = std::min( min_written, buf->sputn( s, n ) );
                    }
                    return min_written;
                }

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

        class MultiOStream : private details::_MultiStreamBufferBase,
                             public std::ostream {
            public:
                MultiOStream() : std::ostream( &_buffer ) {}

                void add( std::ostream& os ) { _buffer.add( os ); }

                void add( std::streambuf *buf ) { _buffer.add( buf ); }

                void clear() { _buffer.clear(); }
        };

    }  // namespace stream
}  // namespace NCPA

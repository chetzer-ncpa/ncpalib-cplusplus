#pragma once

#include "NCPA/arrays/declarations.hpp"

#include <algorithm>
#include <vector>

namespace NCPA {
    namespace arrays {
        class Odometer {
            public:
                Odometer() = default;

                Odometer( std::vector<size_t>& limits ) :
                    _limits {}, _current {} {
                    set_limits( limits );
                }

                void set_limits( std::vector<size_t> newlimits ) {
                    _limits = std::move( newlimits );
                    std::reverse( _limits.begin(), _limits.end() );
                    reset();
                }

                void zero_indices( size_t increment_index ) {
                    _current.at( increment_index ) = 0;
                    if (increment_index > 0) {
                        zero_indices( increment_index - 1 );
                    }
                }

                std::vector<size_t> tap() {
                    if (_done) {
                        return reverse( max_reading() );
                    }

                    auto result = reverse( _current );

                    bool carry = true;

                    for (size_t i = 0; carry && i < _limits.size(); ++i) {
                        ++_current[ i ];

                        carry = ( _current[ i ] >= _limits[ i ] );

                        if (carry) {
                            _current[ i ] = 0;
                        }
                    }

                    if (carry) {
                        _done = true;
                    }

                    return result;
                }

                std::vector<size_t> reverse(
                    const std::vector<size_t> in ) const {
                    std::vector<size_t> out = in;
                    std::reverse( out.begin(), out.end() );
                    return out;
                }

                std::vector<size_t> max_reading() const {
                    std::vector<size_t> v = _limits;
                    for (auto& val : v) {
                        --val;
                    }
                    return v;
                }

                bool done() const { return _done; }

                bool ready() const { return !( _limits.empty() ); }

                explicit operator bool() const noexcept {
                    return ( ready() && !_done );
                }

                void reset() {
                    _current.resize( _limits.size(), 0 );
                    _done = false;
                }

            private:
                std::vector<size_t> _limits;
                std::vector<size_t> _current;
                bool _done;
        };
    }  // namespace arrays
}  // namespace NCPA

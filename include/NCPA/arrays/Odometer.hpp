#pragma once

#include "NCPA/arrays/declarations.hpp"

#include <algorithm>
#include <utility>
#include <vector>

namespace NCPA {
    namespace arrays {
        class Odometer {
            public:
                Odometer() = default;

                explicit Odometer( std::vector<size_t> limits ) {
                    set_limits( std::move( limits ) );
                }

                void set_limits( std::vector<size_t> newlimits ) {
                    _limits = std::move( newlimits );
                    reset();
                }

                const std::vector<size_t>& current() const noexcept {
                    return _current;
                }

                bool advance() {
                    if (_done) {
                        return false;
                    }

                    bool carry = true;
                    for (size_t i = _limits.size(); carry && i-- > 0;) {
                        ++_current[ i ];
                        carry = ( _current[ i ] >= _limits[ i ] );
                        if (carry) {
                            _current[ i ] = 0;
                        }
                    }

                    if (carry) {
                        _done = true;
                    }
                    return !_done;
                }

                std::vector<size_t> tap() {
                    if (_done) {
                        return max_reading();
                    }

                    std::vector<size_t> result = _current;
                    advance();
                    return result;
                }

                std::vector<size_t> max_reading() const {
                    if (!ready()) {
                        return {};
                    }
                    std::vector<size_t> v = _limits;
                    for (auto& val : v) {
                        --val;
                    }
                    return v;
                }

                bool done() const noexcept { return _done; }

                bool ready() const noexcept {
                    return !_limits.empty()
                        && std::all_of( _limits.begin(), _limits.end(),
                                        []( size_t n ) { return n > 0; } );
                }

                explicit operator bool() const noexcept {
                    return ready() && !_done;
                }

                void reset() {
                    _current.assign( _limits.size(), 0 );
                    _done = !ready();
                }

            private:
                std::vector<size_t> _limits;
                std::vector<size_t> _current;
                bool _done = true;
        };
    }  // namespace arrays
}  // namespace NCPA

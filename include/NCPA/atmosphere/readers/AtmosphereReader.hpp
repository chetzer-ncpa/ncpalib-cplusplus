/**
 * @file AtmosphereReader.hpp
 * @brief Value-semantics wrapper and factory for `Configurable` atmosphere
 *        readers.
 *
 * `NCPA::atmos::AtmosphereReader` owns a polymorphic
 * `abstract_atmosphere_reader` engine, forwarding its `Configurable` parameter
 * API and `read()` methods without pointer syntax.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere.hpp"
 *
 * using namespace NCPA::atmos;
 *
 * auto reader = AtmosphereReaderFactory::build( reader_type_t::NCPAPROP_2D );
 * reader.set_parameter( "filename", "test_atmosphere_2d.ncpaprop" )
 *       .set_parameter( "range_units", "km" )
 *       .set_parameter( "mode", reader_mode_t::GRID );
 * Atmosphere atm = reader.read();
 * @endcode
 */
#pragma once

#include "NCPA/atmosphere/Atmosphere.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReaderBase.hpp"
#include "NCPA/atmosphere/readers/NCPAPropReader1D.hpp"
#include "NCPA/atmosphere/readers/NCPAPropReader2D.hpp"
#include "NCPA/configuration.hpp"

#include <istream>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace NCPA {
    namespace atmos {

        class AtmosphereReader {
            public:
                AtmosphereReader() = default;

                explicit AtmosphereReader( reader_ptr_t engine ) :
                    _ptr( std::move( engine ) ) {}

                AtmosphereReader( const AtmosphereReader& other ) :
                    _ptr( other._ptr ? other._ptr->clone() : nullptr ) {}

                AtmosphereReader( AtmosphereReader&& ) noexcept = default;
                ~AtmosphereReader()                             = default;

                AtmosphereReader& operator=( AtmosphereReader other ) {
                    swap( *this, other );
                    return *this;
                }

                friend void swap( AtmosphereReader& a,
                                  AtmosphereReader& b ) noexcept {
                    using std::swap;
                    swap( a._ptr, b._ptr );
                }

                explicit operator bool() const noexcept {
                    return static_cast<bool>( _ptr );
                }

                abstract_atmosphere_reader *engine() noexcept {
                    return _ptr.get();
                }

                const abstract_atmosphere_reader *engine() const noexcept {
                    return _ptr.get();
                }

                // Forward Configurable API
                NCPA::config::Configuration& config() {
                    _check_pointer();
                    return _ptr->config();
                }

                const NCPA::config::Configuration& config() const {
                    _check_pointer();
                    return _ptr->config();
                }

                bool has_parameter( std::string_view name ) const {
                    _check_pointer();
                    return _ptr->has_parameter( name );
                }

                template<typename T>
                AtmosphereReader& set_parameter( std::string_view name,
                                                 T&& value ) {
                    _check_pointer();
                    _ptr->set_parameter( name, std::forward<T>( value ) );
                    return *this;
                }

                template<typename T>
                T get_parameter( std::string_view name ) const {
                    _check_pointer();
                    return _ptr->get_parameter<T>( name );
                }

                std::string help_text() const {
                    _check_pointer();
                    return _ptr->help_text();
                }

                // Read operations
                Atmosphere read() const {
                    _check_pointer();
                    return _ptr->read();
                }

                Atmosphere read( const std::string& filename ) {
                    _check_pointer();
                    return _ptr->read( filename );
                }

                Atmosphere read( std::istream& in ) const {
                    _check_pointer();
                    return _ptr->read( in );
                }

                Atmosphere read( std::istream& data_in,
                                 std::istream& header_in ) const {
                    _check_pointer();
                    return _ptr->read( data_in, header_in );
                }

            private:
                void _check_pointer() const {
                    if (!_ptr) {
                        throw std::logic_error(
                            "AtmosphereReader: internal engine is null" );
                    }
                }

                reader_ptr_t _ptr;
        };

        class AtmosphereReaderFactory {
            public:
                static bool can_build( reader_type_t type ) noexcept {
                    switch (type) {
                        case reader_type_t::NCPAPROP_1D:
                        case reader_type_t::NCPAPROP_2D:
                            return true;
                        default:
                            return false;
                    }
                }

                static AtmosphereReader build( reader_type_t type ) {
                    switch (type) {
                        case reader_type_t::NCPAPROP_1D:
                            return AtmosphereReader(
                                std::make_unique<NCPAPropReader1D>() );
                        case reader_type_t::NCPAPROP_2D:
                            return AtmosphereReader(
                                std::make_unique<NCPAPropReader2D>() );
                        default:
                            throw std::invalid_argument(
                                "AtmosphereReaderFactory::build: unsupported "
                                "reader_type_t" );
                    }
                }
        };

    }  // namespace atmos
}  // namespace NCPA

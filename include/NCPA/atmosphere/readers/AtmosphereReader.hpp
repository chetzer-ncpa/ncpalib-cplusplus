/**
 * @file NCPA/atmosphere/readers/AtmosphereReader.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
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

        /**
         * @brief Value-semantics polymorphic wrapper around an
         *        `abstract_atmosphere_reader` engine.
         *
         * Provides deep copy semantics and forwards the `Configurable`
         * parameter interface (`config`, `has_parameter`, `set_parameter`,
         * `get_parameter`, `help_text`) and all `read()` overloads.
         */
        class AtmosphereReader {
            public:
                /// @brief Default constructor creating an empty (null) reader.
                AtmosphereReader() = default;

                /**
                 * @brief Constructs a reader taking ownership of an
                 *        `abstract_atmosphere_reader` engine.
                 * @param engine Owning pointer to the reader engine.
                 */
                explicit AtmosphereReader( reader_ptr_t engine ) :
                    _ptr( std::move( engine ) ) {}

                /**
                 * @brief Deep copy constructor via polymorphic `clone()`.
                 * @param other Reader to copy.
                 */
                AtmosphereReader( const AtmosphereReader& other ) :
                    _ptr( other._ptr ? other._ptr->clone() : nullptr ) {}

                /// @brief Defaulted move constructor.
                AtmosphereReader( AtmosphereReader&& ) noexcept = default;
                /// @brief Defaulted destructor.
                ~AtmosphereReader()                             = default;

                /**
                 * @brief Copy-and-swap assignment operator.
                 * @param other Source reader passed by value.
                 * @return Reference to `*this`.
                 */
                AtmosphereReader& operator=( AtmosphereReader other ) {
                    swap( *this, other );
                    return *this;
                }

                /**
                 * @brief Swaps two `AtmosphereReader` instances without throwing.
                 * @param a First reader.
                 * @param b Second reader.
                 */
                friend void swap( AtmosphereReader& a,
                                  AtmosphereReader& b ) noexcept {
                    using std::swap;
                    swap( a._ptr, b._ptr );
                }

                /**
                 * @brief Checks whether this wrapper owns a non-null engine.
                 * @return `true` if populated, `false` if empty.
                 */
                explicit operator bool() const noexcept {
                    return static_cast<bool>( _ptr );
                }

                /**
                 * @brief Returns a non-owning mutable pointer to the
                 *        underlying reader engine.
                 * @return Pointer to engine, or `nullptr` if empty.
                 */
                abstract_atmosphere_reader *engine() noexcept {
                    return _ptr.get();
                }

                /**
                 * @brief Returns a non-owning const pointer to the underlying
                 *        reader engine.
                 * @return Const pointer to engine, or `nullptr` if empty.
                 */
                const abstract_atmosphere_reader *engine() const noexcept {
                    return _ptr.get();
                }

                // Forward Configurable API
                /**
                 * @brief Returns a mutable reference to the reader's
                 *        `NCPA::config::Configuration`.
                 * @return Mutable reference to the configuration object.
                 * @throws std::logic_error If the internal engine is null.
                 */
                NCPA::config::Configuration& config() {
                    _check_pointer();
                    return _ptr->config();
                }

                /**
                 * @brief Returns a const reference to the reader's
                 *        `NCPA::config::Configuration`.
                 * @return Const reference to the configuration object.
                 * @throws std::logic_error If the internal engine is null.
                 */
                const NCPA::config::Configuration& config() const {
                    _check_pointer();
                    return _ptr->config();
                }

                /**
                 * @brief Checks whether the underlying reader defines a
                 *        configuration parameter named @p name.
                 * @param name Parameter name.
                 * @return `true` if the parameter exists, `false` otherwise.
                 * @throws std::logic_error If the internal engine is null.
                 */
                bool has_parameter( std::string_view name ) const {
                    _check_pointer();
                    return _ptr->has_parameter( name );
                }

                /**
                 * @brief Sets a named configuration parameter on the
                 *        underlying reader.
                 * @tparam T Value type convertible to the parameter's stored type.
                 * @param name Parameter name.
                 * @param value New parameter value.
                 * @return Reference to `*this` for method chaining.
                 * @throws std::logic_error If the internal engine is null.
                 */
                template<typename T>
                AtmosphereReader& set_parameter( std::string_view name,
                                                 T&& value ) {
                    _check_pointer();
                    _ptr->set_parameter( name, std::forward<T>( value ) );
                    return *this;
                }

                /**
                 * @brief Retrieves the typed value of a named configuration
                 *        parameter.
                 * @tparam T Expected parameter value type.
                 * @param name Parameter name.
                 * @return Parameter value cast to @p T.
                 * @throws std::logic_error If the internal engine is null.
                 */
                template<typename T>
                T get_parameter( std::string_view name ) const {
                    _check_pointer();
                    return _ptr->get_parameter<T>( name );
                }

                /**
                 * @brief Returns formatted help text describing all registered
                 *        parameters of the underlying reader.
                 * @return Multi-line help string.
                 * @throws std::logic_error If the internal engine is null.
                 */
                std::string help_text() const {
                    _check_pointer();
                    return _ptr->help_text();
                }

                // Read operations
                /**
                 * @brief Reads an `Atmosphere` using the currently configured
                 *        parameters.
                 * @return Populated `Atmosphere`.
                 * @throws std::logic_error If the internal engine is null.
                 */
                Atmosphere read() const {
                    _check_pointer();
                    return _ptr->read();
                }

                /**
                 * @brief Sets `"filename"` and reads an `Atmosphere`.
                 * @param filename Path to the atmosphere file.
                 * @return Populated `Atmosphere`.
                 * @throws std::logic_error If the internal engine is null.
                 */
                Atmosphere read( const std::string& filename ) {
                    _check_pointer();
                    return _ptr->read( filename );
                }

                /**
                 * @brief Reads an `Atmosphere` from an input stream.
                 * @param in Input stream containing atmosphere data.
                 * @return Populated `Atmosphere`.
                 * @throws std::logic_error If the internal engine is null.
                 */
                Atmosphere read( std::istream& in ) const {
                    _check_pointer();
                    return _ptr->read( in );
                }

                /**
                 * @brief Reads an `Atmosphere` from separate data and header
                 *        input streams.
                 * @param data_in Data input stream.
                 * @param header_in Header input stream.
                 * @return Populated `Atmosphere`.
                 * @throws std::logic_error If the internal engine is null.
                 */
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

        /**
         * @brief Factory for constructing built-in `AtmosphereReader`
         *        instances by `reader_type_t`.
         */
        class AtmosphereReaderFactory {
            public:
                /**
                 * @brief Checks whether the factory can construct a reader of
                 *        type @p type.
                 * @param type Reader type enum value.
                 * @return `true` if supported, `false` otherwise.
                 */
                static bool can_build( reader_type_t type ) noexcept {
                    switch (type) {
                        case reader_type_t::NCPAPROP_1D:
                        case reader_type_t::NCPAPROP_2D:
                            return true;
                        default:
                            return false;
                    }
                }

                /**
                 * @brief Builds an `AtmosphereReader` wrapping a concrete
                 *        reader of type @p type.
                 * @param type Built-in reader type (`NCPAPROP_1D` or `NCPAPROP_2D`).
                 * @return Constructed `AtmosphereReader`.
                 * @throws std::invalid_argument If @p type is not supported.
                 */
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

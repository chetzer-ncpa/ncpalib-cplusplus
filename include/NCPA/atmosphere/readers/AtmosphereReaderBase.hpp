/**
 * @file AtmosphereReaderBase.hpp
 * @brief Abstract `Configurable` base class for atmosphere readers.
 *
 * `NCPA::atmos::abstract_atmosphere_reader` inherits from
 * `NCPA::config::Configurable<abstract_atmosphere_reader>`, allowing any
 * reader implementation—from plain-text `ncpaprop` profiles to future
 * NetCDF/WRF readers—to declare arbitrary typed, validated configuration
 * parameters through a single uniform API.
 *
 * @code{.cpp}
 * // Any reader subclass registers its own parameters in its constructor:
 * class MyWRFReader : public NCPA::atmos::abstract_atmosphere_reader {
 *   public:
 *     MyWRFReader() {
 *         add_parameter( NCPA::config::Parameter( "filename", std::string{} )
 *                            .set_description( "Path to WRF NetCDF file" ) );
 *         add_parameter( NCPA::config::Parameter( "time_index", 0 )
 *                            .set_description( "NetCDF time slice index" ) );
 *     }
 *     NCPA::atmos::Atmosphere read() const override { ... }
 *     NCPA::atmos::reader_ptr_t clone() const override {
 *         return std::make_unique<MyWRFReader>( *this );
 *     }
 * };
 * @endcode
 */
#pragma once

#include "NCPA/atmosphere/Atmosphere.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/configuration.hpp"
#include "NCPA/exceptions.hpp"

#include <array>
#include <istream>
#include <memory>
#include <string>
#include <string_view>
#include <utility>

namespace NCPA {
    namespace config {
        template<>
        struct EnumMapping<NCPA::atmos::reader_mode_t> {
                static constexpr std::array<
                    std::pair<NCPA::atmos::reader_mode_t, std::string_view>, 3>
                    entries { {
                        { NCPA::atmos::reader_mode_t::GRID, "grid" },
                        { NCPA::atmos::reader_mode_t::PIECEWISE_STRATIFIED,
                          "piecewise_stratified" },
                        { NCPA::atmos::reader_mode_t::STRATIFIED,
                          "stratified" },
                    } };
        };
    }  // namespace config

    namespace atmos {

        class abstract_atmosphere_reader
            : public NCPA::config::Configurable<abstract_atmosphere_reader> {
            public:
                virtual ~abstract_atmosphere_reader() = default;

                virtual reader_ptr_t clone() const = 0;

                /**
                 * @brief Read an `Atmosphere` using the parameters currently
                 *        stored in `config()`.
                 */
                virtual Atmosphere read() const = 0;

                /**
                 * @brief Convenience helper that sets `"filename"` and invokes
                 *        `read()`.
                 */
                virtual Atmosphere read( const std::string& filename ) {
                    this->set_parameter( "filename", filename );
                    return this->read();
                }

                /**
                 * @brief Optional stream-based read for text/stream formats.
                 */
                virtual Atmosphere read( std::istream& /*in*/ ) const {
                    throw NCPA::NotImplementedError(
                        "Stream-based read() is not supported by this "
                        "atmosphere reader" );
                }

                /**
                 * @brief Optional dual-stream read (data stream + separate
                 *        header stream).
                 */
                virtual Atmosphere read( std::istream& /*data_in*/,
                                         std::istream& /*header_in*/ ) const {
                    throw NCPA::NotImplementedError(
                        "Dual-stream read() is not supported by this "
                        "atmosphere reader" );
                }
        };

    }  // namespace atmos
}  // namespace NCPA

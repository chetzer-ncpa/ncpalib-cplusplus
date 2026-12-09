/**
 * @file NCPA/atmosphere/readers/AtmosphereReaderBase.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 8, 2026
 * @version 1.1.0
 * @brief Abstract `Configurable` and `CloneBase` base class for atmosphere readers.
 *
 * `NCPA::atmos::abstract_atmosphere_reader` inherits from
 * `NCPA::config::Configurable<abstract_atmosphere_reader>` and
 * `NCPA::CloneBase<abstract_atmosphere_reader>`, allowing any reader
 * implementation—from plain-text `ncpaprop` profiles to NetCDF/WRF readers—to
 * declare arbitrary typed, validated configuration parameters through a single
 * uniform API and gain polymorphic `clone()` / `default_clone()` automatically
 * by inheriting from `NCPA::Cloneable<Derived, abstract_atmosphere_reader>`.
 *
 * @code{.cpp}
 * // Any reader subclass inherits from NCPA::Cloneable and registers its parameters:
 * class MyWRFReader
 *     : public NCPA::Cloneable<MyWRFReader,
 *                              NCPA::atmos::abstract_atmosphere_reader> {
 *   public:
 *     MyWRFReader() {
 *         add_parameter( NCPA::config::Parameter( "filename", std::string{} )
 *                            .set_description( "Path to WRF NetCDF file" ) );
 *         add_parameter( NCPA::config::Parameter( "time_index", 0 )
 *                            .set_description( "NetCDF time slice index" ) );
 *     }
 *     NCPA::atmos::Atmosphere read() const override { ... }
 * };
 * @endcode
 */
#pragma once

#include "NCPA/atmosphere/Atmosphere.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/cloneable.hpp"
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
        /**
         * @brief String-to-enum mapping specialization enabling
         *        `NCPA::atmos::reader_mode_t` to be used as a `Configurable`
         *        parameter type.
         */
        template<>
        struct EnumMapping<NCPA::atmos::reader_mode_t> {
                /// @brief Mapping table between `reader_mode_t` values and string names.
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

        /**
         * @brief Abstract polymorphic base class for `Configurable` atmosphere
         *        file and stream readers.
         *
         * Inherits polymorphic cloning (`clone()` and `default_clone()`) from
         * `NCPA::CloneBase<abstract_atmosphere_reader>`. Concrete subclasses
         * should inherit from
         * `NCPA::Cloneable<Derived, abstract_atmosphere_reader>`, register
         * format-specific options via the inherited `NCPA::config::Configurable`
         * API, and implement `read()`.
         */
        class abstract_atmosphere_reader
            : public NCPA::config::Configurable<abstract_atmosphere_reader>,
              public NCPA::CloneBase<abstract_atmosphere_reader> {
            public:
                /// @brief Virtual destructor.
                virtual ~abstract_atmosphere_reader() = default;

                /**
                 * @brief Reads an `Atmosphere` using the parameters currently
                 *        stored in `config()`.
                 * @return Populated `Atmosphere` object.
                 */
                virtual Atmosphere read() const = 0;

                /**
                 * @brief Convenience helper that sets the `"filename"`
                 *        parameter and invokes `read()`.
                 * @param filename Path to the atmosphere input file.
                 * @return Populated `Atmosphere` object.
                 */
                virtual Atmosphere read( const std::string& filename ) {
                    this->set_parameter( "filename", filename );
                    return this->read();
                }

                /**
                 * @brief Optional stream-based read for text/stream formats.
                 * @return Populated `Atmosphere` object.
                 * @throws NCPA::NotImplementedError If unsupported by the subclass.
                 */
                virtual Atmosphere read( std::istream& /*in*/ ) const {
                    throw NCPA::NotImplementedError(
                        "Stream-based read() is not supported by this "
                        "atmosphere reader" );
                }

                /**
                 * @brief Optional dual-stream read (data stream plus separate
                 *        header stream).
                 * @return Populated `Atmosphere` object.
                 * @throws NCPA::NotImplementedError If unsupported by the subclass.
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

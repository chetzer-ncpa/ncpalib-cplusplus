/**
 * @file NCPA/atmosphere/readers/NCPAPropReader1D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief `Configurable` reader for 1-D `ncpaprop` ASCII atmosphere profiles.
 *
 * Parses `ncpaprop` 1-D files containing `#% <col>, <key>, <units>[, <val>]`
 * header declarations (`col = 0` for scalar properties, `col = 1` for the
 * vertical coordinate axis, `col >= 2` for 1-D profile properties) followed by
 * whitespace-delimited columns. Supports embedded headers or a separate header
 * file/stream.
 *
 * Registered configuration parameters:
 * - `"filename"` (`std::string`): Path to the 1-D data file.
 * - `"header_filename"` (`std::string`, optional): Path to a separate `#%`
 *   header file.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere.hpp"
 *
 * NCPA::atmos::NCPAPropReader1D reader;
 * reader.set_parameter( "filename", "profile_1d.ncpaprop" );
 * NCPA::atmos::Atmosphere atm = reader.read();
 * double t_5km = atm.eval_f( "T", 5.0 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/Atmosphere.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReaderBase.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/units.hpp"

#include <algorithm>
#include <fstream>
#include <istream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace NCPA {
    namespace atmos {

        /**
         * @brief `Configurable` reader for 1-D `ncpaprop` ASCII atmospheric
         *        profile files and streams.
         *
         * Registers the `"filename"` and optional `"header_filename"`
         * parameters and produces a 1-D `Atmosphere` whose axis label matches
         * the column-1 header key (typically `"Z"`).
         */
        class NCPAPropReader1D : public abstract_atmosphere_reader {
            public:
                /**
                 * @brief Default constructor registering `"filename"` and
                 *        `"header_filename"` configuration parameters.
                 */
                NCPAPropReader1D() {
                    this->add_parameter(
                        NCPA::config::Parameter( "filename", std::string {} )
                            .set_description(
                                "Path to 1-D ncpaprop atmosphere file" ) );
                    this->add_parameter(
                        NCPA::config::Parameter( "header_filename",
                                                 std::string {} )
                            .set_description( "Optional path to separate #% "
                                              "header definition file" ) );
                }

                /**
                 * @brief Constructs a 1-D reader pre-configured with file paths.
                 * @param filename Path to the 1-D `ncpaprop` data file.
                 * @param header_filename Optional path to a separate `#%`
                 *        header definition file.
                 */
                explicit NCPAPropReader1D( const std::string& filename,
                                           const std::string& header_filename
                                           = "" ) :
                    NCPAPropReader1D() {
                    this->set_parameter( "filename", filename );
                    if (!header_filename.empty()) {
                        this->set_parameter( "header_filename",
                                             header_filename );
                    }
                }

                /**
                 * @brief Creates a deep polymorphic copy of this reader.
                 * @return Owning pointer to the cloned `NCPAPropReader1D`.
                 */
                reader_ptr_t clone() const override {
                    return std::make_unique<NCPAPropReader1D>( *this );
                }

                using abstract_atmosphere_reader::read;

                /**
                 * @brief Reads a 1-D `Atmosphere` from the configured
                 *        `"filename"` (and optional `"header_filename"`).
                 * @return Populated 1-D `Atmosphere`.
                 * @throws std::invalid_argument If `"filename"` is empty or
                 *         file headers/columns are malformed.
                 * @throws std::runtime_error If files cannot be opened or
                 *         parsed.
                 */
                Atmosphere read() const override {
                    const std::string filename
                        = this->get_parameter<std::string>( "filename" );
                    const std::string header_filename
                        = this->get_parameter<std::string>( "header_filename" );
                    if (filename.empty()) {
                        throw std::invalid_argument(
                            "NCPAPropReader1D::read(): 'filename' parameter is "
                            "empty" );
                    }
                    std::ifstream fs( filename, std::ios_base::in );
                    if (!fs.is_open()) {
                        throw std::runtime_error(
                            "NCPAPropReader1D::read(): unable to open file '"
                            + filename + "'" );
                    }
                    if (!header_filename.empty()) {
                        std::ifstream hfs( header_filename, std::ios_base::in );
                        if (!hfs.is_open()) {
                            throw std::runtime_error(
                                "NCPAPropReader1D::read(): unable to open "
                                "header file '"
                                + header_filename + "'" );
                        }
                        return _read_from_streams( fs, &hfs );
                    }
                    return _read_from_streams( fs, nullptr );
                }

                /**
                 * @brief Reads a 1-D `Atmosphere` from an input stream with
                 *        embedded `#%` header lines.
                 * @param in Input stream containing header and data lines.
                 * @return Populated 1-D `Atmosphere`.
                 * @throws std::invalid_argument If header or column data is malformed.
                 * @throws std::runtime_error If stream state is invalid or empty.
                 */
                Atmosphere read( std::istream& in ) const override {
                    return _read_from_streams( in, nullptr );
                }

                /**
                 * @brief Reads a 1-D `Atmosphere` from separate data and header
                 *        input streams.
                 * @param data_in Input stream containing numeric profile rows.
                 * @param header_in Input stream containing `#%` header declarations.
                 * @return Populated 1-D `Atmosphere`.
                 * @throws std::invalid_argument If header or column data is malformed.
                 * @throws std::runtime_error If stream state is invalid or empty.
                 */
                Atmosphere read( std::istream& data_in,
                                 std::istream& header_in ) const override {
                    return _read_from_streams( data_in, &header_in );
                }

            protected:
                static std::vector<std::string> _read_header_lines(
                    std::istream& in ) {
                    if (!in.good() && !in.eof()) {
                        throw std::runtime_error(
                            "NCPAPropReader1D: header input stream not in good "
                            "state" );
                    }
                    std::vector<std::string> headerlines;
                    std::string line;
                    while (std::getline( in, line )) {
                        line = NCPA::strings::deblank( line );
                        if (line.size() > 1 && line[ 0 ] == '#'
                            && line[ 1 ] == '%') {
                            headerlines.push_back( line.substr( 2 ) );
                        }
                    }
                    return headerlines;
                }

                static Atmosphere _read_from_streams(
                    std::istream& in, std::istream *header_in ) {
                    std::vector<std::string> headerlines;
                    if (header_in != nullptr) {
                        headerlines = _read_header_lines( *header_in );
                    }
                    if (!in.good() && !in.eof()) {
                        throw std::runtime_error(
                            "NCPAPropReader1D: input stream not in good "
                            "state" );
                    }

                    std::vector<std::string> atmlines;
                    std::string line;
                    while (std::getline( in, line )) {
                        line = NCPA::strings::deblank( line );
                        if (line.empty()) {
                            continue;
                        }
                        if (line[ 0 ] == '#') {
                            if (header_in == nullptr && line.size() > 1
                                && line[ 1 ] == '%') {
                                headerlines.push_back( line.substr( 2 ) );
                            }
                        } else {
                            atmlines.push_back( std::move( line ) );
                        }
                    }

                    if (headerlines.empty()) {
                        throw std::runtime_error(
                            "NCPAPropReader1D: no #% descriptive header lines "
                            "found" );
                    }
                    if (atmlines.empty()) {
                        throw std::runtime_error(
                            "NCPAPropReader1D: no profile data rows found" );
                    }

                    std::vector<std::string> keys;
                    std::vector<size_t> column_numbers;
                    std::vector<double> scalar_values;
                    std::vector<units_ptr_t> units;

                    for (const auto& hdr : headerlines) {
                        auto fields = NCPA::strings::split(
                            NCPA::strings::deblank( hdr ), " ," );
                        if (fields.size() != 3 && fields.size() != 4) {
                            std::ostringstream oss;
                            oss << "NCPAPropReader1D: error parsing header "
                                   "line:\n"
                                << hdr
                                << "\nMust be: column, key, units[, value]";
                            throw std::invalid_argument( oss.str() );
                        }

                        int col_signed = -1;
                        try {
                            col_signed = std::stoi( fields[ 0 ] );
                        } catch (const std::exception&) {
                            throw std::invalid_argument(
                                "NCPAPropReader1D: header column index is not "
                                "an integer: '"
                                + hdr + "'" );
                        }
                        if (col_signed < 0) {
                            throw std::invalid_argument(
                                "NCPAPropReader1D: negative column index in '"
                                + hdr + "'" );
                        }

                        units_ptr_t tempunits
                            = NCPA::units::Units::from_string(
                                NCPA::strings::deblank( fields[ 2 ] ) );
                        if (tempunits == nullptr) {
                            throw std::invalid_argument(
                                "NCPAPropReader1D: unrecognized units '"
                                + fields[ 2 ] + "'" );
                        }

                        double tempval = 0.0;
                        if (fields.size() == 4) {
                            try {
                                tempval = std::stod(
                                    NCPA::strings::deblank( fields[ 3 ] ) );
                            } catch (const std::exception&) {
                                throw std::runtime_error(
                                    "NCPAPropReader1D: invalid scalar value in "
                                    "header line '"
                                    + hdr + "'" );
                            }
                        }

                        column_numbers.push_back(
                            static_cast<size_t>( col_signed ) );
                        keys.push_back(
                            NCPA::strings::deblank( fields[ 1 ] ) );
                        units.push_back( tempunits );
                        scalar_values.push_back( tempval );
                    }

                    // Ensure key uniqueness
                    std::vector<std::string> sorted_keys = keys;
                    std::sort( sorted_keys.begin(), sorted_keys.end() );
                    if (std::unique( sorted_keys.begin(), sorted_keys.end() )
                        != sorted_keys.end()) {
                        throw std::invalid_argument(
                            "NCPAPropReader1D: duplicate property key in "
                            "header" );
                    }

                    size_t ncols         = 0;
                    units_ptr_t depunits = nullptr;
                    std::string depkey   = "Z";
                    for (size_t i = 0; i < column_numbers.size(); ++i) {
                        ncols = std::max( ncols, column_numbers[ i ] );
                        if (column_numbers[ i ] == 1) {
                            depunits = units[ i ];
                            depkey   = keys[ i ];
                        }
                    }
                    if (ncols == 0 || depunits == nullptr) {
                        throw std::invalid_argument(
                            "NCPAPropReader1D: column 1 (independent vertical "
                            "axis) must be defined in header" );
                    }

                    const size_t nlines = atmlines.size();
                    std::vector<std::vector<double>> columns(
                        ncols, std::vector<double>( nlines ) );

                    for (size_t row = 0; row < nlines; ++row) {
                        auto fields = NCPA::strings::split(
                            NCPA::strings::deblank( atmlines[ row ] ),
                            " \t," );
                        if (fields.size() != ncols) {
                            std::ostringstream oss;
                            oss << "NCPAPropReader1D: error parsing data line "
                                << ( row + 1 ) << ": expected " << ncols
                                << " columns, found " << fields.size() << "\n"
                                << atmlines[ row ];
                            throw std::invalid_argument( oss.str() );
                        }
                        for (size_t c = 0; c < ncols; ++c) {
                            try {
                                columns[ c ][ row ] = std::stod( fields[ c ] );
                            } catch (const std::exception&) {
                                throw std::runtime_error(
                                    "NCPAPropReader1D: cannot parse '"
                                    + fields[ c ] + "' as double on line: "
                                    + atmlines[ row ] );
                            }
                        }
                    }

                    Atmosphere atm( std::vector<std::string> { depkey } );
                    axis_units_t z_axis( std::move( columns[ 0 ] ), depunits );
                    atm.set_axis( 0, z_axis );

                    for (size_t i = 0; i < keys.size(); ++i) {
                        if (column_numbers[ i ] == 0) {
                            atm.add_property(
                                keys[ i ], scalar_units_t( scalar_values[ i ],
                                                           units[ i ] ) );
                        } else if (column_numbers[ i ] > 1) {
                            axis_units_t col_vals(
                                std::move( columns[ column_numbers[ i ] - 1 ] ),
                                units[ i ] );
                            atm.add_property( keys[ i ], col_vals );
                        }
                    }
                    return atm;
                }
        };

    }  // namespace atmos
}  // namespace NCPA

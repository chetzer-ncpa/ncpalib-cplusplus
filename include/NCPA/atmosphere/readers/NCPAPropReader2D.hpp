/**
 * @file NCPA/atmosphere/readers/NCPAPropReader2D.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief `Configurable` reader for 2-D `ncpaprop` range-dependent atmosphere
 *        summary files.
 *
 * Parses a 2-D `ncpaprop` summary file whose non-comment lines have the form
 * `<range> <relative_1d_profile_path>`, reads each referenced 1-D profile
 * using `NCPAPropReader1D`, and assembles a 2-D `Atmosphere` with axes
 * `("R", <vertical_label>)`.
 *
 * Registered configuration parameters:
 * - `"filename"` (`std::string`): Path to the 2-D summary file.
 * - `"header_filename"` (`std::string`, optional): Shared `#%` header file
 *   for the referenced 1-D profiles.
 * - `"range_units"` (`std::string`, default `"km"`): Units for the range axis.
 * - `"mode"` (`reader_mode_t`, default `reader_mode_t::GRID`): Representation
 *   mode (`"grid"`, `"piecewise_stratified"`, or `"stratified"`).
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere.hpp"
 *
 * NCPA::atmos::NCPAPropReader2D reader;
 * reader.set_parameter( "filename", "test_atmosphere_2d.ncpaprop" )
 *       .set_parameter( "range_units", "km" )
 *       .set_parameter( "mode", NCPA::atmos::reader_mode_t::PIECEWISE_STRATIFIED );
 * NCPA::atmos::Atmosphere atm = reader.read();
 * double t = atm.eval_f( "T", 400.0, 10.0 );
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/atmosphere/Atmosphere.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/atmosphere/PiecewiseStratifiedProperty.hpp"
#include "NCPA/atmosphere/readers/AtmosphereReaderBase.hpp"
#include "NCPA/atmosphere/readers/NCPAPropReader1D.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/units.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace NCPA {
    namespace atmos {

        /**
         * @brief `Configurable` reader for 2-D range-dependent `ncpaprop`
         *        summary files.
         *
         * Registers `"filename"`, `"header_filename"`, `"range_units"`, and
         * `"mode"` (`GRID`, `PIECEWISE_STRATIFIED`, or `STRATIFIED`) and
         * assembles a 2-D `Atmosphere` with axes `("R", <vertical_label>)`.
         */
        class NCPAPropReader2D : public abstract_atmosphere_reader {
            public:
                /**
                 * @brief Default constructor registering `"filename"`,
                 *        `"header_filename"`, `"range_units"`, and `"mode"`.
                 */
                NCPAPropReader2D() {
                    this->add_parameter(
                        NCPA::config::Parameter( "filename", std::string {} )
                            .set_description(
                                "Path to 2-D ncpaprop summary file" ) );
                    this->add_parameter(
                        NCPA::config::Parameter( "header_filename",
                                                 std::string {} )
                            .set_description( "Optional path to shared #% "
                                              "header file for 1-D profiles" ) );
                    this->add_parameter(
                        NCPA::config::Parameter( "range_units",
                                                 std::string { "km" } )
                            .set_description(
                                "Units for range column in summary file" ) );
                    this->add_parameter(
                        NCPA::config::Parameter( "mode", reader_mode_t::GRID )
                            .set_description( "2-D representation mode (grid, "
                                              "piecewise_stratified, or "
                                              "stratified)" ) );
                }

                /**
                 * @brief Constructs a 2-D reader pre-configured with summary
                 *        file path and representation options.
                 * @param filename Path to the 2-D `ncpaprop` summary file.
                 * @param mode Representation mode (`GRID`, `PIECEWISE_STRATIFIED`,
                 *        or `STRATIFIED`).
                 * @param r_units Unit string for the range column (defaults to `"km"`).
                 * @param header_filename Optional shared `#%` header file path.
                 */
                explicit NCPAPropReader2D(
                    const std::string& filename,
                    reader_mode_t mode         = reader_mode_t::GRID,
                    const std::string& r_units = "km",
                    const std::string& header_filename = "" ) :
                    NCPAPropReader2D() {
                    this->set_parameter( "filename", filename );
                    this->set_parameter( "mode", mode );
                    this->set_parameter( "range_units", r_units );
                    if (!header_filename.empty()) {
                        this->set_parameter( "header_filename",
                                             header_filename );
                    }
                }

                /**
                 * @brief Creates a deep polymorphic copy of this reader.
                 * @return Owning pointer to the cloned `NCPAPropReader2D`.
                 */
                reader_ptr_t clone() const override {
                    return std::make_unique<NCPAPropReader2D>( *this );
                }

                using abstract_atmosphere_reader::read;

                /**
                 * @brief Reads a 2-D `Atmosphere` from the configured summary
                 *        file and its referenced 1-D profiles.
                 * @return Populated 2-D `Atmosphere` with axes `("R", <z_label>)`.
                 * @throws std::invalid_argument If `"filename"` is empty,
                 *         `"range_units"` is invalid, or summary lines are malformed.
                 * @throws std::runtime_error If the summary file or any
                 *         referenced profile cannot be opened or contains no profiles.
                 */
                Atmosphere read() const override {
                    const std::string filename
                        = this->get_parameter<std::string>( "filename" );
                    const std::string header_filename
                        = this->get_parameter<std::string>( "header_filename" );
                    const std::string range_units_str
                        = this->get_parameter<std::string>( "range_units" );
                    const reader_mode_t mode
                        = this->get_parameter<reader_mode_t>( "mode" );

                    if (filename.empty()) {
                        throw std::invalid_argument(
                            "NCPAPropReader2D::read(): 'filename' parameter is "
                            "empty" );
                    }
                    units_ptr_t r_units
                        = NCPA::units::Units::from_string( range_units_str );
                    if (r_units == nullptr) {
                        throw std::invalid_argument(
                            "NCPAPropReader2D::read(): unrecognized "
                            "range_units '"
                            + range_units_str + "'" );
                    }

                    std::ifstream summary( filename, std::ios_base::in );
                    if (!summary.is_open()) {
                        throw std::runtime_error(
                            "NCPAPropReader2D::read(): unable to open summary "
                            "file '"
                            + filename + "'" );
                    }

                    const std::filesystem::path basedir
                        = std::filesystem::path( filename ).parent_path();

                    std::vector<double> range_vals;
                    std::vector<std::string> profile_files;
                    std::string line;
                    while (std::getline( summary, line )) {
                        line = NCPA::strings::deblank( line );
                        if (line.empty() || line[ 0 ] == '#') {
                            continue;
                        }
                        auto tokens = NCPA::strings::split( line );
                        if (tokens.size() != 2) {
                            std::ostringstream oss;
                            oss << "NCPAPropReader2D::read(): malformed "
                                   "summary line:\n'"
                                << line
                                << "'\nExpected: <range> <filename>";
                            throw std::invalid_argument( oss.str() );
                        }
                        try {
                            range_vals.push_back( std::stod( tokens[ 0 ] ) );
                        } catch (const std::exception&) {
                            throw std::invalid_argument(
                                "NCPAPropReader2D::read(): invalid range '"
                                + tokens[ 0 ] + "'" );
                        }
                        std::filesystem::path p( tokens[ 1 ] );
                        if (p.is_relative() && !basedir.empty()) {
                            p = basedir / p;
                        }
                        profile_files.push_back( p.string() );
                    }

                    if (profile_files.empty()) {
                        throw std::runtime_error(
                            "NCPAPropReader2D::read(): summary file contains "
                            "no profiles" );
                    }

                    NCPAPropReader1D r1d;
                    if (!header_filename.empty()) {
                        r1d.set_parameter( "header_filename", header_filename );
                    }

                    std::vector<Atmosphere> profiles;
                    profiles.reserve( profile_files.size() );
                    for (const auto& pf : profile_files) {
                        profiles.push_back( r1d.read( pf ) );
                    }

                    return _assemble_2d( range_vals, r_units, profiles, mode );
                }

            protected:
                static Atmosphere _assemble_2d(
                    const std::vector<double>& range_vals, units_ptr_t r_units,
                    std::vector<Atmosphere>& profiles, reader_mode_t mode ) {
                    const std::string z_label
                        = profiles[ 0 ].axis_label( 0 ).empty()
                            ? std::string( "Z" )
                            : profiles[ 0 ].axis_label( 0 );
                    axis_units_t r_axis( range_vals, r_units );
                    axis_units_t z_axis = profiles[ 0 ].get_axis_vector( 0 );

                    Atmosphere atm2d(
                        std::vector<std::string> { "R", z_label } );
                    atm2d.set_axis( 0, r_axis );
                    atm2d.set_axis( 1, z_axis );

                    const bool is_strat
                        = ( mode == reader_mode_t::STRATIFIED
                            || profiles.size() == 1 );

                    const auto scalar_keys = profiles[ 0 ].get_scalar_keys();
                    const auto vector_keys = profiles[ 0 ].get_vector_keys();

                    if (is_strat) {
                        // Stratified 2-D: scalars are 0-D, vertical profiles
                        // are 1-D mapped to axis 1 ("Z")
                        for (const auto& k : scalar_keys) {
                            atm2d.add_property( k, profiles[ 0 ].property( k ),
                                                std::vector<size_t> {} );
                        }
                        for (const auto& k : vector_keys) {
                            atm2d.add_property( k, profiles[ 0 ].property( k ),
                                                std::vector<size_t> { 1 } );
                        }
                        return atm2d;
                    }

                    // Handle scalar keys across range: 0-D if constant across
                    // all profiles, otherwise 1-D along axis 0 ("R")
                    const size_t nr = profiles.size();
                    for (const auto& k : scalar_keys) {
                        units_ptr_t u0 = profiles[ 0 ].get_units( k );
                        std::vector<double> vals( nr );
                        bool all_equal = true;
                        for (size_t i = 0; i < nr; ++i) {
                            if (u0 != nullptr) {
                                profiles[ i ].convert_units( k, *u0 );
                            }
                            vals[ i ] = profiles[ i ].eval_f( k );
                            if (i > 0
                                && std::abs( vals[ i ] - vals[ 0 ] ) > 1e-12) {
                                all_equal = false;
                            }
                        }
                        if (all_equal) {
                            atm2d.add_property( k,
                                                scalar_units_t( vals[ 0 ], u0 ) );
                        } else {
                            auto itype
                                = ( mode == reader_mode_t::PIECEWISE_STRATIFIED )
                                    ? NCPA::interpolation::interpolator_type_t::
                                          NEAREST_NEIGHBOR
                                    : default_interpolator_type( 1 );
                            axis_units_t sv( vals, u0 );
                            atm2d.add_property(
                                k, AtmosphericProperty( r_axis, sv, itype ),
                                std::vector<size_t> { 0 } );
                        }
                    }

                    if (mode == reader_mode_t::PIECEWISE_STRATIFIED) {
                        for (const auto& k : vector_keys) {
                            std::vector<AtmosphericProperty> props_1d;
                            props_1d.reserve( nr );
                            for (size_t i = 0; i < nr; ++i) {
                                props_1d.push_back( profiles[ i ].property( k ) );
                            }
                            auto engine
                                = std::make_unique<PiecewiseStratifiedProperty>(
                                    r_axis, std::move( props_1d ) );
                            atm2d.add_property( k, std::move( engine ),
                                                std::vector<size_t> { 0, 1 } );
                        }
                        return atm2d;
                    }

                    // GRID mode: evaluate all 1-D profiles onto common z_axis
                    const auto& z_vec = z_axis.get();
                    const size_t nz   = z_vec.size();
                    units_ptr_t zu    = z_axis.get_units();
                    for (size_t i = 1; i < nr; ++i) {
                        if (zu != nullptr) {
                            profiles[ i ].convert_axis_units( 0, *zu );
                        }
                    }

                    for (const auto& k : vector_keys) {
                        units_ptr_t val_u = profiles[ 0 ].get_units( k );
                        NCPA::arrays::SmartArray<2, double> grid_vals( nr, nz );
                        for (size_t i = 0; i < nr; ++i) {
                            if (val_u != nullptr) {
                                profiles[ i ].convert_units( k, *val_u );
                            }
                            for (size_t j = 0; j < nz; ++j) {
                                grid_vals.at( i, j )
                                    = profiles[ i ].eval_f( k, z_vec[ j ] );
                            }
                        }
                        grid_units_t<2> g( std::move( grid_vals ), val_u );
                        atm2d.add_property( k, std::move( g ) );
                    }
                    return atm2d;
                }
        };

    }  // namespace atmos
}  // namespace NCPA

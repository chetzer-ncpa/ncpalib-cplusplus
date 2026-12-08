/**
 * @file NCPA/files.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief File I/O helper utilities for counting lines and writing columnar
 *        data.
 *
 * Provides convenience functions in @ref NCPA::files for counting rows in
 * arbitrary text files (@ref NCPA::files::count_rows_arbcol) and writing
 * two-column datasets to output streams (@ref NCPA::files::print_2_columns).
 * Legacy path-manipulation helpers remain present as deprecated wrappers over
 * @c std::filesystem.
 *
 * @code{.cpp}
 * #include "NCPA/files.hpp"
 * #include <fstream>
 * #include <iostream>
 *
 * double x[] = { 0.0, 1.0, 2.0 };
 * double y[] = { 10.0, 20.0, 30.0 };
 * std::ofstream out( "profile.dat" );
 * NCPA::files::print_2_columns( out, 3, x, y, "\t" );
 * out.close();
 *
 * size_t rows = NCPA::files::count_rows_arbcol( "profile.dat" );
 * std::cout << "Rows written: " << rows << '\n';
 * @endcode
 */
#pragma once

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

namespace NCPA {
    /**
     * @namespace NCPA::files
     * @brief File reading and formatted columnar output utilities.
     */
    namespace files {

        [[deprecated( "Use std::filesystem::path::preferred_separator" )]]
        constexpr char filesep() {
#ifdef _WIN32
            return '\\';
#else
            return '/';
#endif
        }

        [[deprecated( "Use std::filesystem::path::operator/" )]]
        inline std::string fullfile(
            const std::vector<std::string>& pathparts ) {
            if (pathparts.empty()) {
                return ".";
            }
            if (pathparts.size() == 1) {
                std::filesystem::path p( pathparts[ 0 ] );
                if (p.is_absolute()) {
                    return p.string();
                }
                return ( std::filesystem::path( "." ) / p ).string();
            }
            std::filesystem::path result( pathparts.front() );
            for (auto it = pathparts.cbegin() + 1; it != pathparts.cend();
                 ++it) {
                result /= *it;
            }
            return result.string();
        }

        [[deprecated( "Use std::filesystem::path::operator/" )]]
        inline std::string fullfile( const std::vector<std::string>& path,
                                     std::string_view filename ) {
            if (path.empty()) {
                std::filesystem::path p( filename );
                if (p.is_absolute()) {
                    return p.string();
                }
                return ( std::filesystem::path( "." ) / p ).string();
            }
            std::filesystem::path result( path.front() );
            for (auto it = path.cbegin() + 1; it != path.cend(); ++it) {
                result /= *it;
            }
            result /= filename;
            return result.string();
        }

        [[deprecated( "Use std::filesystem::path::operator/" )]]
        inline std::string fullfile( std::string_view path,
                                     std::string_view filename ) {
            if (path.empty()) {
                std::filesystem::path p( filename );
                if (p.is_absolute()) {
                    return p.string();
                }
                return ( std::filesystem::path( "." ) / p ).string();
            }
            std::filesystem::path result( path );
            result /= filename;
            return result.string();
        }

        [[deprecated(
            "Use std::filesystem::path::parent_path() and filename()" )]]
        inline void splitpath( std::string_view fullpath, std::string& basedir,
                               std::string& filename ) {
            std::filesystem::path p( fullpath );
            std::filesystem::path parent = p.parent_path();
            basedir  = parent.empty() ? std::string( "." ) : parent.string();
            filename = p.filename().string();
        }

        [[deprecated( "Use std::filesystem::path::parent_path()" )]]
        inline std::string pathname( std::string_view fullpath ) {
            std::filesystem::path parent
                = std::filesystem::path( fullpath ).parent_path();
            return parent.empty() ? std::string( "." ) : parent.string();
        }

        [[deprecated( "Use std::filesystem::path::filename()" )]]
        inline std::string filename( std::string_view fullpath ) {
            return std::filesystem::path( fullpath ).filename().string();
        }

        /**
         * @brief Counts the number of lines (rows) in a text file.
         *
         * Counts newline-terminated lines as well as a final trailing line
         * without a terminating newline character.
         *
         * @param filename Path to the file whose rows are to be counted.
         * @return The total number of rows in the file.
         * @throws std::invalid_argument If the file cannot be opened.
         */
        inline size_t count_rows_arbcol( std::string_view filename ) {
            std::ifstream f { std::filesystem::path { filename } };
            if (!f.is_open()) {
                throw std::invalid_argument( "file " + std::string( filename )
                                             + " could not be opened." );
            }
            size_t count           = 0;
            char c                 = 0;
            bool has_chars_on_line = false;
            while (f.get( c )) {
                if (c == '\n') {
                    ++count;
                    has_chars_on_line = false;
                } else {
                    has_chars_on_line = true;
                }
            }
            if (has_chars_on_line) {
                ++count;
            }
            return count;
        }

        /**
        Determines if a given filename represents a readable file by
        checking whether it exists as a regular file.
        @brief Determines if a given filename represents an existing file.
        @param filename The name of the file to check.
        @returns true if the file exists, false otherwise.
        */
        [[deprecated(
            "Use std::filesystem::exists() or is_regular_file()" )]]
        inline bool fexists( const char *filename ) {
            if (filename == nullptr) {
                return false;
            }
            std::error_code ec;
            return std::filesystem::is_regular_file( filename, ec );
        }

        [[deprecated(
            "Use std::filesystem::exists() or is_regular_file()" )]]
        inline bool fexists( std::string_view filename ) {
            std::error_code ec;
            return std::filesystem::is_regular_file(
                std::filesystem::path( filename ), ec );
        }

        /**
         * @brief Writes two parallel arrays as delimited columns to an output
         *        stream.
         *
         * Outputs @p nz lines of the form @c col1[i] + del + col2[i] + '\n'.
         *
         * @tparam T Element type of the first column (must support stream
         *         insertion).
         * @tparam U Element type of the second column (must support stream
         *         insertion).
         * @param out Output stream to write to.
         * @param nz Number of elements to write from each array.
         * @param col1 Pointer to the first column array of at least @p nz
         *        elements.
         * @param col2 Pointer to the second column array of at least @p nz
         *        elements.
         * @param del Delimiter placed between column values (defaults to a
         *        single space @c " ").
         */
        template<typename T, typename U>
        void print_2_columns( std::ostream& out, size_t nz, const T *col1,
                              const U *col2, std::string_view del = " " ) {
            for (size_t i = 0; i < nz; i++) {
                out << col1[ i ] << del << col2[ i ] << '\n';
            }
        }

    }  // namespace files
}  // namespace NCPA

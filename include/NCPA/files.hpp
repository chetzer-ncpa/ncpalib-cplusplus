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
        @brief Counts the rows in a file.
        @param filename The filename to count the rows from.
        @returns The number of rows in the file.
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
        @brief Prints two arbitrary columns to a stream with specified
        delimiter.
        @param out The stream to output to.
        @param nz The number of values in each array.
        @param col1 The first column.
        @param col2 The second column.
        @param del The delimiter.  Defaults to a single space.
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

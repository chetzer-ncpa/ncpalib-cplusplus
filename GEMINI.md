# Project Rules

## General

- If I ask you to do something that is significantly nonstandard or against best practices, tell me and ask for confirmation before proceeding.

## After Every Code Change

1. **Doxygen Documentation**
   - Update or add Doxygen tags on all new or modified non-deprecated public classes, structs, enums, type aliases, free functions, and public members.
   - File header metadata (do **not** put per-file `@version` tags — the library is versioned as a single unit in `CMakeLists.txt` and `doc/Doxyfile`):
     - `@file NCPA/<relative-path-under-include/NCPA/>`
     - `@author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi`
     - `@date` set to the current date (e.g., `December 15, 2026`)
     - `@brief` concise summary of the file's contents
   - For newly introduced APIs in future releases, prefer `@since X.Y.Z` on the new class/function rather than per-file version tags.
   - Include a `@code{.cpp}` usage example in new file headers and keep existing examples accurate.
   - Ignore anything inside `*::details` / `*::detail` namespaces and anything marked `[[deprecated]]`.

2. **Library-Level Versioning & Top-Level Changelog (`CHANGELOG.md`)**
   - Version `ncpalib` as a single library using **Semantic Versioning (`MAJOR.MINOR.PATCH`)** in `CMakeLists.txt` (`project(ncpalib VERSION ...)`) and `doc/Doxyfile` (`PROJECT_NUMBER`).
   - Record notable changes under the current release (or `[Unreleased]`) section in the top-level `CHANGELOG.md` rather than per-directory `changelog.txt` files.

3. **Unit Tests**
   - Add or update GoogleTest cases in `test/NCPA/test_<module>.cpp` covering new or changed behavior.
   - Verify the relevant test suite builds and passes under C++17:
     ```bash
     make -C test/NCPA STANDARD=c++17 CXX=g++ SOURCES=test_<module>.cpp clean test
     ```

4. **C++17 & Cleanliness**
   - Target C++17 (`-std=c++17`) and preserve const-correctness.
   - Keep modified headers warning-free under `-Wall -Wextra` and verify zero Doxygen warnings on modified headers (with `EXCLUDE_SYMBOLS = *::details *::details::* *::detail *::detail::*`).

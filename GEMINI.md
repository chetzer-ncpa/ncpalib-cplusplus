# Project Rules

## After Every Code Change

1. **Doxygen Documentation & Semantic Versioning**
   - Update or add Doxygen tags on all new or modified non-deprecated public classes, structs, enums, type aliases, free functions, and public members, matching `doc/doxygen.skeleton.txt`.
   - File header metadata:
     - `@file NCPA/<relative-path-under-include/NCPA/>`
     - `@author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi`
     - `@date` set to the current date (e.g., `December 8, 2026`)
     - `@version` incremented using **Semantic Versioning (`MAJOR.MINOR.PATCH`)** based on the change made:
       - **MAJOR** (`X.0.0`): backwards-incompatible API changes
       - **MINOR** (`x.Y.0`): backwards-compatible new functionality
       - **PATCH** (`x.y.Z`): backwards-compatible bug fixes, doc-only updates, or internal refactors
       - If no `@version` tag was previously present, initialize it to `1.0.0`.
   - **Parent namespace headers:** Apply the same Semantic Versioning increment (and update `@date`) to the header(s) where the file's parent namespace(s) are defined (for example, when bumping a header in `include/NCPA/configuration/`, also apply the corresponding bump to `include/NCPA/configuration.hpp`).
   - Include a `@code{.cpp}` usage example in new file headers and keep existing examples accurate.
   - Ignore anything inside `*::details` namespaces and anything marked `[[deprecated]]`.

2. **Per-Directory Changelog (`changelog.txt`)**
   - In the subdirectory containing each modified file (and any parent namespace header whose version was incremented), create `changelog.txt` if it does not already exist and add an entry containing:
     - the date,
     - the new version, and
     - a short summary of the change (naming the affected file).
   - Example entry format:
     ```text
     2026-12-08  v1.1.0  HelpFormatter.hpp: Add HelpSection::add_command() and shell-safe command wrapping.
     ```

3. **Unit Tests**
   - Add or update GoogleTest cases in `test/NCPA/test_<module>.cpp` covering new or changed behavior.
   - Verify the relevant test suite builds and passes under C++17:
     ```bash
     make -C test/NCPA STANDARD=c++17 CXX=g++ SOURCES=test_<module>.cpp clean test
     ```

4. **C++17 & Cleanliness**
   - Target C++17 (`-std=c++17`) and preserve const-correctness.
   - Keep modified headers warning-free under `-Wall -Wextra` and verify zero Doxygen warnings on modified headers (with `EXCLUDE_SYMBOLS = *::details *::details::*`).

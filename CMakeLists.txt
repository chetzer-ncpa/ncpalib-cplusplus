cmake_minimum_required(VERSION 3.16)

project(ncpalib
    VERSION 1.0.0
    DESCRIPTION "National Center for Physical Acoustics C++ Library"
    LANGUAGES CXX
)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    set(NCPALIB_IS_TOP_LEVEL ON)
else()
    set(NCPALIB_IS_TOP_LEVEL OFF)
endif()

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# ------------------------------------------------------------------------------
# Options
# ------------------------------------------------------------------------------
option(NCPALIB_BUILD_DOCS "Enable Doxygen documentation target (docs / ncpalib_docs)" ON)
option(NCPALIB_DOCS_BUILD_PDF "Build PDF reference manual via pdflatex in the docs target" ON)
option(NCPALIB_INSTALL "Generate install rules for ncpalib" ${NCPALIB_IS_TOP_LEVEL})

option(NCPALIB_USE_GSL "Allow GSL interpolation backend if headers are found" ON)
option(NCPALIB_USE_GSL_STEFFEN "Allow GSL Steffen interpolation if GSL >= 2.0 is found" ON)
option(NCPALIB_USE_LANL "Allow LANL interpolation backend if headers are found" ON)
option(NCPALIB_USE_NETCDF "Allow NetCDF support if headers are found" ON)
option(NCPALIB_USE_FFTW3 "Allow FFTW3 FFT backend if headers are found" ON)
option(NCPALIB_USE_POCKETFFT "Allow PocketFFT header-only FFT backend if headers are found" ON)

# ------------------------------------------------------------------------------
# Header-only INTERFACE library target
# ------------------------------------------------------------------------------
add_library(ncpalib INTERFACE)
add_library(NCPA::ncpalib ALIAS ncpalib)

target_compile_features(ncpalib INTERFACE cxx_std_17)

target_include_directories(ncpalib
    INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

if(NOT NCPALIB_USE_GSL)
    target_compile_definitions(ncpalib INTERFACE NCPA_USE_GSL=0)
else()
    find_package(GSL QUIET)
    if(GSL_FOUND)
        target_link_libraries(ncpalib INTERFACE GSL::gsl GSL::gslcblas)
    endif()
endif()
if(NOT NCPALIB_USE_GSL_STEFFEN)
    target_compile_definitions(ncpalib INTERFACE NCPA_USE_GSL_STEFFEN=0)
endif()
if(NOT NCPALIB_USE_LANL)
    target_compile_definitions(ncpalib INTERFACE NCPA_USE_LANL=0)
endif()
if(NOT NCPALIB_USE_NETCDF)
    target_compile_definitions(ncpalib INTERFACE NCPA_USE_NETCDF=0)
endif()
if(NOT NCPALIB_USE_FFTW3)
    target_compile_definitions(ncpalib INTERFACE NCPA_USE_FFTW3=0)
else()
    find_library(NCPALIB_FFTW3_LIBRARY NAMES fftw3)
    if(NCPALIB_FFTW3_LIBRARY)
        target_link_libraries(ncpalib INTERFACE ${NCPALIB_FFTW3_LIBRARY})
    endif()
endif()
if(NOT NCPALIB_USE_POCKETFFT)
    target_compile_definitions(ncpalib INTERFACE NCPA_USE_POCKETFFT=0)
endif()

# ------------------------------------------------------------------------------
# Doxygen documentation target
# ------------------------------------------------------------------------------
if(NCPALIB_BUILD_DOCS)
    find_package(Doxygen QUIET)
    if(DOXYGEN_FOUND)
        set(_ncpalib_doxyfile "${CMAKE_CURRENT_SOURCE_DIR}/doc/Doxyfile")
        set(_ncpalib_pdf_dir "${CMAKE_CURRENT_SOURCE_DIR}/doc/pdf")

        set(_ncpalib_docs_cmds
            COMMAND ${DOXYGEN_EXECUTABLE} "${_ncpalib_doxyfile}"
        )

        if(NCPALIB_DOCS_BUILD_PDF)
            find_program(NCPALIB_PDFLATEX_EXECUTABLE pdflatex)
            find_program(NCPALIB_MAKE_EXECUTABLE make)
            if(NCPALIB_PDFLATEX_EXECUTABLE AND NCPALIB_MAKE_EXECUTABLE)
                list(APPEND _ncpalib_docs_cmds
                    COMMAND ${NCPALIB_MAKE_EXECUTABLE} -C "${_ncpalib_pdf_dir}"
                )
            else()
                message(STATUS "ncpalib: pdflatex or make not found; docs target will generate HTML and LaTeX sources only.")
            endif()
        endif()

        add_custom_target(ncpalib_docs
            ${_ncpalib_docs_cmds}
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
            COMMENT "Generating NCPAlib C++ Doxygen documentation (doc/html and doc/pdf)"
            VERBATIM
        )

        # Provide a convenient top-level `docs` target unless the parent
        # project already defines one (in which case the parent can attach
        # `add_dependencies(docs ncpalib_docs)`).
        if(NOT TARGET docs)
            add_custom_target(docs DEPENDS ncpalib_docs)
        endif()
    else()
        message(STATUS "ncpalib: Doxygen not found; skipping docs target.")
    endif()
endif()

# ------------------------------------------------------------------------------
# Install & find_package() export
# ------------------------------------------------------------------------------
if(NCPALIB_INSTALL)
    install(TARGETS ncpalib
        EXPORT ncpalibTargets
    )

    install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/"
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
        FILES_MATCHING
            PATTERN "*.hpp"
            PATTERN "*.h"
        PATTERN "configuration.orig" EXCLUDE
    )

    install(EXPORT ncpalibTargets
        FILE ncpalibTargets.cmake
        NAMESPACE NCPA::
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/ncpalib"
    )

    configure_package_config_file(
        "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ncpalibConfig.cmake.in"
        "${CMAKE_CURRENT_BINARY_DIR}/ncpalibConfig.cmake"
        INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/ncpalib"
    )

    write_basic_package_version_file(
        "${CMAKE_CURRENT_BINARY_DIR}/ncpalibConfigVersion.cmake"
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY SameMajorVersion
        ARCH_INDEPENDENT
    )

    install(FILES
        "${CMAKE_CURRENT_BINARY_DIR}/ncpalibConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/ncpalibConfigVersion.cmake"
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/ncpalib"
    )
endif()

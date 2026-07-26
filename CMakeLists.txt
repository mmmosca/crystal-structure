#[[
Copyright (C) 2026 Marco M. Mosca

This file is part of crystal-structure.

crystal-structure is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

crystal-structure is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with crystal-structure. If not, see <https://www.gnu.org/licenses/>.
*]]
cmake_minimum_required (VERSION 3.16)

project (
    crystal_structure
    VERSION 0.2.0
    DESCRIPTION  "Crystal structure manager"
    LANGUAGES CXX
)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)

if(BUILD_TESTING)
    set(_BUILD_TESTING_SAVE "${BUILD_TESTING}")
    set(_BUILD_TESTING_WAS_DEFINED TRUE)
endif()

set(BUILD_TESTING OFF CACHE BOOL "" FORCE)

set(LIBXML2_ROOT "${CMAKE_INSTALL_PREFIX}/deps/libxml2-2.7.8.win32" CACHE BOOL "" FORCE)
set(LIBXML2_LIBRARY "${LIBXML2_ROOT}/lib/libxml2.lib" CACHE BOOL "" FORCE)
set(LIBXML2_INCLUDE_DIR "${LIBXML2_ROOT}/include" CACHE BOOL "" FORCE)
set(LIBXML2_URL "https://storage.googleapis.com/google-code-archive-downloads/v2/code.google.com/npackd/org.xmlsoft.LibXML-2.7.8.zip")
set(LIBXML2_ARCHIVE "${CMAKE_BINARY_DIR}/_deps/archives/libxml2.zip")
file(DOWNLOAD
    "${LIBXML2_URL}"
    "${LIBXML2_ARCHIVE}"
    SHOW_PROGRESS
)
file(ARCHIVE_EXTRACT
    INPUT "${LIBXML2_ARCHIVE}"
    DESTINATION "${CMAKE_INSTALL_PREFIX}/deps"
)
set(LibXml2_FOUND TRUE CACHE BOOL "" FORCE)

set(ZLIB_INSTALL_PREFIX "${CMAKE_INSTALL_PREFIX}/deps/zlib")
FetchContent_Declare(
    zlib
    URL https://github.com/madler/zlib/archive/refs/tags/v1.3.2.tar.gz
)
FetchContent_GetProperties(zlib)
if(NOT zlib_POPULATED)
    FetchContent_Populate(zlib)
endif()
execute_process(
    COMMAND
        ${CMAKE_COMMAND}
        -S ${zlib_SOURCE_DIR}
        -B ${zlib_BINARY_DIR}
        -DCMAKE_INSTALL_PREFIX=${ZLIB_INSTALL_PREFIX}
    RESULT_VARIABLE configure_result
)
message(STATUS "Configure result = ${configure_result}")
execute_process(
    COMMAND
        ${CMAKE_COMMAND}
        --build ${zlib_BINARY_DIR}
        --config ${BUILD_CONFIG}
        --target install
    RESULT_VARIABLE build_result
)

FetchContent_Declare(
    Eigen3
    URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
)
FetchContent_MakeAvailable(Eigen3)

set(BUILD_SHARED_LIBS OFF)
FetchContent_Declare(
    periodic_point_cloud
    URL https://github.com/mmmosca/periodic-point-cloud/archive/refs/tags/0.1.1.tar.gz
)
FetchContent_MakeAvailable(periodic_point_cloud)

FetchContent_Declare(
    crystal_lattice
    URL https://github.com/mmmosca/crystal-lattice/archive/refs/tags/0.1.0.tar.gz
)
FetchContent_MakeAvailable(crystal_lattice)

list(PREPEND CMAKE_PREFIX_PATH
    "${ZLIB_INSTALL_PREFIX}"
)

FetchContent_Declare(
    gemmi
    URL https://github.com/project-gemmi/gemmi/archive/refs/tags/v0.7.5.tar.gz
)
FetchContent_Populate(gemmi)

set(BOOST_ROOT "${CMAKE_INSTALL_PREFIX}/deps/boost" CACHE BOOL "" FORCE)
set(BOOST_ENABLE_CMAKE ON)
FetchContent_Declare(
    Boost
    URL https://github.com/boostorg/boost/releases/download/boost-1.81.0/boost-1.81.0.tar.gz
)
FetchContent_GetProperties(Boost)
if(NOT Boost_POPULATED)
    FetchContent_Populate(Boost)
endif()
message(STATUS "boost_SOURCE_DIR = ${boost_SOURCE_DIR}")
message(STATUS "boost_BINARY_DIR = ${boost_BINARY_DIR}")
execute_process(
    COMMAND
        ${CMAKE_COMMAND}
        -S ${boost_SOURCE_DIR}
        -B ${boost_BINARY_DIR}
        -DCMAKE_INSTALL_PREFIX=${BOOST_ROOT}
    RESULT_VARIABLE configure_result
)
message(STATUS "Configure result = ${configure_result}")
execute_process(
    COMMAND
        ${CMAKE_COMMAND}
        --build ${boost_BINARY_DIR}
        --config ${BUILD_CONFIG}
        --target install
    RESULT_VARIABLE build_result
)
message(STATUS "Build result = ${build_result}")
list(PREPEND CMAKE_PREFIX_PATH
    "${BOOST_ROOT}"
)
find_package(Boost 1.81.0 REQUIRED)

if(_BUILD_TESTING_WAS_DEFINED)
    set(BUILD_TESTING "${_BUILD_TESTING_SAVE}" CACHE BOOL "" FORCE)
else()
    unset(BUILD_TESTING CACHE)
endif()

add_library(crystal_structure
    src/geom.cpp
    src/reduction.cpp
    src/chem.cpp
    src/structure.cpp
    src/logging.cpp
)
target_include_directories(crystal_structure
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    PRIVATE
        ${gemmi_SOURCE_DIR}/include
        ${Boost_INCLUDE_DIRS}
)

target_link_libraries(crystal_structure
    PRIVATE
        Eigen3::Eigen
        periodic_point_cloud
        crystal_lattice
)

if (BUILD_TESTING)
    enable_testing()
    include(GoogleTest)
    add_subdirectory ("tests")
endif()

install(
    TARGETS crystal_structure
    EXPORT crystal_structureTargets
)

install(
    DIRECTORY include/
    DESTINATION include
)

install(
    EXPORT crystal_structureTargets
    FILE crystal_structureTargets.cmake
    NAMESPACE crystal_structure::
    DESTINATION lib/cmake/crystal_structure
)

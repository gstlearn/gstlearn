# For recent UseSWIG
cmake_minimum_required(VERSION 3.26)

# Define project here
project(gstlearn
        VERSION      1.12.0 # Make it consistent with CHANGES
        DESCRIPTION  "Geostatistics & Machine Learning toolbox"
        HOMEPAGE_URL "https://gstlearn.org"
        LANGUAGES    C CXX) # Enable C language for third party libraries

# Use one of the following lines if you want to deliver a pre-release
set (GSTLEARN_SUBVERSION a)  # Alpha (new feature not yet stable)
#set (GSTLEARN_SUBVERSION b)  # Beta (new feature finished to be tested)
#set (GSTLEARN_SUBVERSION rc) # Release Candidate (only small bugs to be fixed before the release)
set (GSTLEARN_SUBVERSION_NUMBER 1) # a1, b1 or rc1. Unused if GSTLEARN_SUBVERSION is not defined.

# Version suffix, for pre-releases only.
if (GSTLEARN_SUBVERSION)
  set (PROJECT_VERSION_SUFFIX ${GSTLEARN_SUBVERSION}${GSTLEARN_SUBVERSION_NUMBER})
  if (GSTLEARN_SUBVERSION STREQUAL "rc")
    set (GSTLEARN_SUBVERSION r) # to allow #if GSTLEARN_SUBVERSION == 'r' ( == "rc" isn't valid)
  endif()
endif()

# Build the full version
set (PROJECT_FULL_VERSION "${PROJECT_VERSION}${PROJECT_VERSION_SUFFIX}")

####################################################
## CONFIGURATION

# By default, activate HDF5 support
option(USE_HDF5 "Using HDF5 support" ON)

# Extract Git commit timestamp, hash
find_package(Git)
execute_process(
  COMMAND ${GIT_EXECUTABLE} show -s --format=%ci
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  OUTPUT_VARIABLE ${PROJECT_NAME}_DATE
  OUTPUT_STRIP_TRAILING_WHITESPACE
)
execute_process(
  COMMAND ${GIT_EXECUTABLE} rev-parse HEAD
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  OUTPUT_VARIABLE ${PROJECT_NAME}_COMMIT
  OUTPUT_STRIP_TRAILING_WHITESPACE
)
# For bib file generation
execute_process(
  COMMAND ${GIT_EXECUTABLE} show -s --format=%cd --date=format:%Y
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  OUTPUT_VARIABLE ${PROJECT_NAME}_YEAR
  OUTPUT_STRIP_TRAILING_WHITESPACE
)
execute_process(
  COMMAND ${GIT_EXECUTABLE} show -s --format=%cd --date=format:%B
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  OUTPUT_VARIABLE ${PROJECT_NAME}_MONTH
  OUTPUT_STRIP_TRAILING_WHITESPACE
)

# Convert project name to uppercase
string(TOUPPER ${PROJECT_NAME} PROJECT_NAME_UP)

# Define a numerical version number (usable in e.g. #if ( VERSION >= ...))
# This doesn't handle pre-release numbers (PROJECT_VERSION_SUFFIX) but this
# should only be used to keep code compatible with several releases.
MATH( EXPR gstlearn_VERSION_NUMBER "${gstlearn_VERSION_MAJOR} * 10000 + ${gstlearn_VERSION_MINOR} * 100 + ${gstlearn_VERSION_PATCH}" )

# Fix version.h automatically
configure_file(version.h.in version.h)

# Detect presence of multi configuration generators
get_property(IS_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)

# Activate verbose mode
#set(CMAKE_VERBOSE_MAKEFILE ON)
# Debug find package instruction
#set(CMAKE_FIND_DEBUG_MODE TRUE)

# Options
option(BUILD_CPP     "Build C++ library"                        ON)
mark_as_advanced(BUILD_CPP)
# By default, deactivate R and python packages
option(BUILD_PYTHON  "Build Python package"                     OFF)
option(BUILD_R       "Build R package"                          OFF)
option(BUILD_TESTING "Build tests"                              OFF)
option(BUILD_DOC     "Build Doxygen and packages documentation" OFF)
if (MINGW)
  set(BUILD_PYTHON OFF)
endif()
if (MSVC)
  set(BUILD_R OFF)
endif()
if (CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  # Clang compiler detected (define the shortcut variable)
  set(CLANG ON)
endif()
if (CMAKE_COMPILER_IS_GNUCC
    AND CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL 15.0)
  # GCC 15.x or upper detected
  set(GCC15 ON)
endif()
message(STATUS "BUILD_CPP="     ${BUILD_CPP})
message(STATUS "BUILD_PYTHON="  ${BUILD_PYTHON})
message(STATUS "BUILD_R="       ${BUILD_R})
message(STATUS "BUILD_TESTING=" ${BUILD_TESTING})
message(STATUS "BUILD_DOC="     ${BUILD_DOC})
message(STATUS "USE_HDF5="      ${USE_HDF5})

# Create gstlearn cmake file path in the build tree
cmake_path(APPEND GSTLEARN_CMAKE_FILE ${PROJECT_BINARY_DIR} "gstlearn.cmake")

# Activate the support of upper case XXX_ROOT variables
if(POLICY CMP0144)
  cmake_policy(SET CMP0144 NEW)
endif()

####################################################
## EXTERNAL LIBS
add_subdirectory(3rd-party/gmtsph)

####################################################
## BUILD & INSTALL

include(cmake/version.cmake)
include(cmake/doc.cmake)
# BUILD_CPP option not needed for print_version or doxygen targets
if (BUILD_CPP)
  include(cmake/cpp.cmake)
  include(cmake/install.cmake)
endif()
if (BUILD_DOC)
  include(cmake/doxygen.cmake)
endif()

####################################################
## PACKAGES

if (BUILD_PYTHON)
  add_subdirectory(python)
  set(SWIG ON)
endif()

if (BUILD_R)
  add_subdirectory(r)
  set(SWIG ON)
endif()

if (SWIG)
  add_subdirectory(swig)
endif()

####################################################
## TESTING

# Add non-regression test target
if (BUILD_TESTING)
  include(CTest)
  enable_testing()

  add_subdirectory(tests)
endif()

####################################################
## DEMONSTRATION SCRIPTS

add_subdirectory(doc/demo)
add_subdirectory(doc/courses)

# Force generation of compilation database (for clangd LSP server)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

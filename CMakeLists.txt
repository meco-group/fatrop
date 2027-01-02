cmake_minimum_required(VERSION 3.14)
project(fatrop VERSION 1.2.99 LANGUAGES CXX C)

include(CMakePackageConfigHelpers)
include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Generate position-independent code
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# Set default build type to Release
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build." FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
    "Debug" "Release")
endif()

# Set compilation flags for Debug
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0")

# Option to build tests (default is ON)
option(BUILD_TESTS "Build the tests" ON)
option(BUILD_EXAMPLES "Build the examples" ON)
option(BUILD_WITH_C_INTERFACE "Build with C interface support" ON)
option(BUILD_SHARED_LIBS "Build fatrop as a shared library" ON)
option(FATROP_ENABLE_ASAN "Build with AddressSanitizer/UBSan and force-enable assertions" OFF)

# Problem types compiled into the library
option(FATROP_WITH_OCP "Build the solver for optimal control problems (OcpType)" ON)
option(FATROP_WITH_DENSE "Build the solver for dense problems (DenseType)" ON)
option(FATROP_WITH_GRAPH "Build the solver for graph problems (GraphProblem)" ON)
option(FATROP_WITH_SOFT "Build soft constraints (SoftType) over the OCP and dense problem types" OFF)

if(BUILD_WITH_C_INTERFACE AND NOT FATROP_WITH_OCP)
  message(FATAL_ERROR "BUILD_WITH_C_INTERFACE requires FATROP_WITH_OCP")
endif()

if(FATROP_ENABLE_ASAN)
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer -g -UNDEBUG)
  add_link_options(-fsanitize=address,undefined)
endif()

# Define installation directories
set(LIBRARY_INSTALL_DIR "${CMAKE_INSTALL_LIBDIR}")
set(ARCHIVE_INSTALL_DIR "${CMAKE_INSTALL_LIBDIR}")
set(RUNTIME_INSTALL_DIR "${CMAKE_INSTALL_BINDIR}")
set(INCLUDE_INSTALL_DIR "${CMAKE_INSTALL_INCLUDEDIR}")
set(CMAKE_INSTALL_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}")

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/fatropConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/fatropConfig.cmake"
    INSTALL_DESTINATION "${CMAKE_INSTALL_DIR}"
)

write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/fatropConfigVersion.cmake"
    VERSION "${PROJECT_VERSION}"
    COMPATIBILITY SameMajorVersion
)

install(
    FILES
        "${CMAKE_CURRENT_BINARY_DIR}/fatropConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/fatropConfigVersion.cmake"
    DESTINATION "${CMAKE_INSTALL_DIR}"
)

# Add the external directory
add_subdirectory(external)

# Add BLASFEO
if(WITH_BUILD_BLASFEO)
    # BLASFEO is already available from FetchContent
    add_library(blasfeo::blasfeo ALIAS blasfeo)
else()
    find_package(blasfeo REQUIRED)
endif()


# Add include directories
include_directories(${CMAKE_SOURCE_DIR}/include)

# Add the fatrop source directory
add_subdirectory(src)

# Add the c_interface directory if BUILD_WITH_C_INTERFACE is enabled
if(BUILD_WITH_C_INTERFACE)
    add_subdirectory(c_interface)
endif()

# Add the examples directory
if(BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

# Build tests if the option is enabled
if(BUILD_TESTS)
  # Enable testing
  enable_testing()

  # Add the unittest directory, but exclude it from installation
  add_subdirectory(unittest)
endif()

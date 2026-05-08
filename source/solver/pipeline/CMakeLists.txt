cmake_minimum_required(VERSION 3.16)
project(MinebugsSolver VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

# --- Sources ---
file(GLOB_RECURSE SOURCES "src/*.cpp")

# --- Executable ---
add_executable(solver_cpp ${SOURCES})

# --- Local include dir ---
target_include_directories(solver_cpp PRIVATE include)

# --- Locate HiGHS ---
# Priority:
#   1. HIGHS_PREFIX env var (set by build_pipeline.sh)
#   2. System-wide search (CMake default paths + multiarch)
#   3. find_package fallback (highs CMake config)

if(DEFINED ENV{HIGHS_PREFIX})
    set(HIGHS_PREFIX "$ENV{HIGHS_PREFIX}")
    message(STATUS "HiGHS prefix (from env): ${HIGHS_PREFIX}")

    # Include paths
    target_include_directories(solver_cpp PRIVATE
        "${HIGHS_PREFIX}/include/highs"
        "${HIGHS_PREFIX}/include"
    )

    # Library search: standard lib dir + multiarch subdirs (Debian/Ubuntu)
    find_library(HIGHS_LIB NAMES highs libhighs
        PATHS "${HIGHS_PREFIX}/lib"
        PATH_SUFFIXES
            "x86_64-linux-gnu"
            "aarch64-linux-gnu"
            "arm-linux-gnueabihf"
        NO_DEFAULT_PATH
    )
endif()

if(HIGHS_LIB)
    message(STATUS "HiGHS library: ${HIGHS_LIB}")
    target_link_libraries(solver_cpp PRIVATE ${HIGHS_LIB})
else()
    # System-wide fallback (no HIGHS_PREFIX or not found at given prefix)
    message(STATUS "Searching for HiGHS system-wide...")
    find_library(HIGHS_LIB_SYS NAMES highs libhighs)

    if(HIGHS_LIB_SYS)
        message(STATUS "HiGHS library (system): ${HIGHS_LIB_SYS}")
        target_link_libraries(solver_cpp PRIVATE ${HIGHS_LIB_SYS})

        # Try to infer include path from library location
        get_filename_component(_HIGHS_LIB_DIR "${HIGHS_LIB_SYS}" DIRECTORY)
        get_filename_component(_HIGHS_ROOT "${_HIGHS_LIB_DIR}/.." ABSOLUTE)
        target_include_directories(solver_cpp PRIVATE
            "${_HIGHS_ROOT}/include/highs"
            "${_HIGHS_ROOT}/include"
        )
    else()
        # Last resort: CMake config package (requires HiGHS installed with CMake support)
        message(STATUS "Trying find_package(highs)...")
        find_package(highs CONFIG REQUIRED)
        target_link_libraries(solver_cpp PRIVATE highs::highs)
    endif()
endif()

# --- Install ---
install(TARGETS solver_cpp DESTINATION bin)

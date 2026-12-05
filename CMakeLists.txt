cmake_minimum_required(VERSION 3.18)
project(PCG_IMRT LANGUAGES C CXX)

# ---------------------------------------------------------------------------
# Pareto Column Generation (PCG) for bi-objective IMRT direct aperture
# optimization -- INFORMS Journal on Computing 2023.0184.
#
#   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
#   cmake --build build -j
#
# Options
#   PCG_WITH_CPLEX=ON   build the CPLEX restricted-master baseline (algorithm 3)
#   CPLEX_STUDIO_DIR    root of IBM ILOG CPLEX Optimization Studio
# ---------------------------------------------------------------------------

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3")          # as in the original makefile

option(PCG_WITH_CPLEX "Build the CPLEX restricted master problem (algorithm 3)" OFF)

# --- Eigen 3.4 (header only). Eigen 5 changed APIs used here (SparseVector::prune).
find_package(Eigen3 3.3 QUIET NO_MODULE)
if(Eigen3_FOUND AND Eigen3_VERSION VERSION_LESS 4)
  message(STATUS "Using system Eigen ${Eigen3_VERSION}")
else()
  message(STATUS "Fetching Eigen 3.4.0")
  include(FetchContent)
  FetchContent_Declare(eigen
    URL      https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
    URL_HASH SHA256=8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    SOURCE_SUBDIR _headers_only)   # no CMakeLists there: download only, do not configure Eigen
  FetchContent_MakeAvailable(eigen)
  add_library(Eigen3::Eigen INTERFACE IMPORTED)
  set_target_properties(Eigen3::Eigen PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${eigen_SOURCE_DIR}")
endif()

# --- matio (reads the CORT MATLAB .mat files)
find_path(MATIO_INCLUDE_DIR matio.h HINTS ENV MATIO_ROOT PATH_SUFFIXES include)
find_library(MATIO_LIBRARY matio HINTS ENV MATIO_ROOT PATH_SUFFIXES lib)
if(NOT MATIO_INCLUDE_DIR OR NOT MATIO_LIBRARY)
  message(FATAL_ERROR "matio not found. Install it (brew install libmatio / apt install libmatio-dev) "
                      "or set MATIO_ROOT. See README.md.")
endif()

# --- OpenMP (parallel reading of beam data and pricing)
if(APPLE AND NOT OpenMP_ROOT)
  execute_process(COMMAND brew --prefix libomp OUTPUT_VARIABLE _omp OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(_omp)
    set(OpenMP_ROOT "${_omp}")
  endif()
endif()
find_package(OpenMP REQUIRED COMPONENTS CXX)

set(PCG_SRC_DIRS src src/data src/pricing src/master src/pcg)
set(PCG_SOURCES)
foreach(d ${PCG_SRC_DIRS})
  file(GLOB _s CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/${d}/*.cpp)
  list(APPEND PCG_SOURCES ${_s})
endforeach()
add_executable(pcg ${PCG_SOURCES})
foreach(d ${PCG_SRC_DIRS})
  target_include_directories(pcg PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/${d})
endforeach()
target_include_directories(pcg PRIVATE ${MATIO_INCLUDE_DIR})
target_link_libraries(pcg PRIVATE Eigen3::Eigen ${MATIO_LIBRARY} OpenMP::OpenMP_CXX)
# The legacy code base produces many warnings; keep the build log readable.
target_compile_options(pcg PRIVATE -w)

# --- optional CPLEX (tested with CPLEX 12.6.2 in the paper)
if(PCG_WITH_CPLEX)
  set(CPLEX_STUDIO_DIR "$ENV{CPLEX_STUDIO_DIR}" CACHE PATH "IBM ILOG CPLEX Optimization Studio root")
  find_path(CPLEX_INCLUDE_DIR ilcplex/cplex.h HINTS ${CPLEX_STUDIO_DIR}/cplex/include)
  find_path(CONCERT_INCLUDE_DIR ilconcert/iloenv.h HINTS ${CPLEX_STUDIO_DIR}/concert/include)
  file(GLOB _cplex_libdirs ${CPLEX_STUDIO_DIR}/cplex/lib/*/static_pic)
  file(GLOB _concert_libdirs ${CPLEX_STUDIO_DIR}/concert/lib/*/static_pic)
  find_library(ILOCPLEX_LIB ilocplex HINTS ${_cplex_libdirs})
  find_library(CPLEX_LIB cplex HINTS ${_cplex_libdirs})
  find_library(CONCERT_LIB concert HINTS ${_concert_libdirs})
  if(NOT CPLEX_INCLUDE_DIR OR NOT CONCERT_INCLUDE_DIR OR NOT ILOCPLEX_LIB OR NOT CPLEX_LIB OR NOT CONCERT_LIB)
    message(FATAL_ERROR "CPLEX not found; set CPLEX_STUDIO_DIR")
  endif()
  target_compile_definitions(pcg PRIVATE PCG_WITH_CPLEX IL_STD)
  target_include_directories(pcg PRIVATE ${CPLEX_INCLUDE_DIR} ${CONCERT_INCLUDE_DIR})
  target_link_libraries(pcg PRIVATE ${ILOCPLEX_LIB} ${CONCERT_LIB} ${CPLEX_LIB} pthread m dl)
endif()

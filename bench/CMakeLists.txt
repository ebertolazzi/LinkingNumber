# Standalone benchmark project (NOT part of the main build):
#
#   cmake -S bench -B bench/build -DCMAKE_BUILD_TYPE=Release
#   cmake --build bench/build -j
#
# lk_bench     : uses only the library LinkingNumber (parent directory)
# fln_discretize: uses the sources of Qu & James "Fast Linking Numbers" found in
#   FLN_DIR (default ../external/fastlinkingnumbers, read only), built here
#   (needs Eigen3 and OpenMP; on macOS: brew install eigen libomp).
cmake_minimum_required( VERSION 3.21 )
project( LinkingNumberBench LANGUAGES CXX )

if ( NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES )
  set( CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE )
endif()
set( CMAKE_CXX_EXTENSIONS OFF )

set( FLN_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../external/fastlinkingnumbers"
     CACHE PATH "Source tree of github.com/antequ/fastlinkingnumbers" )

# the library (tests, install and docs are off when it is not top level)
add_subdirectory( ${CMAKE_CURRENT_SOURCE_DIR}/.. linking_number_lib EXCLUDE_FROM_ALL )

add_executable( lk_bench lk_bench.cc )
target_link_libraries( lk_bench PRIVATE LinkingNumber::linking_number linking_number_options )
target_compile_features( lk_bench PRIVATE cxx_std_20 )

if ( EXISTS "${FLN_DIR}/src/discretize.cpp" )
  find_package( Eigen3 3.3 REQUIRED NO_MODULE )
  find_package( OpenMP )
  if ( NOT OpenMP_CXX_FOUND AND APPLE )
    # Apple clang has no bundled OpenMP: use Homebrew libomp
    set( _omp /opt/homebrew/opt/libomp )
    if ( NOT EXISTS ${_omp}/include/omp.h )
      set( _omp /usr/local/opt/libomp )
    endif()
    set( OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${_omp}/include" )
    set( OpenMP_CXX_LIB_NAMES omp )
    set( OpenMP_omp_LIBRARY ${_omp}/lib/libomp.dylib )
    find_package( OpenMP )
  endif()
  add_executable( fln_discretize
    fln_discretize.cpp
    ${FLN_DIR}/src/curve.cpp
    ${FLN_DIR}/src/model.cpp
    ${FLN_DIR}/src/discretize.cpp
    ${FLN_DIR}/src/potential_link_search.cpp )
  target_include_directories( fln_discretize PRIVATE ${FLN_DIR}/include ${FLN_DIR}/src )
  target_compile_features( fln_discretize PRIVATE cxx_std_17 )
  target_compile_options( fln_discretize PRIVATE -O3 -w )
  target_link_libraries( fln_discretize PRIVATE Eigen3::Eigen )
  if ( OpenMP_CXX_FOUND )
    target_link_libraries( fln_discretize PRIVATE OpenMP::OpenMP_CXX )
  endif()
else()
  message( STATUS "bench: ${FLN_DIR} not found, fln_discretize not built" )
endif()

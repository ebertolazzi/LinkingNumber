#-----------------------------------------------------------------------#
#  LinkingNumber: certified linking number / writhe of polygonal curves #
#                                                                       #
#  Copyright (C) 2022-2026 Enrico Bertolazzi                            #
#      Dipartimento di Ingegneria Industriale                           #
#      Universita` degli Studi di Trento                                #
#      email: enrico.bertolazzi@unitn.it                                #
#-----------------------------------------------------------------------#

cmake_minimum_required( VERSION 3.21 )

project(
  LinkingNumber
  VERSION      1.1.0
  DESCRIPTION  "Certified linking number and writhe of closed polygonal curves"
  HOMEPAGE_URL "https://github.com/ebertolazzi/LinkingNumber"
  LANGUAGES    CXX
)

include( GNUInstallDirs )
include( CMakePackageConfigHelpers )

#  ___        _   _
# / _ \ _ __ | |_(_) ___  _ __  ___
#| | | | '_ \| __| |/ _ \| '_ \/ __|
#| |_| | |_) | |_| | (_) | | | \__ \
# \___/| .__/ \__|_|\___/|_| |_|___/
#      |_|
option( LK_BUILD_TESTS  "Build the C++ tests (CTest)"                  ${PROJECT_IS_TOP_LEVEL} )
option( LK_BUILD_MATLAB "Build the MATLAB MEX files into toolbox/bin"   OFF )
option( LK_BUILD_DOCS   "Add the 'docs' target (Doxygen)"               OFF )
option( LK_INSTALL      "Generate the install rules"                    ${PROJECT_IS_TOP_LEVEL} )
option( LK_WARNINGS_AS_ERRORS "Treat compiler warnings as errors"       OFF )
set( LK_SANITIZE "" CACHE STRING "Sanitizers, e.g. \"address,undefined\" (GCC/Clang only)" )

if ( PROJECT_IS_TOP_LEVEL AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES )
  set( CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE )
endif()

set( CMAKE_CXX_EXTENSIONS OFF )

find_package( Threads REQUIRED )

#__        __             _
#\ \      / /_ _ _ __ _ __ (_)_ __   __ _ ___
# \ \ /\ / / _` | '__| '_ \| | '_ \ / _` / __|
#  \ V  V / (_| | |  | | | | | | | | (_| \__ \
#   \_/\_/ \__,_|_|  |_| |_|_|_| |_|\__, |___/
#                                   |___/
add_library( linking_number_options INTERFACE )
if ( CMAKE_CXX_COMPILER_ID MATCHES "MSVC" )
  target_compile_options( linking_number_options INTERFACE /W4 /permissive- /EHsc )
  if ( LK_WARNINGS_AS_ERRORS )
    target_compile_options( linking_number_options INTERFACE /WX )
  endif()
else()
  target_compile_options(
    linking_number_options INTERFACE
    -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion
  )
  if ( LK_WARNINGS_AS_ERRORS )
    target_compile_options( linking_number_options INTERFACE -Werror )
  endif()
  if ( LK_SANITIZE )
    target_compile_options( linking_number_options INTERFACE -fsanitize=${LK_SANITIZE} -fno-omit-frame-pointer -g )
    target_link_options   ( linking_number_options INTERFACE -fsanitize=${LK_SANITIZE} )
  endif()
endif()

#_     _ _                          
#| |   (_) |__  _ __ __ _ _ __ _   _ 
#| |   | | '_ \| '__/ _` | '__| | | |
#| |___| | |_) | | | (_| | |  | |_| |
#|_____|_|_.__/|_|  \__,_|_|   \__, |
#                              |___/
add_library( linking_number toolbox/src/linking_number.cc )
add_library( LinkingNumber::linking_number ALIAS linking_number )

target_compile_features( linking_number PUBLIC cxx_std_20 )
target_include_directories(
  linking_number PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/toolbox/src>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(
  linking_number
  PUBLIC  Threads::Threads
  PRIVATE $<BUILD_INTERFACE:linking_number_options>
)
# The error bounds of the algorithm assume plain IEEE operations: forbid fused
# multiply-add contraction so that results do not depend on the compiler
# (GCC contracts by default, Clang only within an expression) and match the
# MEX files built with the `mex` command (which passes -ffp-contract=off).
target_compile_options(
  linking_number PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang,IntelLLVM>:-ffp-contract=off>
)
set_target_properties(
  linking_number PROPERTIES
  EXPORT_NAME                 linking_number
  POSITION_INDEPENDENT_CODE   ON
  VERSION                     ${PROJECT_VERSION}
  SOVERSION                   ${PROJECT_VERSION_MAJOR}
  CXX_VISIBILITY_PRESET       hidden
  VISIBILITY_INLINES_HIDDEN   ON
)
if ( BUILD_SHARED_LIBS AND WIN32 )
  set_target_properties( linking_number PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON )
endif()

#_____         _
#|_   _|__  ___| |_ ___
#  | |/ _ \/ __| __/ __|
#  | |  __/\__ \ |_\__ \
#  |_|\___||___/\__|___/
if ( LK_BUILD_TESTS )
  include( CTest )
  foreach ( t IN ITEMS test1 test2 test3 )
    add_executable( ${t} tests-cpp/${t}.cc )
    target_link_libraries( ${t} PRIVATE LinkingNumber::linking_number linking_number_options )
    add_test( NAME ${t} COMMAND ${t} )
    set_tests_properties( ${t} PROPERTIES TIMEOUT 300 LABELS "cpp;regression" )
  endforeach()

  # Systematic unit tests, one executable per area of the API (in-repo framework
  # tests-cpp/check.hh): `ctest -L unit`, or e.g. `ctest -L angle`.
  #   vec3    norm3/dot3/dist3/cross, to_u64_saturated, Constants, concepts, Error
  #   angle   Angle::build, BigAngle (init, +=, -=, getters, checkSigma, <<)
  #   curves  setup/reset/init_curve/add_point/close_curve/add_segment/add_curve, weights
  #   lk      evaluate/eval/eval_mt/evals/lk_computed on analytic links
  #   writhe  writhe/writhe_mt
  foreach ( area IN ITEMS vec3 angle curves lk writhe )
    add_executable( test_${area} tests-cpp/test_${area}.cc )
    target_link_libraries( test_${area} PRIVATE LinkingNumber::linking_number linking_number_options )
    add_test( NAME unit_${area} COMMAND test_${area} )
    set_tests_properties( unit_${area} PROPERTIES TIMEOUT 300 LABELS "cpp;unit;${area}" )
  endforeach()
endif()

#__  __    _  _____ _        _    ____
#|  \/  |  / \|_   _| |      / \  | __ )
#| |\/| | / _ \ | | | |     / _ \ |  _ \
#| |  | |/ ___ \| | | |___ / ___ \| |_) |
#|_|  |_/_/   \_\_| |_____/_/   \_\____/
if ( LK_BUILD_MATLAB )
  find_package( Matlab REQUIRED COMPONENTS MX_LIBRARY )
  set( LK_MEX_DIR "${CMAKE_CURRENT_SOURCE_DIR}/toolbox/bin" )
  file( MAKE_DIRECTORY "${LK_MEX_DIR}" )

  # name of the MEX function -> source file
  set( LK_MEX_lk     toolbox/src_mex/mex_lk.cc )
  set( LK_MEX_writhe toolbox/src_mex/mex_writhe.cc )

  foreach ( m IN ITEMS lk writhe )
    matlab_add_mex(
      NAME        mex_${m}
      SRC         ${LK_MEX_${m}}
      OUTPUT_NAME ${m}
      LINK_TO     LinkingNumber::linking_number linking_number_options
      R2018a
    )
    set_target_properties(
      mex_${m} PROPERTIES
      LIBRARY_OUTPUT_DIRECTORY "${LK_MEX_DIR}"
      RUNTIME_OUTPUT_DIRECTORY "${LK_MEX_DIR}"
      CXX_VISIBILITY_PRESET    hidden
    )
    if ( APPLE )
      # FindMatlab links C-API MEX files with the C++ MEX export list, which
      # fails with recent ld ("_mexCreateMexFunction" undefined). Use the same
      # export list as the `mex` command.
      get_target_property( lk_lf mex_${m} LINK_FLAGS )
      string( REGEX REPLACE " -Wl,-U,_mex[A-Za-z]+" "" lk_lf "${lk_lf}" )
      string( REPLACE "cppMexFunction.map" "mexFunction.map" lk_lf "${lk_lf}" )
      set_target_properties( mex_${m} PROPERTIES LINK_FLAGS "${lk_lf}" )
    endif()
    foreach ( cfg IN LISTS CMAKE_CONFIGURATION_TYPES )
      string( TOUPPER ${cfg} CFG )
      set_target_properties(
        mex_${m} PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY_${CFG} "${LK_MEX_DIR}"
        RUNTIME_OUTPUT_DIRECTORY_${CFG} "${LK_MEX_DIR}"
      )
    endforeach()
    if ( LK_INSTALL )
      install( TARGETS mex_${m} LIBRARY DESTINATION ${CMAKE_INSTALL_DATADIR}/LinkingNumber/matlab/bin
                                RUNTIME DESTINATION ${CMAKE_INSTALL_DATADIR}/LinkingNumber/matlab/bin )
    endif()
  endforeach()
endif()

#____
#|  _ \  ___   ___ ___
#| | | |/ _ \ / __/ __|
#| |_| | (_) | (__\__ \
#|____/ \___/ \___|___/
if ( LK_BUILD_DOCS )
  find_package( Doxygen REQUIRED )
  set( DOXYGEN_PROJECT_NAME        "Linking Number" )
  set( DOXYGEN_PROJECT_NUMBER      ${PROJECT_VERSION} )
  set( DOXYGEN_PROJECT_BRIEF       "${PROJECT_DESCRIPTION}" )
  set( DOXYGEN_OUTPUT_DIRECTORY    "${CMAKE_CURRENT_BINARY_DIR}/docs" )
  set( DOXYGEN_GENERATE_LATEX      NO )
  set( DOXYGEN_EXTRACT_ALL         YES )
  set( DOXYGEN_EXTRACT_PRIVATE     NO )
  set( DOXYGEN_QUIET               YES )
  set( DOXYGEN_HAVE_DOT            NO )
  set( DOXYGEN_WARN_IF_UNDOCUMENTED NO )
  set( DOXYGEN_FILE_PATTERNS       *.hh )
  set( DOXYGEN_PREDEFINED          "__cplusplus=202002L" )
  doxygen_add_docs(
    docs
    "${CMAKE_CURRENT_SOURCE_DIR}/toolbox/src/linking_number.hh"
    COMMENT "Generating API documentation with Doxygen"
  )
endif()

# ___           _        _ _
#|_ _|_ __  ___| |_ __ _| | |
# | || '_ \/ __| __/ _` | | |
# | || | | \__ \ || (_| | | |
#|___|_| |_|___/\__\__,_|_|_|
if ( LK_INSTALL )
  install(
    TARGETS linking_number
    EXPORT  LinkingNumberTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  )
  install( FILES toolbox/src/linking_number.hh DESTINATION ${CMAKE_INSTALL_INCLUDEDIR} )

  set( LK_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/LinkingNumber )
  install(
    EXPORT      LinkingNumberTargets
    NAMESPACE   LinkingNumber::
    DESTINATION ${LK_CMAKE_DIR}
  )
  configure_package_config_file(
    cmake/LinkingNumberConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/LinkingNumberConfig.cmake
    INSTALL_DESTINATION ${LK_CMAKE_DIR}
  )
  write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/LinkingNumberConfigVersion.cmake
    VERSION       ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
  )
  install(
    FILES
      ${CMAKE_CURRENT_BINARY_DIR}/LinkingNumberConfig.cmake
      ${CMAKE_CURRENT_BINARY_DIR}/LinkingNumberConfigVersion.cmake
    DESTINATION ${LK_CMAKE_DIR}
  )
endif()

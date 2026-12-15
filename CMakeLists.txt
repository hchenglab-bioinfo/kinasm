cmake_minimum_required(VERSION 3.20)
project(kinasm LANGUAGES C CXX)

# GCC >= 12.2.0
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS "12.2.0")
    message(FATAL_ERROR
      "GCC >= 12.2.0 is required, but found ${CMAKE_CXX_COMPILER_VERSION} "
      "(${CMAKE_CXX_COMPILER}). Please load a newer GCC module (e.g. GCC/12.2.0)."
    )
  endif()
else()
  message(FATAL_ERROR
    "This project requires GCC >= 12.2.0. Detected compiler: "
    "${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION} (${CMAKE_CXX_COMPILER})."
  )
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(KINASM_ENABLE_NATIVE  "Enable -march=native" OFF)
option(KINASM_ENABLE_O3      "Enable -O3"           ON)
option(KINASM_ENABLE_CURL    "Enable HTSlib remote URL support when libcurl is available" ON)

if (KINASM_ENABLE_O3)
  add_compile_options($<$<COMPILE_LANGUAGE:C>:-O3>  $<$<COMPILE_LANGUAGE:CXX>:-O3>)
endif()

if (KINASM_ENABLE_NATIVE)
  add_compile_options($<$<COMPILE_LANGUAGE:C>:-march=native>  $<$<COMPILE_LANGUAGE:CXX>:-march=native>)
  include(CheckCXXCompilerFlag)
  check_cxx_compiler_flag(-mno-avx512fp16 KINASM_HAVE_NO_AVX512FP16)
  if (KINASM_HAVE_NO_AVX512FP16)
    add_compile_options($<$<COMPILE_LANGUAGE:C>:-mno-avx512fp16>  $<$<COMPILE_LANGUAGE:CXX>:-mno-avx512fp16>)
  endif()
endif()

find_package(ZLIB REQUIRED)
find_package(BZip2 REQUIRED)
find_package(LibLZMA REQUIRED)
find_package(Threads REQUIRED)

set(KINASM_HAVE_CURL OFF)
if (KINASM_ENABLE_CURL)
  find_package(CURL QUIET)
  if (CURL_FOUND)
    set(KINASM_HAVE_CURL ON)
  endif()
endif()

if (KINASM_HAVE_CURL)
  set(HTS_CURL_MODE "curl")
  set(HTS_CURL_OBJECTS "hfile_libcurl.o")
  set(HTS_DEFAULT_LIBS "-lz -lm -lbz2 -llzma -lcurl")
  message(STATUS "HTSlib remote URL support: enabled")
else()
  set(HTS_CURL_MODE "no-curl")
  set(HTS_CURL_OBJECTS "")
  set(HTS_DEFAULT_LIBS "-lz -lm -lbz2 -llzma")
  if (KINASM_ENABLE_CURL)
    message(STATUS "HTSlib remote URL support: disabled (libcurl not found)")
  else()
    message(STATUS "HTSlib remote URL support: disabled")
  endif()
endif()

# sources
file(GLOB KINASM_SRC CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
)

add_executable(kinasm
  "${CMAKE_CURRENT_SOURCE_DIR}/main.cpp"
  ${KINASM_SRC}
)

target_include_directories(kinasm PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/external/WFA2-lib"
  "${CMAKE_CURRENT_SOURCE_DIR}/external/minimap2"
  "${CMAKE_CURRENT_SOURCE_DIR}/external/htslib"
)

# submodules
set(EXTERNAL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/external")

if (NOT EXISTS "${EXTERNAL_DIR}/minimap2/Makefile")
  message(FATAL_ERROR "external/minimap2 missing. Run: git submodule update --init --recursive")
endif()
if (NOT EXISTS "${EXTERNAL_DIR}/WFA2-lib/CMakeLists.txt")
  message(FATAL_ERROR "external/WFA2-lib missing. Run: git submodule update --init --recursive")
endif()
if (NOT EXISTS "${EXTERNAL_DIR}/htslib/bgzf.c")
  message(FATAL_ERROR "external/htslib missing. Run: git submodule update --init --recursive")
endif()

include(ExternalProject)
set(EXTERNAL_BUILD_DIR "${CMAKE_BINARY_DIR}/external_build")

set(KINASM_JOBS_DEFAULT 5)
if(DEFINED ENV{KINASM_JOBS})
  set(KINASM_JOBS "$ENV{KINASM_JOBS}")
else()
  set(KINASM_JOBS "${KINASM_JOBS_DEFAULT}")
endif()
set(SUBMAKE_ENV ${CMAKE_COMMAND} -E env MAKEFLAGS=s)
if (CMAKE_GENERATOR MATCHES "Makefiles")
  set(KINASM_MAKE "${CMAKE_MAKE_PROGRAM}")
else()
  find_program(KINASM_MAKE NAMES gmake make NAMES_PER_DIR REQUIRED)
endif()

function(append_include_flags var)
  string(STRIP "${${var}}" flags)
  foreach(dir ${ARGN})
    if (dir MATCHES " ")
      string(APPEND flags " -I\"${dir}\"")
    else()
      string(APPEND flags " -I${dir}")
    endif()
  endforeach()
  string(STRIP "${flags}" flags)
  set(${var} "${flags}" PARENT_SCOPE)
endfunction()

set(MINIMAP2_CPPFLAGS "-DHAVE_KALLOC ${CMAKE_C_FLAGS}")
append_include_flags(MINIMAP2_CPPFLAGS ${ZLIB_INCLUDE_DIRS})
set(HTS_CPPFLAGS "${CMAKE_C_FLAGS}")
append_include_flags(HTS_CPPFLAGS ${ZLIB_INCLUDE_DIRS} ${BZIP2_INCLUDE_DIRS} ${LIBLZMA_INCLUDE_DIRS})
if (KINASM_HAVE_CURL)
  append_include_flags(HTS_CPPFLAGS ${CURL_INCLUDE_DIRS})
endif()

# 1) minimap2 -> libminimap2.a
set(MINIMAP2_SRC   "${EXTERNAL_DIR}/minimap2")
set(MINIMAP2_BUILD "${EXTERNAL_BUILD_DIR}/minimap2")
set(MINIMAP2_LIB   "${MINIMAP2_BUILD}/libminimap2.a")
file(GLOB_RECURSE MINIMAP2_SOURCES CONFIGURE_DEPENDS "${MINIMAP2_SRC}/*.c" "${MINIMAP2_SRC}/*.h" "${MINIMAP2_SRC}/Makefile")
set(MINIMAP2_MAKE ${SUBMAKE_ENV} ${KINASM_MAKE} -C "${MINIMAP2_BUILD}" "CC=${CMAKE_C_COMPILER}" "CPPFLAGS=${MINIMAP2_CPPFLAGS}")
if (CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64)$")
  list(APPEND MINIMAP2_MAKE aarch64=1)
endif()

add_custom_command(
  OUTPUT "${MINIMAP2_LIB}"
  COMMAND ${CMAKE_COMMAND} -E remove_directory "${MINIMAP2_BUILD}"
  COMMAND ${CMAKE_COMMAND} -E copy_directory "${MINIMAP2_SRC}" "${MINIMAP2_BUILD}"
  COMMAND ${MINIMAP2_MAKE} clean
  COMMAND ${MINIMAP2_MAKE} -j ${KINASM_JOBS} libminimap2.a
  DEPENDS ${MINIMAP2_SOURCES}
  COMMENT "Building minimap2 (libminimap2.a)"
  VERBATIM
)

add_custom_target(minimap2_build ALL DEPENDS "${MINIMAP2_LIB}")

add_library(minimap2_static STATIC IMPORTED GLOBAL)
set_target_properties(minimap2_static PROPERTIES
  IMPORTED_LOCATION "${MINIMAP2_LIB}"
  INTERFACE_INCLUDE_DIRECTORIES "${MINIMAP2_SRC}"
)
add_dependencies(minimap2_static minimap2_build)

# 2) WFA2-lib -> libwfa2.a + libwfa2cpp.a
set(WFA_SRC   "${EXTERNAL_DIR}/WFA2-lib")
set(WFA_BUILD "${EXTERNAL_BUILD_DIR}/WFA2-lib")
set(WFA2_LIB    "${WFA_BUILD}/libwfa2.a")
set(WFA2CPP_LIB "${WFA_BUILD}/libwfa2cpp.a")

if (KINASM_ENABLE_NATIVE)
  set(WFA_BUILD_TYPE Release)
  set(WFA_FLAG_ARGS)
else()
  set(WFA_BUILD_TYPE RelWithDebInfo)
  set(WFA_FLAG_ARGS
    "-DCMAKE_C_FLAGS_RELWITHDEBINFO:STRING=-O3 -DNDEBUG -D_FILE_OFFSET_BITS=64"
    "-DCMAKE_CXX_FLAGS_RELWITHDEBINFO:STRING=-O3 -DNDEBUG -D_FILE_OFFSET_BITS=64"
  )
endif()

ExternalProject_Add(ext_wfa2
  SOURCE_DIR "${WFA_SRC}"
  BINARY_DIR "${WFA_BUILD}"
  CMAKE_GENERATOR "Unix Makefiles"
  CMAKE_ARGS
    -DCMAKE_MAKE_PROGRAM=${KINASM_MAKE}
    -DCMAKE_BUILD_TYPE=${WFA_BUILD_TYPE}
    -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
    -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
    "-DCMAKE_C_FLAGS:STRING=${CMAKE_C_FLAGS}"
    "-DCMAKE_CXX_FLAGS:STRING=${CMAKE_CXX_FLAGS}"
    ${WFA_FLAG_ARGS}
    -DBUILD_SHARED_LIBS=OFF
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON
  BUILD_COMMAND     ${SUBMAKE_ENV} ${CMAKE_COMMAND} --build "${WFA_BUILD}" --config ${WFA_BUILD_TYPE} -- -j ${KINASM_JOBS}
  BUILD_ALWAYS      ON
  INSTALL_COMMAND   ""
  BUILD_BYPRODUCTS  "${WFA2CPP_LIB}" "${WFA2_LIB}"
)

add_library(wfa2cpp_static STATIC IMPORTED GLOBAL)
set_target_properties(wfa2cpp_static PROPERTIES
  IMPORTED_LOCATION "${WFA2CPP_LIB}"
)
add_dependencies(wfa2cpp_static ext_wfa2)

add_library(wfa2_static STATIC IMPORTED GLOBAL)
set_target_properties(wfa2_static PROPERTIES
  IMPORTED_LOCATION "${WFA2_LIB}"
)
add_dependencies(wfa2_static ext_wfa2)

# 3) htslib -> custom build libhts.a
set(HTS_SRC "${EXTERNAL_DIR}/htslib")
set(HTS_BUILD "${EXTERNAL_BUILD_DIR}/htslib-${HTS_CURL_MODE}")
set(HTS_LIB "${HTS_BUILD}/libhts.a")

set(HTSCODECS_CONFIGURE_AC "${HTS_SRC}/htscodecs/configure.ac")
file(STRINGS "${HTSCODECS_CONFIGURE_AC}" HTSCODECS_AC_INIT
  LIMIT_COUNT 1
  REGEX "^AC_INIT\\(htscodecs,"
)
string(REGEX MATCH "[0-9]+(\\.[0-9]+)+" HTSCODECS_VERSION "${HTSCODECS_AC_INIT}")
if (NOT HTSCODECS_VERSION)
  message(FATAL_ERROR "Failed to read the htscodecs version from ${HTSCODECS_CONFIGURE_AC}")
endif()
set(HTSCODECS_VERSION_HEADER "${CMAKE_BINARY_DIR}/generated/htscodecs_version.h")
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/generated")
file(CONFIGURE
  OUTPUT "${HTSCODECS_VERSION_HEADER}"
  CONTENT "#define HTSCODECS_VERSION_TEXT \"${HTSCODECS_VERSION}\"\n"
  @ONLY
)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${HTSCODECS_CONFIGURE_AC}")

set(HTS_CURL_CONFIG_COMMAND)
if (NOT KINASM_HAVE_CURL)
  list(APPEND HTS_CURL_CONFIG_COMMAND
    COMMAND /bin/sh -c "sed -i '/^#define HAVE_LIBCURL 1$/d' '${HTS_BUILD}/config.h'"
  )
endif()

set(HTS_MAKE ${SUBMAKE_ENV} ${KINASM_MAKE} -C "${HTS_BUILD}" "CC=${CMAKE_C_COMPILER}" "CPPFLAGS=${HTS_CPPFLAGS}")

add_custom_command(
  OUTPUT "${HTS_LIB}"
  COMMAND ${CMAKE_COMMAND} -E remove_directory "${HTS_BUILD}"
  COMMAND ${CMAKE_COMMAND} -E copy_directory "${HTS_SRC}" "${HTS_BUILD}"
  COMMAND ${CMAKE_COMMAND} -E rm -f "${HTS_BUILD}/.git" "${HTS_BUILD}/htscodecs/.git"
  COMMAND ${HTS_MAKE} distclean
  COMMAND ${CMAKE_COMMAND} -E copy_if_different
    "${HTSCODECS_VERSION_HEADER}" "${HTS_BUILD}/htscodecs/htscodecs/version.h"
  COMMAND ${HTS_MAKE} config.h
  ${HTS_CURL_CONFIG_COMMAND}
  COMMAND ${HTS_MAKE} -j ${KINASM_JOBS}
    "NONCONFIGURE_OBJS=${HTS_CURL_OBJECTS}"
    "htslib_default_libs=${HTS_DEFAULT_LIBS}"
    libhts.a
  DEPENDS "${HTSCODECS_VERSION_HEADER}" "${HTS_SRC}/version.sh"
  COMMENT "Building htslib (libhts.a, ${HTS_CURL_MODE})"
  VERBATIM
)

add_custom_target(htslib_build ALL DEPENDS "${HTS_LIB}")

add_library(hts_static STATIC IMPORTED GLOBAL)
set_target_properties(hts_static PROPERTIES
  IMPORTED_LOCATION "${HTS_LIB}"
  INTERFACE_INCLUDE_DIRECTORIES "${HTS_SRC}"
)
add_dependencies(hts_static htslib_build)

# edlib v1.2.7 -> edlib_static
add_library(edlib_static STATIC "${EXTERNAL_DIR}/edlib/src/edlib.cpp")
target_include_directories(edlib_static SYSTEM PUBLIC "${EXTERNAL_DIR}/edlib/include")

# link
target_link_libraries(kinasm PRIVATE
  edlib_static
  minimap2_static
  wfa2cpp_static
  wfa2_static
  hts_static
  ZLIB::ZLIB
  BZip2::BZip2
  LibLZMA::LibLZMA
  Threads::Threads
)

if (KINASM_HAVE_CURL)
  target_link_libraries(kinasm PRIVATE CURL::libcurl)
endif()

add_dependencies(kinasm minimap2_build ext_wfa2 htslib_build)

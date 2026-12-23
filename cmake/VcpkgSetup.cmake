# vcpkg setup for Windows builds. Include this file before project() in a
# top-level CMakeLists.txt. The third party libraries are then installed by
# vcpkg from the vcpkg.json manifest next to that CMakeLists.txt.
#
# - The vcpkg toolchain is used if VCPKG_ROOT is set (or if the toolchain is
#   given with -DCMAKE_TOOLCHAIN_FILE).
# - The triplet follows the architecture (x64 or arm64, from -A, a developer
#   prompt or the host) and the toolset: <arch>-windows-static-md for the
#   native compiler, <arch>-windows-static-md-v142 for "-T v142" (from the
#   vcpkg-triplets folder next to this file). Override with
#   -DVCPKG_TARGET_TRIPLET=<triplet>.
#
# On other platforms this file does nothing: there the libraries are installed
# with the system package manager (apt, Homebrew).

if(NOT CMAKE_HOST_WIN32)
  return()
endif()

if(NOT DEFINED CMAKE_TOOLCHAIN_FILE AND DEFINED ENV{VCPKG_ROOT})
  file(TO_CMAKE_PATH "$ENV{VCPKG_ROOT}" _gotools_vcpkg_root)
  set(CMAKE_TOOLCHAIN_FILE "${_gotools_vcpkg_root}/scripts/buildsystems/vcpkg.cmake"
    CACHE FILEPATH "vcpkg toolchain file")
endif()

if(NOT CMAKE_TOOLCHAIN_FILE MATCHES "vcpkg\\.cmake$")
  message(STATUS "vcpkg is not used (set VCPKG_ROOT or CMAKE_TOOLCHAIN_FILE to use it)")
  return()
endif()

list(APPEND VCPKG_OVERLAY_TRIPLETS "${CMAKE_CURRENT_LIST_DIR}/vcpkg-triplets")

if(NOT DEFINED VCPKG_TARGET_TRIPLET)
  # Target architecture: "-A <platform>" if given, else the target of a
  # Visual Studio developer prompt (Ninja), else the host (which is also the
  # Visual Studio generator's default platform).
  if(CMAKE_GENERATOR_PLATFORM)
    set(_gotools_arch "${CMAKE_GENERATOR_PLATFORM}")
  elseif(DEFINED ENV{VSCMD_ARG_TGT_ARCH})
    set(_gotools_arch "$ENV{VSCMD_ARG_TGT_ARCH}")
  else()
    cmake_host_system_information(RESULT _gotools_arch QUERY OS_PLATFORM)
  endif()
  string(TOLOWER "${_gotools_arch}" _gotools_arch)
  if(_gotools_arch STREQUAL "arm64")
    set(_gotools_arch arm64)
  else()
    set(_gotools_arch x64)
  endif()
  if(CMAKE_GENERATOR_TOOLSET MATCHES "^v142")
    set(_gotools_triplet ${_gotools_arch}-windows-static-md-v142)
  else()
    set(_gotools_triplet ${_gotools_arch}-windows-static-md)
  endif()
  set(VCPKG_TARGET_TRIPLET ${_gotools_triplet} CACHE STRING "vcpkg target triplet")
endif()
message(STATUS "vcpkg triplet: ${VCPKG_TARGET_TRIPLET}")

# Overlay ports: liblas with a patch for ARM64 (the upstream port does not
# support ARM, see vcpkg-ports/liblas/README.md).
list(APPEND VCPKG_OVERLAY_PORTS "${CMAKE_CURRENT_LIST_DIR}/vcpkg-ports")

# A BOOST_ROOT pointing to a separate Boost install would make CMake pick that
# Boost instead of the one from vcpkg (possibly built for another toolset).
if(DEFINED ENV{BOOST_ROOT})
  message(STATUS "Ignoring BOOST_ROOT=$ENV{BOOST_ROOT}, Boost is taken from vcpkg")
  unset(ENV{BOOST_ROOT})
endif()

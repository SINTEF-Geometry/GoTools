# Like arm64-windows-static-md, but built with the Visual Studio 2019 toolset
# (v142). Selected by gotools/cmake/VcpkgSetup.cmake when configuring for
# ARM64 with "-T v142".
set(VCPKG_TARGET_ARCHITECTURE arm64)
set(VCPKG_CRT_LINKAGE dynamic)
set(VCPKG_LIBRARY_LINKAGE static)
set(VCPKG_PLATFORM_TOOLSET v142)

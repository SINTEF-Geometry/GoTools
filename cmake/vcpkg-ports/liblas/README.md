Overlay of the vcpkg port liblas (copied from microsoft/vcpkg ports/liblas,
port-version 17), with arm64-endian.patch added so liblas builds for ARM64
(Windows on ARM). Used by gotools/cmake/VcpkgSetup.cmake. Remove this overlay
once the upstream port supports arm64.

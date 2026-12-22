project(viewlib)

set(CMAKE_MODULE_PATH
	${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules)

if(GoTools_ENABLE_OPENMP)
  find_package(OpenMP REQUIRED)
endif(GoTools_ENABLE_OPENMP)

find_package(OpenGL REQUIRED)
find_path(OPENGL_INCLUDE_DIR
  GL/gl.h
  # PATH_PREFIXES GL
  PATHS
  "$ENV{HOME}\\Install\\include" # For some reason HOME is not found in VS 2019.
  "C:\\Users\\$ENV{USERNAME}\\Install\\include"
  "C:\\local\\include"
  /usr/local/include
  /usr/include
  )
option(GoTools_USE_Qt4 "Use Qt4 (not Qt5)?" OFF)

# Handle Qt4 and Qt5 specific configurations
if(GoTools_USE_Qt4)
  find_package(Qt4 REQUIRED)
  set(CMAKE_INCLUDE_CURRENT_DIR ON)
else()
  if(WIN32 OR APPLE)
    # Imperative that the QTDIR variable is set (from .bashrc for instance) and pointing to qt5.
    if (QTDIR OR DEFINED ENV{QTDIR})
      # The variable was already set.
    else()
      set(QTDIR "" CACHE PATH "Path to Qt (e.g. C:/Qt/Qt5.6.2/5.6/msvc2015_64/)")
      message(SEND_ERROR "QTDIR variable is missing but required. Set to QT install dir with the required lib dir.")
    endif()
    # A QTDIR given to CMake (-DQTDIR=...) takes precedence over the environment
    # variable. This allows one Qt per build folder (e.g. x64 and ARM64).
    if(QTDIR)
      set(_gotools_qtdir "${QTDIR}")
    else()
      set(_gotools_qtdir "$ENV{QTDIR}")
    endif()
    # Prepend, do not overwrite: the vcpkg toolchain also uses CMAKE_PREFIX_PATH.
    list(PREPEND CMAKE_PREFIX_PATH "${_gotools_qtdir}")
  endif()
  find_package(Qt5 REQUIRED COMPONENTS Core Widgets Gui OpenGL)
  # On Windows, make sure the Qt found is the one in QTDIR. Otherwise CMake may
  # pick up another Qt (e.g. from PATH), possibly for another architecture,
  # which gives unresolved Qt symbols when linking.
  if(WIN32 AND _gotools_qtdir)
    file(REAL_PATH "${_gotools_qtdir}" _gotools_qtdir_real)
    file(REAL_PATH "${Qt5_DIR}" _gotools_qt5_dir_real)
    string(TOLOWER "${_gotools_qtdir_real}" _gotools_qtdir_real)
    string(TOLOWER "${_gotools_qt5_dir_real}" _gotools_qt5_dir_real)
    string(FIND "${_gotools_qt5_dir_real}/" "${_gotools_qtdir_real}/" _gotools_pos)
    if(NOT _gotools_pos EQUAL 0)
      message(FATAL_ERROR "Qt5 was found in ${Qt5_DIR}, which is not in QTDIR=${_gotools_qtdir}. "
        "Check that QTDIR exists and holds a Qt 5 build for this architecture, "
        "then delete CMakeCache.txt (or the Qt5*_DIR entries) and configure again.")
    endif()
  endif()

  # Automatically handle moc, uic, and rcc files for Qt5
  set(CMAKE_AUTOMOC ON)
  set(CMAKE_AUTOUIC ON)
  set(CMAKE_INCLUDE_CURRENT_DIR ON)
endif()

if(WIN32)
  set(GLUT_INCLUDE_DIR
    "$ENV{PROGRAMW6432}/Microsoft SDKs/Windows/v6.0A/Include"
    )
else()
  find_package(GLUT REQUIRED)
endif()

# Qt4 macros for UI and MOC processing
if(GoTools_USE_Qt4)
  macro(QT4_WRAP_UI_GO outfiles outpath)
    if(${CMAKE_MAJOR_VERSION} GREATER 2)
      qt4_extract_options(ui_files ui_options ui_target ${ARGN})
    elseif(${CMAKE_MAJOR_VERSION} GREATER 1 AND ${CMAKE_MINOR_VERSION} GREATER 7 AND ${CMAKE_PATCH_VERSION} GREATER 11)
      qt4_extract_options(ui_files ui_options ui_target ${ARGN})
    else() 
      qt4_extract_options(ui_files ui_options ${ARGN})
    endif()
    foreach(it ${ui_files})
      get_filename_component(outfile ${it} NAME_WE)
      get_filename_component(infile ${it} ABSOLUTE)
      set(outfile ${viewlib_BINARY_DIR}/${outpath}/ui_${outfile}.h) # Here we set output
      add_custom_command(OUTPUT ${outfile}
        COMMAND ${QT_UIC_EXECUTABLE}
        ARGS ${ui_options} -o ${outfile} ${infile}
        MAIN_DEPENDENCY ${infile})
      set(${outfiles} ${${outfiles}} ${outfile})
    endforeach(it)
  endmacro(QT4_WRAP_UI_GO)
  include(${QT_USE_FILE})
else()
  # Qt5 does not require a macro, as CMake_AUTOUIC handles it automatically
endif()

set(QT_USE_QTOPENGL 1)

# Include directories

include_directories(
  ${viewlib_BINARY_DIR}/include
  ${viewlib_SOURCE_DIR}/include
  ${GoIgeslib_SOURCE_DIR}/include
  ${GoToolsCore_SOURCE_DIR}/include
  ${sisl_SOURCE_DIR}/include
  ${OPENGL_INCLUDE_DIR}
  ${GLUT_INCLUDE_DIR}
  ${GoTools_COMMON_INCLUDE_DIRS}
)

if(GoTools_USE_Qt4)
  include_directories(
    ${QT_INCLUDES}
  )
else()
  include_directories(
    ${Qt5Widgets_INCLUDE_DIRS}
    ${Qt5Gui_INCLUDE_DIRS}
  )
endif()

# Linked in libraries

set(DEPLIBS
  GoIgeslib
  GoToolsCore
  sisl
  ${OPENGL_LIBRARIES}
)

if(GoTools_USE_Qt4)
  set(DEPLIBS ${DEPLIBS}
    ${QT_LIBRARIES}
  )
else()
  if(NOT (WIN32 OR APPLE))
    set(DEPLIBS ${DEPLIBS}
      Qt5OpenGL
    )
  endif()
  if(NOT APPLE)
    set(DEPLIBS ${DEPLIBS}
      ${Qt5Widgets_LIBRARIES}
      ${Qt5Core_LIBRARIES}
      ${Qt5Gui_LIBRARIES}
    )
  endif()
endif()

# Qt uic

# We do not use GLOB_RECURSE to avoid including volume directory.
# For the file to be generated we need to pass it through the QT4_WRAP_CPP macro.

# Manually specify the paths for AUTOUIC if needed
set(CMAKE_AUTOUIC_SEARCH_PATHS
    "${viewlib_SOURCE_DIR}/include/GoTools/viewlib"
    "${viewlib_SOURCE_DIR}/include/GoTools/viewlib/vol_and_lr"
)
file(GLOB viewlib_UIS ${viewlib_SOURCE_DIR}/include/GoTools/viewlib/*.ui)

if(GoTools_USE_Qt4)
  qt4_wrap_ui_go(viewlib_UIS_H "include/GoTools/viewlib" ${viewlib_UIS})
endif()

# Qt moc
file(GLOB viewlib_MOC_HDRS_TMP ${viewlib_SOURCE_DIR}/include/GoTools/viewlib/*.h)
set(viewlib_MOC_HDRS ${viewlib_MOC_HDRS_TMP} ${viewlib_UIS_H})

if(GoTools_USE_Qt4)
  qt4_wrap_cpp(viewlib_MOC_SRCS ${viewlib_MOC_HDRS}
    OPTIONS "-nw")
endif()

# Make the viewlib library
file(GLOB viewlib_SRCS src/*.C include/GoTools/viewlib/*.h)
if(BUILD_AS_SHARED_LIBRARY)
    add_library(viewlib SHARED ${viewlib_SRCS} ${viewlib_MOC_SRCS})
else(BUILD_AS_SHARED_LIBRARY)
    add_library(viewlib ${viewlib_SRCS} ${viewlib_MOC_SRCS})
endif(BUILD_AS_SHARED_LIBRARY)

set_property(TARGET viewlib
  PROPERTY FOLDER "viewlib/Libs")

# Set various compiler flags

if(NOT WIN32)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-conversion")
endif()

# Apps, examples, tests, ...?

file(GLOB viewlib_APPS app/*.C)
foreach(app ${viewlib_APPS})
  get_filename_component(appname ${app} NAME_WE)
  add_executable(${appname} ${app})
  
  if(NOT GoTools_USE_Qt4)
    qt5_use_modules(${appname} Core Widgets Gui OpenGL)
  endif()

  target_link_libraries(${appname} viewlib ${DEPLIBS})
  set_target_properties(${appname}
    PROPERTIES RUNTIME_OUTPUT_DIRECTORY app)
    set_property(TARGET ${appname}
      PROPERTY FOLDER "viewlib/Apps")
endforeach(app)

# Copy Qt dll's.
IF(WIN32)
  if(GoTools_USE_Qt4)
    set(QT_DLLS QtWidgets4.dll QtGui4.dll QtCore4.dll QtOpenGL4.dll opengl32sw.dll)
    set(QT_DEBUG_DLLS QtWidgets4d.dll QtGui4d.dll QtCore4d.dll QtOpenGL4d.dll opengl32sw.dll)
  else()
    # Take the dll's from the imported Qt targets, which works for both the
    # Qt binary releases and Qt from vcpkg (debug dll's in debug/bin).
    file(MAKE_DIRECTORY ${viewlib_BINARY_DIR}/app)
    foreach(qt_module Core Gui Widgets OpenGL)
      add_custom_command(TARGET viewlib POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory ${viewlib_BINARY_DIR}/app/$<CONFIG>
        COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_FILE:Qt5::${qt_module}> ${viewlib_BINARY_DIR}/app/$<CONFIG>/
      )
    endforeach()
    # Software OpenGL fallback, only included in the Qt binary releases.
    if(EXISTS "${_gotools_qtdir}/bin/opengl32sw.dll")
      add_custom_command(TARGET viewlib POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different "${_gotools_qtdir}/bin/opengl32sw.dll" ${viewlib_BINARY_DIR}/app/$<CONFIG>/
      )
    endif()
    set(QT_DLLS)
    set(QT_DEBUG_DLLS)
  endif()
  # First the release dll's.
  file(MAKE_DIRECTORY ${viewlib_BINARY_DIR}\\app\\Release)
  foreach( file_i ${QT_DLLS})
    ADD_CUSTOM_COMMAND(
      TARGET viewlib
      POST_BUILD
      COMMAND ${CMAKE_COMMAND}
      ARGS -E copy $ENV{QTDIR}\\bin\\${file_i} ${viewlib_BINARY_DIR}\\app\\Release\\
    )
  endforeach(file_i)
  # Then the debug dll's.
  file(MAKE_DIRECTORY ${viewlib_BINARY_DIR}\\app\\Debug)
  foreach( file_i ${QT_DEBUG_DLLS})
    ADD_CUSTOM_COMMAND(
      TARGET viewlib
      POST_BUILD
      COMMAND ${CMAKE_COMMAND}
      ARGS -E copy $ENV{QTDIR}\\bin\\${file_i} ${viewlib_BINARY_DIR}\\app\\Debug\\
    )
  endforeach(file_i)
ENDIF(WIN32)

OPTION(ViewlibVolAndLRSupport "Enable support for volumes and lr models?" ON)

# For volume models, a few more includes and libs are needed.
if(ViewlibVolAndLRSupport)

  find_package(JsonCpp REQUIRED)

  include_directories(
    ${GoTrivariate_SOURCE_DIR}/include
    ${GoLRspline2D_SOURCE_DIR}/include
    ${JSONCPP_INCLUDE_DIR}
  )
  
  set(DEPLIBS ${DEPLIBS}
    GoTrivariate
    GoLRspline2D
    ${JSONCPP_LIBRARIES}
  )

  # Qt uic
  file(GLOB viewlib_volandlr_UIS ${viewlib_SOURCE_DIR}/include/GoTools/viewlib/vol_and_lr/*.ui)
  if(GoTools_USE_Qt4)
    qt4_wrap_ui_go(viewlib_volandlr_UIS_H "include/GoTools/viewlib/vol_and_lr" ${viewlib_volandlr_UIS})
  endif()

  file(GLOB viewlib_volandlr_MOC_HDRS_TMP ${viewlib_SOURCE_DIR}/include/GoTools/viewlib/vol_and_lr/*.h)
  set(viewlib_volandlr_MOC_HDRS ${viewlib_volandlr_MOC_HDRS_TMP} ${viewlib_volandlr_UIS_H})

  # Qt moc. The option '-nw' is "not recommended" according to the Qt
  # documentation, but it gets rid of warnings...
  if(GoTools_USE_Qt4)
    qt4_wrap_cpp(viewlib_volandlr_MOC_SRCS ${viewlib_volandlr_MOC_HDRS}
      OPTIONS "-nw")
  endif()

  # Make the viewlibVolume library.
  file(GLOB_RECURSE viewlib_SRCS src/*.C include/*.h)
  if(BUILD_AS_SHARED_LIBRARY)
    add_library(viewlibVolAndLR SHARED ${viewlib_SRCS} ${viewlib_MOC_SRCS} ${viewlib_volandlr_SRCS} ${viewlib_volandlr_MOC_SRCS})
  else()
    add_library(viewlibVolAndLR ${viewlib_SRCS} ${viewlib_MOC_SRCS} ${viewlib_volandlr_SRCS} ${viewlib_volandlr_MOC_SRCS})
  endif()
  set_property(TARGET viewlibVolAndLR
    PROPERTY FOLDER "viewlib/Libs")

  file(GLOB viewlibVolAndLR_APPS app/vol_and_lr/*.C)
  foreach(app ${viewlibVolAndLR_APPS})
    get_filename_component(appname ${app} NAME_WE)
    add_executable(${appname} ${app})
    if(NOT GoTools_USE_Qt4)
     qt5_use_modules(${appname} Core Widgets Gui OpenGL)
    endif()
    target_link_libraries(${appname} viewlibVolAndLR ${DEPLIBS})
    set_target_properties(${appname}
      PROPERTIES RUNTIME_OUTPUT_DIRECTORY app)
    set_property(TARGET ${appname}
      PROPERTY FOLDER "viewlib/Apps")
  endforeach(app)

endif(ViewlibVolAndLRSupport)

# Create a tmp dir for generated data.
execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}/tmp)

# === Install Targets and Export Package ===

include(CMakePackageConfigHelpers)

# 1. Setup Installation Paths
IF(WIN32)
  # Windows
  # Note: Ensure GoTools_WINDOWS_INSTALL_PREFIX is defined in your root CMakeLists or cache
  set(CMAKE_INSTALL_LIBDIR ${GoTools_WINDOWS_INSTALL_PREFIX}/lib)
  set(CMAKE_INSTALL_INCLUDEDIR ${GoTools_WINDOWS_INSTALL_PREFIX}/include)
  set(CMAKE_INSTALL_BINDIR ${GoTools_WINDOWS_INSTALL_PREFIX}/bin)
  set(CMAKE_INSTALL_DATADIR ${GoTools_WINDOWS_INSTALL_PREFIX}/share)
ELSE(WIN32)
  # Linux
  include(GNUInstallDirs)
ENDIF(WIN32)

# 2. Define Interface Include Directories for the Build Tree
target_include_directories(viewlib INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  # If viewlib relies on other internal headers, add them here
)

# 3. Export Targets to Build Tree
export(TARGETS viewlib FILE viewlibTargets.cmake)

# 4. Install Targets (Library and Executable)
# This handles both the library (viewlib) and the app (goview)
install(TARGETS viewlib goview
  EXPORT viewlibTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

# 5. Install Headers
# Standard headers
install(DIRECTORY include/GoTools/viewlib
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/GoTools
  FILES_MATCHING PATTERN "*.h"
  PATTERN ".svn" EXCLUDE
)

# Generated UI headers (from binary dir)
install(DIRECTORY ${viewlib_BINARY_DIR}/include/GoTools/viewlib/
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/GoTools/viewlib
  FILES_MATCHING PATTERN "ui_*_form.h"
  PATTERN ".svn" EXCLUDE
)

# 6. Install Data Files
install(DIRECTORY data/
  DESTINATION ${CMAKE_INSTALL_DATADIR}/GoTools/viewlib
  FILES_MATCHING PATTERN "*.g2" PATTERN "*.igs"
  PATTERN ".svn" EXCLUDE
)

# 7. Install Export File (for use by other projects)
install(EXPORT viewlibTargets
  FILE viewlibTargets.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/viewlib
)

# 8. Generate Version File
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/viewlibConfigVersion.cmake"
  # Assuming viewlib shares the GoTools version, otherwise change to ${viewlib_VERSION...}
  VERSION ${GoTools_VERSION_MAJOR}.${GoTools_VERSION_MINOR}.${GoTools_VERSION_PATCH}
  COMPATIBILITY SameMajorVersion
)

# 9. Generate Config File from Template
# Ensure you have a 'viewlibConfig.cmake.in' in your 'cmake/' folder
configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/viewlibConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/viewlibConfig.cmake"
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/viewlib
)

# 10. Install the Config Files
install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/viewlibConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/viewlibConfigVersion.cmake"
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/viewlib
)

# Optional stripping
SET(CPACK_STRIP_FILES ${CPACK_STRIP_FILES} libviewlib.so)

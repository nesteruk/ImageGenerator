cmake_minimum_required(VERSION 3.16)
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW) # use the BoostConfig.cmake that Boost installs
endif()
project(ImageGenerator CXX)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(Boost REQUIRED COMPONENTS program_options)

# Homebrew keeps libomp outside the default search path
if(APPLE AND NOT DEFINED OpenMP_ROOT)
  foreach(prefix /opt/homebrew/opt/libomp /usr/local/opt/libomp)
    if(EXISTS "${prefix}")
      set(OpenMP_ROOT "${prefix}")
      break()
    endif()
  endforeach()
endif()
find_package(OpenMP COMPONENTS CXX) # optional: without it the app runs on one thread

add_executable(ImageGenerator ImageGenerator.cpp ../include/lodepng/lodepng.cpp)
target_include_directories(ImageGenerator PRIVATE ../include/lodepng)
target_link_libraries(ImageGenerator PRIVATE Boost::headers Boost::program_options)
if(OpenMP_CXX_FOUND)
  target_link_libraries(ImageGenerator PRIVATE OpenMP::OpenMP_CXX)
endif()

# The desktop app; without Qt only the command line is built
if(APPLE AND EXISTS /opt/homebrew/opt/qtbase)
  list(APPEND CMAKE_PREFIX_PATH /opt/homebrew/opt/qtbase)
endif()
find_package(Qt6 QUIET COMPONENTS Widgets)
if(Qt6_FOUND)
  add_executable(ImageGeneratorApp MACOSX_BUNDLE WIN32
    app/main.cpp app/MainWindow.cpp app/SheetPage.cpp app/ImagePage.cpp app/SaveDialog.cpp app/ImageView.cpp app/Workers.cpp)
  set_target_properties(ImageGeneratorApp PROPERTIES
    AUTOMOC ON
    CXX_STANDARD 20
    OUTPUT_NAME "Image Generator"
    MACOSX_BUNDLE_BUNDLE_NAME "Image Generator"
    MACOSX_BUNDLE_GUI_IDENTIFIER "local.imagegenerator.app")
  target_link_libraries(ImageGeneratorApp PRIVATE Qt6::Widgets)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(ImageGeneratorApp PRIVATE OpenMP::OpenMP_CXX)
  endif()
else()
  message(STATUS "Qt 6 not found, so the desktop app is not built")
endif()

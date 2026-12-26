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

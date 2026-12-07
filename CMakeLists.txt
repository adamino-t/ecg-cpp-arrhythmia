cmake_minimum_required(VERSION 3.16)
project(ecg_cpp CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_OSX_DEPLOYMENT_TARGET "10.15")
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(MSVC)
  add_compile_options(/W4)
else()
  add_compile_options(-Wall -Wextra)
endif()

# Reusable WFDB reader (used by every later program in the project)
add_library(wfdb STATIC src/wfdb.cpp)
target_include_directories(wfdb PUBLIC include)

# Converter: MIT-BIH records -> CSV
add_executable(wfdb_to_csv src/wfdb_to_csv.cpp)
target_link_libraries(wfdb_to_csv PRIVATE wfdb)
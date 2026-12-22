cmake_minimum_required(VERSION 3.16)
project(ecg_cpp CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)  # build/compile_commands.json, for VS Code IntelliSense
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

# Eigen (header-only linear algebra, used for features and the classifier)
find_package(Eigen3 REQUIRED NO_MODULE)

# ECG pipeline: loading (RecordLoader), the model (ECGModel), the orchestrator (ECGAnalyzer), scoring
add_library(ecg STATIC
  src/record_loader.cpp
  src/ecg_model.cpp
  src/ecg_analyzer.cpp
  src/detection_scorer.cpp
  src/confusion_matrix.cpp
)
target_include_directories(ecg PUBLIC include)
target_link_libraries(ecg PUBLIC Eigen3::Eigen)

# Converter: MIT-BIH records -> CSV
add_executable(wfdb_to_csv src/wfdb_to_csv.cpp)
target_link_libraries(wfdb_to_csv PRIVATE wfdb)

# Batch run: train on DS1, test on DS2
add_executable(ecg_main src/main.cpp)
target_link_libraries(ecg_main PRIVATE ecg)

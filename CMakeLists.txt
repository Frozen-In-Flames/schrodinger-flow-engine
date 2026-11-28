cmake_minimum_required(VERSION 3.20)
project(schrodinger_flow_engine CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_library(sfe INTERFACE)
target_include_directories(sfe INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/cpp/include)

add_executable(sfe_demo cpp/src/main.cpp)
target_link_libraries(sfe_demo PRIVATE sfe)

add_executable(sfe_twin cpp/src/twin.cpp)

enable_testing()
add_executable(sfe_tests cpp/tests/tests.cpp)
target_link_libraries(sfe_tests PRIVATE sfe)
add_test(NAME sfe_tests COMMAND sfe_tests)

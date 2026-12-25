cmake_minimum_required(VERSION 3.14)
project(AnyAngleKeyIntervalAStar LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# AA-KIA* itself: no dependency beyond the C++17 standard library
add_library(aakia STATIC src/AAKeyIntervalGraph.cpp src/Funnel.cpp src/Dominance.cpp src/AAKIAStar.cpp)
target_include_directories(aakia PUBLIC src)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # std::sqrt compiles to a single instruction then
  target_compile_options(aakia PRIVATE -fno-math-errno)
endif()

add_executable(aakia_benchmark tools/aakia_benchmark.cpp tools/MovingAI.cpp)
target_link_libraries(aakia_benchmark PRIVATE aakia)

enable_testing()
add_executable(aakia_test test/aakia_test.cpp)
target_include_directories(aakia_test PRIVATE tools)
target_link_libraries(aakia_test PRIVATE aakia)
add_test(NAME aakia_test COMMAND aakia_test)
add_test(NAME example COMMAND aakia_benchmark --verify
         ${CMAKE_CURRENT_SOURCE_DIR}/examples/figure1.map ${CMAKE_CURRENT_SOURCE_DIR}/examples/figure1.map.scen)

# Project Configuration
cmake_minimum_required(VERSION 3.16)
project(Heat_Pump_Control LANGUAGES CXX)

include(CTest)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include_directories(include)

# Download Eigen
include(FetchContent)

FetchContent_Declare(
    eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
)

FetchContent_MakeAvailable(eigen)

# Download Google Test
include(FetchContent)

FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.15.2
)
FetchContent_MakeAvailable(googletest)

# Creating executables
# Linear Model Builder Application
add_executable(linear_model_builder
    src/linear_model_builder.cpp
)

target_link_libraries(linear_model_builder PRIVATE Eigen3::Eigen)

#Heat Pump Simulator Application
add_executable(heat_pump_simulator
    src/heat_pump_simulator.cpp
)

target_link_libraries(heat_pump_simulator PRIVATE Eigen3::Eigen)

target_compile_definitions(heat_pump_simulator
    PRIVATE HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
)

# Tests: Create Executable
add_executable(test_linear_model_builder
    tests/test_linear_model_builder.cpp
    src/linear_model_builder.cpp
)

target_link_libraries(test_linear_model_builder
    PRIVATE GTest::gtest_main Eigen3::Eigen
)

target_compile_definitions(test_linear_model_builder
    PRIVATE
        HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
        main=linear_model_builder_main
)

add_test(
    NAME test_linear_model_builder
    COMMAND test_linear_model_builder
)


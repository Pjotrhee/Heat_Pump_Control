# Project Configuration
cmake_minimum_required(VERSION 3.16)
project(Heat_Pump_Control LANGUAGES CXX)

include(CTest)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include_directories(include)

# Download Eigen without adding Eigen's own test targets to this project.
include(FetchContent)

set(PROJECT_BUILD_TESTING ${BUILD_TESTING})
set(BUILD_TESTING OFF)

FetchContent_Declare(
    eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
)

FetchContent_MakeAvailable(eigen)

set(BUILD_TESTING ${PROJECT_BUILD_TESTING})
unset(PROJECT_BUILD_TESTING)

# Heat pump simulator
add_executable(heat_pump_simulator
    src/heat_pump_simulator.cpp
)

target_link_libraries(heat_pump_simulator PRIVATE Eigen3::Eigen)

target_compile_definitions(heat_pump_simulator
    PRIVATE HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
)

# Project tests
if(BUILD_TESTING)
    FetchContent_Declare(
        googletest
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG v1.15.2
    )
    FetchContent_MakeAvailable(googletest)

    add_executable(test_heat_pump_model
        tests/test_heat_pump_model.cpp
        src/heat_pump_simulator.cpp
    )

    target_link_libraries(test_heat_pump_model
        PRIVATE GTest::gtest_main Eigen3::Eigen
    )

    target_compile_definitions(test_heat_pump_model
        PRIVATE
            HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
            main=heat_pump_simulator_main
    )

    add_test(
        NAME test_heat_pump_model
        COMMAND test_heat_pump_model
    )
endif()


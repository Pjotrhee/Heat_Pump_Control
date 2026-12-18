cmake_minimum_required(VERSION 3.16)
project(Heat_Pump_Control LANGUAGES CXX)

include(CTest)

# Keep dependencies self-contained and avoid requiring DLLs at runtime.
set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(FetchContent)

# Eigen's own tests are not needed for this project.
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

# Use an installed CasADi package when available; otherwise download it.
find_package(casadi CONFIG QUIET)

if(NOT casadi_FOUND)
    set(WITH_PYTHON OFF CACHE BOOL "" FORCE)
    set(WITH_PYTHON3 OFF CACHE BOOL "" FORCE)
    set(WITH_EXAMPLES OFF CACHE BOOL "" FORCE)

    FetchContent_Declare(
        casadi
        GIT_REPOSITORY https://github.com/casadi/casadi.git
        GIT_TAG 3.6.7
        GIT_SHALLOW TRUE
    )
    FetchContent_MakeAvailable(casadi)
endif()

# Use the static OSQP library so the executable does not need a DLL.
set(OSQP_BUILD_SHARED_LIB OFF CACHE BOOL "" FORCE)
set(OSQP_BUILD_STATIC_LIB ON CACHE BOOL "" FORCE)
set(OSQP_BUILD_DEMO_EXE OFF CACHE BOOL "" FORCE)

FetchContent_Declare(
    osqp
    GIT_REPOSITORY https://github.com/osqp/osqp.git
    GIT_TAG v0.6.3
)
FetchContent_MakeAvailable(osqp)

# OsqpEigen expects OSQP's generated CMake package configuration.
set(OSQP_EIGEN_OSQP_TARGET_TO_LINK osqpstatic)
set(osqp_DIR "${osqp_BINARY_DIR}")

FetchContent_Declare(
    osqp-eigen
    GIT_REPOSITORY https://github.com/robotology/osqp-eigen.git
    GIT_TAG v0.10.2
)
FetchContent_MakeAvailable(osqp-eigen)

# Heat pump simulator
add_executable(heat_pump_simulator
    src/heat_pump_simulator.cpp
)

target_link_libraries(heat_pump_simulator
    PRIVATE Eigen3::Eigen OsqpEigen::OsqpEigen casadi
)

target_include_directories(heat_pump_simulator
    PRIVATE include
)

target_compile_definitions(heat_pump_simulator
    PRIVATE HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
)

if(TARGET casadi AND WIN32)
    add_custom_command(TARGET heat_pump_simulator POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:casadi>
            $<TARGET_FILE_DIR:heat_pump_simulator>
    )
endif()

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
        PRIVATE GTest::gtest_main Eigen3::Eigen OsqpEigen::OsqpEigen casadi
    )

    target_include_directories(test_heat_pump_model
        PRIVATE include
    )

    target_compile_definitions(test_heat_pump_model
        PRIVATE
            HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
            main=heat_pump_simulator_main
    )

    if(TARGET casadi AND WIN32)
        add_custom_command(TARGET test_heat_pump_model POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:casadi>
                $<TARGET_FILE_DIR:test_heat_pump_model>
        )
    endif()

    add_test(
        NAME test_heat_pump_model
        COMMAND test_heat_pump_model
    )
endif()


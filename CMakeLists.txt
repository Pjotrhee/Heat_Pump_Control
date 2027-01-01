
cmake_minimum_required(VERSION 3.18)

project(Heat_Pump_Control LANGUAGES CXX)

include(CTest)
include(FetchContent)

# ============================================================
# GENERAL CONFIGURATION
# ============================================================

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Prefer static libraries.
set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)

# Explicitly enable testing for this project.
set(BUILD_TESTING ON CACHE BOOL "Build project tests" FORCE)

# Remember project testing state.
set(PROJECT_BUILD_TESTING ${BUILD_TESTING})

# Disable dependency tests without changing the cache.
set(BUILD_TESTING OFF)


# ============================================================
# EIGEN 3.4.0
# ============================================================

FetchContent_Declare(
    eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
)

FetchContent_MakeAvailable(eigen)


# ============================================================
# OSQP 1.0.0
# ============================================================

set(OSQP_BUILD_SHARED_LIB OFF CACHE BOOL "" FORCE)
set(OSQP_BUILD_STATIC_LIB ON CACHE BOOL "" FORCE)
set(OSQP_BUILD_DEMO_EXE OFF CACHE BOOL "" FORCE)
set(OSQP_BUILD_UNITTESTS OFF CACHE BOOL "" FORCE)
set(OSQP_CODEGEN OFF CACHE BOOL "" FORCE)
set(OSQP_ALGEBRA_BACKEND "builtin" CACHE STRING "" FORCE)

FetchContent_Declare(
    osqp
    GIT_REPOSITORY https://github.com/osqp/osqp.git
    GIT_TAG v1.0.0
)

FetchContent_MakeAvailable(osqp)

# Create a namespaced alias for the actual OSQP target.
if(NOT TARGET osqp::osqpstatic)
    if(NOT TARGET osqpstatic)
        message(FATAL_ERROR "OSQP static target is missing.")
    endif()

    add_library(osqp::osqpstatic ALIAS osqpstatic)
endif()

# OSQP 1.0 API compatibility.
set(OSQP_IS_V1 TRUE)
set(OSQP_IS_V1_FINAL TRUE)

# Create a lightweight package configuration.
# OSQP's actual target is already defined in this project.
set(OSQP_LOCAL_PACKAGE_DIR "${CMAKE_BINARY_DIR}/osqp-local-package")

file(MAKE_DIRECTORY "${OSQP_LOCAL_PACKAGE_DIR}")

file(WRITE
    "${OSQP_LOCAL_PACKAGE_DIR}/osqp-config.cmake"
    "# OSQP build-tree package.\n"
)

set(osqp_DIR "${OSQP_LOCAL_PACKAGE_DIR}" CACHE PATH "" FORCE)

message(STATUS "OSQP static target ready for OsqpEigen.")


# ============================================================
# OsqpEigen 0.10.2
# ============================================================

set(OSQP_EIGEN_OSQP_TARGET_TO_LINK osqp::osqpstatic)

FetchContent_Declare(
    osqp-eigen
    GIT_REPOSITORY https://github.com/robotology/osqp-eigen.git
    GIT_TAG v0.10.2
)

FetchContent_MakeAvailable(osqp-eigen)

if(NOT TARGET OsqpEigen::OsqpEigen)
    message(FATAL_ERROR "OsqpEigen target was not created.")
endif()

message(STATUS "OsqpEigen configured successfully.")


# ============================================================
# RESTORE PROJECT TESTING
# ============================================================

set(BUILD_TESTING ${PROJECT_BUILD_TESTING})


# ============================================================
# HEAT PUMP SIMULATOR
# ============================================================

add_executable(heat_pump_simulator
    src/heat_pump_simulator.cpp
    src/home_simulator.cpp
)

target_link_libraries(heat_pump_simulator
    PRIVATE
        Eigen3::Eigen
        OsqpEigen::OsqpEigen
)

target_include_directories(heat_pump_simulator
    PRIVATE
        include
)

target_compile_definitions(heat_pump_simulator
    PRIVATE
        HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
)


# ============================================================
# GOOGLE TEST
# ============================================================

if(BUILD_TESTING)

    message(STATUS "Configuring Heat Pump Control tests.")

    # Disable GoogleTest's own tests.
    set(BUILD_TESTING OFF)

    FetchContent_Declare(
        googletest
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG v1.15.2
    )

    FetchContent_MakeAvailable(googletest)

    # Restore project testing.
    set(BUILD_TESTING ${PROJECT_BUILD_TESTING})

    # Build project test executable.
    add_executable(test_heat_pump_model
        tests/test_heat_pump_model.cpp
        src/heat_pump_simulator.cpp
    )

    target_link_libraries(test_heat_pump_model
        PRIVATE
            GTest::gtest_main
            Eigen3::Eigen
            OsqpEigen::OsqpEigen
    )

    target_include_directories(test_heat_pump_model
        PRIVATE
            include
    )

    target_compile_definitions(test_heat_pump_model
        PRIVATE
            HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
            main=heat_pump_simulator_main
    )

    # Register the test executable with CTest.
    add_test(
        NAME test_heat_pump_model
        COMMAND test_heat_pump_model
    )

    add_executable(test_home_model
        tests/test_home_model.cpp
        src/home_simulator.cpp
    )

    target_link_libraries(test_home_model
        PRIVATE
            GTest::gtest_main
            Eigen3::Eigen
    )

    target_include_directories(test_home_model
        PRIVATE
            include
    )

    add_test(
        NAME test_home_model
        COMMAND test_home_model
    )

    message(STATUS "Heat Pump Control tests registered.")

endif()


# ============================================================
# FINISHED
# ============================================================

message(STATUS "Heat Pump Control configuration completed.")
message(STATUS "Project testing enabled: ${BUILD_TESTING}")

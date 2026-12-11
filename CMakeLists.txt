
cmake_minimum_required(VERSION 3.16)

# Name of your project
project(Heat_Pump_Control LANGUAGES CXX)

include(CTest)

# Use C++17
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find Eigen3
find_path(Eigen3_INCLUDE_DIR
    NAMES Eigen/Core
    HINTS
        "$ENV{Eigen3_ROOT}"
        "$ENV{EIGEN3_ROOT}"
        "$ENV{EIGEN3_INCLUDE_DIR}"
)

if(NOT Eigen3_INCLUDE_DIR)
    message(FATAL_ERROR
        "Eigen3 not found. Set Eigen3_INCLUDE_DIR or Eigen3_ROOT."
    )
endif()

add_library(Eigen3::Eigen INTERFACE IMPORTED)

set_target_properties(Eigen3::Eigen PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${Eigen3_INCLUDE_DIR}"
)

# Add sources files and create executable
add_executable(linear_model_builder
    src/linear_model_builder.cpp
)

target_link_libraries(linear_model_builder
    PRIVATE Eigen3::Eigen
)

set(LINEAR_MODEL_FILE "${CMAKE_SOURCE_DIR}/data/linear_model.csv")

add_custom_command(
    OUTPUT "${LINEAR_MODEL_FILE}"
    COMMAND linear_model_builder "${LINEAR_MODEL_FILE}"
    DEPENDS linear_model_builder
    VERBATIM
)

add_custom_target(generate_linear_model
    DEPENDS "${LINEAR_MODEL_FILE}"
)

add_executable(heat_pump_simulator
    src/heat_pump_simulator.cpp
)

target_link_libraries(heat_pump_simulator
    PRIVATE Eigen3::Eigen
)

add_dependencies(heat_pump_simulator generate_linear_model)

target_compile_definitions(heat_pump_simulator
    PRIVATE HEAT_PUMP_PROJECT_ROOT="${CMAKE_SOURCE_DIR}"
)

if(BUILD_TESTING)
    include(FetchContent)

    FetchContent_Declare(
        googletest
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG v1.15.2
    )
    FetchContent_MakeAvailable(googletest)

    add_executable(test_linear_model_builder
        tests/test_linear_model_builder.cpp
    )

    target_include_directories(test_linear_model_builder
        PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src"
    )

    target_link_libraries(test_linear_model_builder
        PRIVATE Eigen3::Eigen
        PRIVATE GTest::gtest_main
    )

    target_compile_definitions(test_linear_model_builder
        PRIVATE main=linear_model_builder_main
    )

    add_test(
        NAME test_linear_model_builder
        COMMAND test_linear_model_builder
    )
endif()

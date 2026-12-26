cmake_minimum_required(VERSION 3.20)
project(SYNCHRO VERSION 0.5.0 LANGUAGES CXX)

set(CMAKE_CXX_EXTENSIONS OFF)
option(SYNCHRO_BUILD_GRAPHICS "Build the Raylib workstation and original smoke test" OFF)
include(CTest)

function(synchro_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /permissive-)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
    endif()
endfunction()

add_library(synchro_core STATIC
    src/math/vec3.cpp
    src/physics/units.cpp
    src/physics/particle.cpp
    src/physics/field.cpp
    src/simulation/integrator.cpp
    src/simulation/simulation.cpp
)
target_include_directories(synchro_core PUBLIC include PRIVATE src)
target_compile_features(synchro_core PUBLIC cxx_std_20)
synchro_warnings(synchro_core)

add_executable(paired_motion EXCLUDE_FROM_ALL examples/paired_motion.cpp)
target_link_libraries(paired_motion PRIVATE synchro_core)
synchro_warnings(paired_motion)

add_library(synchro_validation STATIC validation/experiment.cpp)
target_include_directories(synchro_validation PUBLIC validation)
target_link_libraries(synchro_validation PUBLIC synchro_core)
synchro_warnings(synchro_validation)

add_executable(synchro_benchmark validation/main.cpp)
target_link_libraries(synchro_benchmark PRIVATE synchro_validation)
synchro_warnings(synchro_benchmark)

if(BUILD_TESTING)
    foreach(suite IN ITEMS vec3 units particle field integrator orbit simulation)
        add_executable(${suite}_tests tests/${suite}_tests.cpp)
        target_link_libraries(${suite}_tests PRIVATE synchro_core)
        synchro_warnings(${suite}_tests)
        add_test(NAME ${suite} COMMAND ${suite}_tests)
    endforeach()
    add_executable(validation_tests tests/validation_tests.cpp)
    target_link_libraries(validation_tests PRIVATE synchro_validation)
    synchro_warnings(validation_tests)
    add_test(NAME validation COMMAND validation_tests)
endif()

if(SYNCHRO_BUILD_GRAPHICS)
    find_package(raylib CONFIG REQUIRED)
    add_executable(synchro_viewer
        viewer/main.cpp
        viewer/experiment.cpp
        viewer/scene.cpp
        viewer/interface.cpp
        viewer/dashboard.cpp
    )
    target_link_libraries(synchro_viewer PRIVATE synchro_core raylib)
    synchro_warnings(synchro_viewer)

    if(BUILD_TESTING)
        add_executable(viewer_tests tests/viewer_tests.cpp viewer/experiment.cpp)
        target_include_directories(viewer_tests PRIVATE viewer)
        target_link_libraries(viewer_tests PRIVATE synchro_core)
        synchro_warnings(viewer_tests)
        add_test(NAME viewer COMMAND viewer_tests)
    endif()

    add_executable(synchro_graphics main.cpp)
    target_compile_features(synchro_graphics PRIVATE cxx_std_20)
    target_link_libraries(synchro_graphics PRIVATE raylib)
    synchro_warnings(synchro_graphics)
endif()

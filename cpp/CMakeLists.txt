cmake_minimum_required(VERSION 3.20)

project(pophwe VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(GNUInstallDirs)
include(CTest)

find_package(ZLIB REQUIRED)
set(POPHWE_PLOT_PYTHON "" CACHE FILEPATH
    "Python interpreter with pandas/matplotlib/scipy for the optional plotting seam test")

add_library(pophwe_core STATIC src/core.cpp)
target_include_directories(pophwe_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

add_library(pophwe_io STATIC src/io.cpp)
target_link_libraries(pophwe_io PUBLIC pophwe_core)

add_library(pophwe_ingest STATIC src/ingest.cpp)
target_link_libraries(pophwe_ingest PUBLIC pophwe_core pophwe_io PRIVATE ZLIB::ZLIB)

add_executable(pophwe apps/pophwe.cpp)
target_link_libraries(pophwe PRIVATE pophwe_core pophwe_io pophwe_ingest)

function(pophwe_set_build_options target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /permissive-)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        # Keep floating-point evaluation deterministic across optimization levels.
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
    endif()
endfunction()

pophwe_set_build_options(pophwe_core)
pophwe_set_build_options(pophwe_io)
pophwe_set_build_options(pophwe_ingest)
pophwe_set_build_options(pophwe)

install(TARGETS pophwe RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

if(BUILD_TESTING)
    add_executable(test_core tests/test_core.cpp)
    target_link_libraries(test_core PRIVATE pophwe_core)
    add_test(NAME core COMMAND test_core)
    pophwe_set_build_options(test_core)

    add_executable(test_io tests/test_io.cpp)
    target_link_libraries(test_io PRIVATE pophwe_core pophwe_io)
    add_test(NAME io_hwe COMMAND test_io)
    set_tests_properties(io_hwe PROPERTIES WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    pophwe_set_build_options(test_io)

    add_executable(test_ingest tests/test_ingest.cpp)
    target_link_libraries(test_ingest PRIVATE pophwe_core pophwe_io pophwe_ingest ZLIB::ZLIB)
    add_test(NAME ingest COMMAND test_ingest)
    set_tests_properties(ingest PROPERTIES WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    pophwe_set_build_options(test_ingest)

    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME cli_verification
                 COMMAND Python3::Interpreter "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_cli.py"
                         $<TARGET_FILE:pophwe>)
        if(POPHWE_PLOT_PYTHON)
            set_tests_properties(cli_verification PROPERTIES
                                 ENVIRONMENT "POPHWE_PLOT_PYTHON=${POPHWE_PLOT_PYTHON}")
        endif()
    endif()
endif()

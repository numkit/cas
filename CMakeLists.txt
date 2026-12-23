cmake_minimum_required(VERSION 3.21)

project(numkit_cas VERSION 0.10.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(NKCAS_BUILD_TESTS "Build the numkit-cas test suite" ON)
option(NUMKIT_BUILD_TESTS "Build GoogleTest suite" OFF)
option(NUMKIT_BUILD_C_TESTS "Build standalone C-ABI GoogleTest suite" OFF)

include(FetchContent)

if(NOT TARGET numkit_value)
    find_package(numkitSdk QUIET CONFIG)
endif()

if(NOT TARGET numkit_value)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../value/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../value" _deps/engine_value)
    else()
        FetchContent_Declare(
            numkit_value
            GIT_REPOSITORY https://github.com/numkit/value.git
            GIT_TAG main
        )
        FetchContent_MakeAvailable(numkit_value)
    endif()
endif()

if(NOT TARGET numkit_sys)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../sys/CMakeLists.txt")
        add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../sys" _deps/engine_sys)
    else()
        FetchContent_Declare(
            numkit_sys
            GIT_REPOSITORY https://github.com/numkit/sys.git
            GIT_TAG main
        )
        FetchContent_MakeAvailable(numkit_sys)
    endif()
endif()

if(NOT TARGET keel::bignum)
    find_package(keel_bignum QUIET CONFIG)
    if(TARGET keel::keel_bignum AND NOT TARGET keel::bignum)
        add_library(keel::bignum ALIAS keel::keel_bignum)
    endif()
endif()
if(NOT TARGET keel::bignum)
    set(KEEL_BIGNUM_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../../../keelcpp/bignum/CMakeLists.txt" AND NOT DEFINED FETCHCONTENT_SOURCE_DIR_KEEL_BIGNUM)
        set(FETCHCONTENT_SOURCE_DIR_KEEL_BIGNUM "${CMAKE_CURRENT_SOURCE_DIR}/../../../keelcpp/bignum" CACHE PATH "Local keel_bignum checkout")
    endif()
    FetchContent_Declare(
        keel_bignum
        GIT_REPOSITORY https://github.com/keelcpp/bignum.git
        GIT_TAG        9bffd0c024ce9a51736797e23cd6f8abf6c29578
    )
    FetchContent_MakeAvailable(keel_bignum)
endif()

if(NOT EMSCRIPTEN AND NOT NUMKIT_STATIC_PLUGINS AND NOT TARGET numkit_value_c AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../value/src/c_api.cpp")
    add_library(numkit_value_c SHARED "${CMAKE_CURRENT_SOURCE_DIR}/../value/src/c_api.cpp")
    add_library(numkit::value_c ALIAS numkit_value_c)
    target_compile_definitions(numkit_value_c PRIVATE NUMKIT_VALUE_C_BUILD=1)
    target_link_libraries(numkit_value_c PUBLIC numkit_value)
endif()

if(NOT TARGET stem::cas)
    find_package(stem_cas QUIET CONFIG)
    if(TARGET stem::stem_cas AND NOT TARGET stem::cas)
        add_library(stem::cas ALIAS stem::stem_cas)
    endif()
endif()
if(NOT TARGET stem::cas)
    set(STEM_CAS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    if(NOT DEFINED FETCHCONTENT_SOURCE_DIR_STEM_CAS)
        if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../../../stemcpp/cas/CMakeLists.txt")
            set(FETCHCONTENT_SOURCE_DIR_STEM_CAS "${CMAKE_CURRENT_SOURCE_DIR}/../../../stemcpp/cas" CACHE PATH "Local stem_cas checkout")
        elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../../stemcpp/cas/CMakeLists.txt")
            set(FETCHCONTENT_SOURCE_DIR_STEM_CAS "${CMAKE_CURRENT_SOURCE_DIR}/../../stemcpp/cas" CACHE PATH "Local stem_cas checkout")
        endif()
    endif()
    FetchContent_Declare(
        stem_cas
        GIT_REPOSITORY https://github.com/stemcpp/cas.git
        GIT_TAG        42536bdd3fb906ea45a8ba1488317fbd28990e82
    )
    FetchContent_MakeAvailable(stem_cas)
endif()

add_subdirectory(src)
if(NOT EMSCRIPTEN AND NOT NUMKIT_STATIC_PLUGINS)
    add_subdirectory(apps)
    add_subdirectory(examples)
endif()

if(NKCAS_BUILD_TESTS OR NUMKIT_BUILD_TESTS OR NUMKIT_BUILD_C_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

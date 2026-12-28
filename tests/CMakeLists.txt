if(NOT TARGET GTest::gtest_main)
    include(FetchContent)
    FetchContent_Declare(
        googletest
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG v1.14.0
    )
    set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)
endif()

if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR AND (NKCAS_BUILD_TESTS OR NUMKIT_BUILD_TESTS))
    set(_cas_saved_bt ${NUMKIT_BUILD_TESTS})
    set(NUMKIT_BUILD_CLI OFF CACHE BOOL "" FORCE)
    set(NUMKIT_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    foreach(_cas_tdep engine m_lang math str io)
        if(NOT TARGET numkit_${_cas_tdep})
            if(EXISTS "${PROJECT_SOURCE_DIR}/../${_cas_tdep}/CMakeLists.txt")
                add_subdirectory("${PROJECT_SOURCE_DIR}/../${_cas_tdep}" "${CMAKE_BINARY_DIR}/_deps/numkit_${_cas_tdep}")
            else()
                FetchContent_Declare(
                    numkit_${_cas_tdep}
                    GIT_REPOSITORY https://github.com/numkit/${_cas_tdep}.git
                    GIT_TAG main
                )
                FetchContent_MakeAvailable(numkit_${_cas_tdep})
            endif()
        endif()
    endforeach()
    set(NUMKIT_BUILD_TESTS ${_cas_saved_bt} CACHE BOOL "" FORCE)
endif()

if(TARGET numkit_cas AND TARGET numkit_engine AND TARGET numkit_m_lang
   AND TARGET numkit_math AND TARGET numkit_str AND TARGET numkit_io
   AND NOT TARGET numkit_cas_test)
    add_executable(numkit_cas_test
        cas_plugin_test.cpp
        cpp_api_test.cpp
    )
    target_include_directories(numkit_cas_test PRIVATE
        ${PROJECT_SOURCE_DIR}
        ${PROJECT_SOURCE_DIR}/include
        ${PROJECT_SOURCE_DIR}/src
        ${PROJECT_SOURCE_DIR}/tests
    )
    target_link_libraries(numkit_cas_test PRIVATE
        numkit_cas
        numkit_engine
        numkit_m_lang
        numkit_math
        numkit_str
        numkit_io
        GTest::gtest_main
    )
    if(MSVC)
        target_compile_options(numkit_cas_test PRIVATE /W3 /MP /bigobj)
    endif()
    add_test(NAME numkit_cas_test COMMAND numkit_cas_test)
endif()

if(TARGET numkit_cas)
    add_executable(numkit_cas_c_test
        c_api/cas_c_api.cpp
    )
    target_link_libraries(numkit_cas_c_test PRIVATE numkit_cas GTest::gtest_main)
    add_test(NAME numkit_cas_c_test COMMAND numkit_cas_c_test)
endif()

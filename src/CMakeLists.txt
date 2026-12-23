if(TARGET numkit_value AND TARGET numkit_sys)
    set(CAS_SOURCES
        sym_bridge.cpp
        sym_class.cpp
        sym_create_assume.cpp
        sym_algebra.cpp
        sym_calculus_series.cpp
        sym_solve_ode_trans.cpp
        sym_linalg_vec_geom.cpp
        module.cpp
        c_api.cpp
    )

    if(EMSCRIPTEN OR NUMKIT_STATIC_PLUGINS)
        list(REMOVE_ITEM CAS_SOURCES c_api.cpp)
        add_library(numkit_cas STATIC ${CAS_SOURCES})
        add_library(numkit::cas ALIAS numkit_cas)
        target_compile_definitions(numkit_cas
            PUBLIC NUMKIT_CAS_STATIC=1
            PRIVATE NUMKIT_PLUGIN_BUILD=1 NUMKIT_STATIC_PLUGIN=1
        )
        target_include_directories(numkit_cas
            PUBLIC
                $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
                $<INSTALL_INTERFACE:include>
            PRIVATE
                ${PROJECT_SOURCE_DIR}/src
        )
        target_link_libraries(numkit_cas PUBLIC numkit_value numkit_sys stem::cas)
    else()
        add_library(numkit_cas SHARED ${CAS_SOURCES})
        add_library(numkit::cas ALIAS numkit_cas)
        target_compile_definitions(numkit_cas PRIVATE NUMKIT_PLUGIN_BUILD=1)
        target_include_directories(numkit_cas
            PUBLIC
                $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
                $<INSTALL_INTERFACE:include>
            PRIVATE
                ${PROJECT_SOURCE_DIR}/src
        )
        target_link_libraries(numkit_cas PUBLIC numkit_value numkit_sys numkit_value_c stem::cas)
    endif()
    target_compile_features(numkit_cas PUBLIC cxx_std_20)

    if(APPLE)
        set_target_properties(numkit_cas PROPERTIES
            BUILD_RPATH "@loader_path;@loader_path/..;@loader_path/../../lib;@loader_path/../../../lib"
            INSTALL_RPATH "@loader_path;@loader_path/../lib;@loader_path/../../lib"
        )
    elseif(UNIX)
        set_target_properties(numkit_cas PROPERTIES
            BUILD_RPATH "$ORIGIN;$ORIGIN/..;$ORIGIN/../../lib;$ORIGIN/../../../lib"
            INSTALL_RPATH "$ORIGIN;$ORIGIN/../lib;$ORIGIN/../../lib;$ORIGIN/../../lib64"
        )
    endif()

    if(MSVC)
        target_compile_options(numkit_cas PRIVATE /W4 /MP /bigobj)
    else()
        target_compile_options(numkit_cas PRIVATE -Wall -Wextra -fPIC)
    endif()
else()
    add_library(numkit_cas INTERFACE)
    add_library(numkit::cas ALIAS numkit_cas)
    target_include_directories(numkit_cas
        INTERFACE ${PROJECT_SOURCE_DIR}/include
    )
    target_link_libraries(numkit_cas INTERFACE stem::cas)
endif()

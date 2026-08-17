cmake_minimum_required(VERSION 3.15)

project(AC_Performance
    VERSION 1.0
    LANGUAGES CXX
)

# ------------------------------------------------------------------
# Dependencies
# ------------------------------------------------------------------
find_package(OpenMP REQUIRED)

# ------------------------------------------------------------------
# Define custom build type
# ------------------------------------------------------------------
set(CMAKE_CONFIGURATION_TYPES
    Debug
    Release
    RelWithDebInfo
    RelWithDbgOpt
    CACHE STRING "" FORCE
)

if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()
## required default vars for new config 'RelWithDbgOpt'
set(CMAKE_CXX_FLAGS_RELWITHDBGOPT "${CMAKE_CXX_FLAGS_RELEASE}")
set(CMAKE_EXE_LINKER_FLAGS_RELWITHDBGOPT "${CMAKE_EXE_LINKER_FLAGS_RELEASE}")



# ------------------------------------------------------------------
# Target
# ------------------------------------------------------------------
add_executable(WildAC
    WildAC.cpp
    AhoCorasickAmbiguous.cpp
    AhoCorasickAmbiguous.h
)

target_compile_features(WildAC
    PRIVATE cxx_std_20
)

target_link_libraries(WildAC
    PRIVATE OpenMP::OpenMP_CXX
)

# same as WildAC, but additionally writes a mapping report (peptide/protein/index)
add_executable(WildAC-with-mapping
    WildAC-with-mapping.cpp
    AhoCorasickAmbiguous.cpp
    AhoCorasickAmbiguous.h
)

target_compile_features(WildAC-with-mapping
    PRIVATE cxx_std_20
)

target_link_libraries(WildAC-with-mapping
    PRIVATE OpenMP::OpenMP_CXX
)

# ------------------------------------------------------------------
# Compiler flags (GCC / Clang)
# ------------------------------------------------------------------
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")

    foreach(_target WildAC WildAC-with-mapping)
        # Release
        target_compile_options(${_target} PRIVATE
            $<$<CONFIG:Release>:
                -O3
                -march=native
                -mtune=native
            >
        )

        # RelWithDbgOpt
        target_compile_options(${_target} PRIVATE
            $<$<CONFIG:RelWithDbgOpt>:
                -O3
                -march=native
                -mtune=native
                -ggdb
                -g3
                -fno-omit-frame-pointer
            >
        )
    endforeach()
endif()

# ------------------------------------------------------------------
# Unit Test
# ------------------------------------------------------------------
enable_testing()
add_executable(AhoCorasickAmbiguous_test
    test/doctest.h
    test/AhoCorasickAmbiguous_test.cpp
    AhoCorasickAmbiguous.cpp
    AhoCorasickAmbiguous.h
)

target_compile_features(AhoCorasickAmbiguous_test
    PRIVATE cxx_std_20
)

target_link_libraries(AhoCorasickAmbiguous_test
    PRIVATE OpenMP::OpenMP_CXX
)

add_test(NAME AhoCorasickAmbiguous_test COMMAND AhoCorasickAmbiguous_test)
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
add_executable(AC_Standalone
    AC_Standalone.cpp
    AhoCorasickAmbiguous.cpp
    AhoCorasickAmbiguous.h
)

target_compile_features(AC_Standalone
    PRIVATE cxx_std_20
)

target_link_libraries(AC_Standalone
    PRIVATE OpenMP::OpenMP_CXX
)

# ------------------------------------------------------------------
# Compiler flags (GCC / Clang)
# ------------------------------------------------------------------
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")

    # Release
    target_compile_options(AC_Standalone PRIVATE
        $<$<CONFIG:Release>:
            -O3
            -march=native
            -mtune=native
        >
    )

    # RelWithDbgOpt
    target_compile_options(AC_Standalone PRIVATE
        $<$<CONFIG:RelWithDbgOpt>:
            -O3
            -march=native
            -mtune=native
            -ggdb
            -g3
            -fno-omit-frame-pointer
        >
    )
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
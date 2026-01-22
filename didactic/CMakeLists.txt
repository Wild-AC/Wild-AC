cmake_minimum_required(VERSION 3.15)

project(AC_Didactic
    VERSION 1.0
    LANGUAGES CXX
)

find_package(OpenMP REQUIRED)

enable_testing()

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

add_executable(AhoCorasickAmbiuous_test
    test/doctest.h
    test/AhoCorasickAmbiuous_test.cpp
    AhoCorasickAmbiguous.cpp
    AhoCorasickAmbiguous.h
)

target_compile_features(AhoCorasickAmbiuous_test
    PRIVATE cxx_std_20
)

target_link_libraries(AhoCorasickAmbiuous_test
    PRIVATE OpenMP::OpenMP_CXX
)

add_test(NAME AhoCorasickAmbiuous_test COMMAND AhoCorasickAmbiuous_test)
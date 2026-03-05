cmake_minimum_required(VERSION 3.15)

project(AC_Didactic
    VERSION 1.0
    LANGUAGES CXX
)
find_package(OpenMP REQUIRED)

add_executable(WildAC
    AC_Standalone.cpp
    AhoCorasickAmbiguous.cpp
    AhoCorasickAmbiguous.h
)

target_compile_features(WildAC
    PRIVATE cxx_std_20
)

target_link_libraries(WildAC
    PRIVATE OpenMP::OpenMP_CXX
)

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
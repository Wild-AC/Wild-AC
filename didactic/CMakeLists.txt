cmake_minimum_required(VERSION 3.15)

project(AC_Didactic
    VERSION 1.0
    LANGUAGES CXX
)

find_package(OpenMP REQUIRED)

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
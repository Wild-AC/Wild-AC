# Makefile for building AC_Standalone

CXX := g++
CXXFLAGS := -O3 -march=native -mtune=native -std=c++17 -fopenmp

TARGET := AC_Standalone
SRCS := AC_Standalone.cpp AhoCorasickAmbiguous.cpp

.PHONY: all clean

all: $(TARGET) AC_Standalone_perf

$(TARGET): $(SRCS)
	$(CXX) $(CXXFLAGS) $(SRCS) -o $(TARGET)


AC_Standalone_perf: $(SRCS)
	$(CXX) $(CXXFLAGS) -Og -ggdb -g3 -fno-omit-frame-pointer $(SRCS) -o AC_Standalone_perf


clean:
	rm -f $(TARGET)

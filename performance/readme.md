# Build Configuration Usage

This project defines a custom CMake build configuration named **`RelWithDbgOpt`**, intended for scenarios where high-performance optimizations are required **without sacrificing debuggability**.

## Available Build Types

- **Debug**  
  No optimization, full debug symbols.

- **Release**  
  Aggressive optimization for performance (march=native, O3).

- **RelWithDebInfo** (CMake default)  
  Moderate optimization with debug symbols.

- **RelWithDbgOpt** (custom)  
  High-performance optimization **plus** enhanced debug and profiling support meant for Linux Perf tools.

## Usage

### Single-configuration generators (Ninja, Makefiles)

Release is the default build:
```bash
cmake -S . -B build 
cmake --build build
```

Configure the build with an explicitly desired build type, e.g.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDbgOpt
cmake --build build
```


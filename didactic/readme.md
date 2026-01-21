# Build Configuration Usage

## Usage

### Single-configuration generators (Ninja, Makefiles)

Release is the default build:
```bash
cmake -S . -B build 
cmake --build build
```

Configure the build with an explicitly desired build type, e.g.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build
```


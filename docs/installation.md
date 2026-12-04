# Installation

## From PyPI

```bash
pip install edgefem==1.1.1
```

Version 1.1.1 ships wheels for CPython 3.9-3.13 on Linux x86_64
(glibc 2.27+) and on macOS 14+ (arm64 and x86_64). The wheels use Eigen's
SparseLU for direct solves, so they carry no GPL code. On other platforms
pip builds from the sdist, which needs CMake, Eigen 3.4+ and a C++20
compiler. Mesh generation uses the `gmsh` Python package, which pip installs
as a dependency.

Version 1.0.0 (February 2026) predates the port, PML, far-field and
Touchstone fixes listed in the [changelog](https://github.com/jman4162/EdgeFEM/blob/main/CHANGELOG.md);
pin 1.1.0 or later.

## From source

Build from source for development, for SuiteSparse UMFPACK
(`-DEDGEFEM_USE_SUITESPARSE=ON`, GPL), or for the C++ library alone.

## Prerequisites

### macOS (Apple Silicon & Intel)

```bash
# Install Xcode Command Line Tools
xcode-select --install

# Install dependencies via Homebrew
brew install cmake ninja eigen gmsh
```

### Linux (Ubuntu/Debian)

```bash
sudo apt update
sudo apt install cmake ninja-build libeigen3-dev gmsh python3-dev
```

### Linux (Fedora/RHEL)

```bash
sudo dnf install cmake ninja-build eigen3-devel gmsh python3-devel
```

### Windows

1. Install [Visual Studio 2022](https://visualstudio.microsoft.com/) with C++ workload
2. Install [CMake](https://cmake.org/download/) (3.20+)
3. Install [vcpkg](https://vcpkg.io/) and use it to install Eigen3
4. Install [Gmsh](https://gmsh.info/) and add to PATH

## Building from Source

### Basic Build (C++ only)

```bash
git clone https://github.com/jman4162/EdgeFEM.git
cd EdgeFEM

# Configure and build
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

### With Python SDK

```bash
cmake -S . -B build -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DEDGEFEM_PYTHON=ON

cmake --build build -j
```

The Python module will be built as `build/python/pyedgefem.cpython-*.so`.

### Verify Installation

```bash
# Run tests
ctest --test-dir build -j

# Test Python bindings
python3 -c "import sys; sys.path.insert(0, 'build/python'); import pyedgefem as em; print('OK')"
```

## Python Environment Setup

For development, we recommend using a virtual environment:

```bash
# Create virtual environment
python3 -m venv venv
source venv/bin/activate  # Linux/macOS
# or: venv\Scripts\activate  # Windows

# Install Python dependencies
pip install numpy matplotlib

# Optional: for interactive 3D plots
pip install plotly

# Add EdgeFEM to Python path (development)
export PYTHONPATH="$PWD/build/python:$PWD/python:$PYTHONPATH"
```

## CMake Options

| Option | Default | Description |
|--------|---------|-------------|
| `EDGEFEM_BUILD_SCALAR` | ON | Build scalar Helmholtz solver |
| `EDGEFEM_BUILD_VECTOR` | ON | Build Maxwell vector solver |
| `EDGEFEM_PYTHON` | OFF | Build Python bindings (pybind11) |
| `CMAKE_BUILD_TYPE` | Release | Build type (Release/Debug/RelWithDebInfo) |

Example with all options:

```bash
cmake -S . -B build -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DEDGEFEM_BUILD_SCALAR=ON \
    -DEDGEFEM_BUILD_VECTOR=ON \
    -DEDGEFEM_PYTHON=ON
```

## Troubleshooting

### Gmsh not found

Ensure Gmsh is installed and in your PATH:

```bash
which gmsh  # Should print path
gmsh --version  # Should print version
```

If using a custom Gmsh installation, set the path:

```bash
export PATH="/path/to/gmsh/bin:$PATH"
```

### Eigen not found

EdgeFEM accepts Eigen 3.4.x and 5.x (`cmake/FindEigen3.cmake`); Eigen 3.3
is too old. If CMake can't find Eigen, specify the path:

```bash
cmake -S . -B build -DEIGEN3_INCLUDE_DIR=/path/to/eigen3 ...
```

### Python module import fails

1. Ensure the module is built: check for `pyedgefem*.so` in `build/python/`
2. Add to Python path: `export PYTHONPATH="$PWD/build/python:$PYTHONPATH"`
3. Check Python version matches the one used during build

### Build fails on Apple Silicon

Ensure you're using native ARM64 tools:

```bash
# Check architecture
uname -m  # Should print "arm64"

# Verify CMake is ARM64
file $(which cmake)  # Should include "arm64"
```

If using Rosetta, rebuild with native tools.

## Next Steps

- [Quick Start](quickstart.md) - Run your first simulation
- [Tutorials](tutorials/waveguide.md) - Step-by-step examples

#!/usr/bin/env bash
set -euo pipefail
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
build_dir=${1:-build}
case $build_dir in /*) ;; *) build_dir="$PWD/$build_dir" ;; esac
cmake -S "$script_dir/.." -B "$build_dir" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build_dir" -j
(cd "$script_dir/.." && "$build_dir/src/edgefem_waveguide_demo")

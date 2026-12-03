#!/bin/bash
#
# Build cpp/bin/libhERGPSO.so on an arm64 Mac.
#
# cpp/CMakeLists.txt has an if(APPLE) branch, so `cd cpp && cmake . && make`
# also works here: it drops the -march=x86-64-v3 pin (arm64 clang rejects it)
# and links Homebrew OpenBLAS (cblas.h, lapack.h and lapacke.h in one
# library) and libomp, naming the output .so rather than .dylib.
#
# This script wraps that build. It checks the Homebrew dependencies up front,
# builds out of source in OUTDIR so cpp/ stays clean, deletes OUTDIR's
# CMakeCache.txt first so a stale cache cannot shadow an edited
# CMakeLists.txt, and installs to cpp/bin.
#
# A Mac library differs from a Linux x86-64 build in architecture, BLAS and
# vectorization. Use it to run the code, not as a bit-for-bit reference.
#
# Usage: tools/macbuild/build_mac.sh [-o outdir]
#   OPENBLAS_PREFIX, LIBOMP_PREFIX and EIGEN3_DIR (the directory holding
#   Eigen3Config.cmake) override the dependency locations.
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"

OUT="${TMPDIR:-/tmp}/markov_macbuild"
while getopts "o:h" opt; do
  case "$opt" in
    o) OUT="$OPTARG" ;;
    h) sed -n '2,20p' "$0"; exit 0 ;;
    *) exit 2 ;;
  esac
done

# Dependency locations. Override in the environment if your layout differs.
OPENBLAS="${OPENBLAS_PREFIX:-/opt/homebrew/opt/openblas}"
LIBOMP="${LIBOMP_PREFIX:-/opt/homebrew/opt/libomp}"
# NOTE: Eigen sits under /usr/local here, not /opt/homebrew.
EIGEN="${EIGEN3_DIR:-/usr/local/share/eigen3/cmake}"

fail=0
command -v cmake >/dev/null || { echo "missing dependency: cmake" >&2; fail=1; }
for p in "$OPENBLAS/include/cblas.h" "$OPENBLAS/include/lapack.h" \
         "$OPENBLAS/include/lapacke.h" "$OPENBLAS/lib/libopenblas.dylib" \
         "$LIBOMP/include/omp.h" "$EIGEN/Eigen3Config.cmake"; do
  if [ ! -e "$p" ]; then echo "missing dependency: $p" >&2; fail=1; fi
done
if [ "$fail" -ne 0 ]; then
  echo "" >&2
  echo "expected: brew install cmake openblas libomp, and Eigen's CMake config at $EIGEN" >&2
  echo "override with OPENBLAS_PREFIX / LIBOMP_PREFIX / EIGEN3_DIR" >&2
  exit 1
fi

mkdir -p "$OUT"
rm -f "$OUT/CMakeCache.txt"
echo "building in $OUT"
cmake -S "$REPO/cpp" -B "$OUT" -G "Unix Makefiles" \
      -DOPENBLAS_PREFIX="$OPENBLAS" -DLIBOMP_PREFIX="$LIBOMP" -DEigen3_DIR="$EIGEN"
cmake --build "$OUT" -j "$(sysctl -n hw.ncpu)"

mkdir -p "$REPO/cpp/bin"
cp "$OUT/libhERGPSO.so" "$REPO/cpp/bin/libhERGPSO.so"
echo "installed $REPO/cpp/bin/libhERGPSO.so"


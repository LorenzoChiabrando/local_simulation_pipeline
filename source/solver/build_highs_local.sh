#!/bin/bash
set -e

SOLVER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HIGHS_TAG="v1.13.0"
HIGHS_SRC="/tmp/HiGHS_${HIGHS_TAG}"
HIGHS_PREFIX="$SOLVER_DIR/highs_local"

if [ -f "$HIGHS_PREFIX/lib/libhighs.so" ] || [ -f "$HIGHS_PREFIX/lib/libhighs.dylib" ]; then
    echo "[HiGHS] Already built at $HIGHS_PREFIX — skipping."
    exit 0
fi

echo "[HiGHS] Cloning HiGHS $HIGHS_TAG..."
rm -rf "$HIGHS_SRC"
git clone --depth 1 --branch "$HIGHS_TAG" https://github.com/ERGO-Code/HiGHS.git "$HIGHS_SRC"

echo "[HiGHS] Building and installing to $HIGHS_PREFIX..."
cmake -S "$HIGHS_SRC" -B "$HIGHS_SRC/build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=ON \
    -DCMAKE_INSTALL_PREFIX="$HIGHS_PREFIX"

NPROC=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)
cmake --build "$HIGHS_SRC/build" --parallel "$NPROC"
cmake --install "$HIGHS_SRC/build"

echo "[HiGHS] Done. Installed at $HIGHS_PREFIX"

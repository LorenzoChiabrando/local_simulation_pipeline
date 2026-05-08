#!/bin/bash
# Builds the MINeBUGS C++ solver against HiGHS.
# HiGHS detection order:
#   1. Already-built local copy  (solver/highs_local/)
#   2. pkg-config                (system package: apt/brew/dnf)
#   3. Common install prefixes   (/usr/local, /opt/homebrew, /usr)
#   4. Build HiGHS from source   (via build_highs_local.sh)
set -e

SOLVER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOCAL_HIGHS="$SOLVER_DIR/highs_local"

# ── Locate HiGHS ─────────────────────────────────────────────────────────────
_find_highs_prefix() {
    # 1. Local build already present
    if [ -f "$LOCAL_HIGHS/lib/libhighs.so" ] || [ -f "$LOCAL_HIGHS/lib/libhighs.dylib" ]; then
        echo "$LOCAL_HIGHS"; return 0
    fi

    # 2. pkg-config (apt install highs / brew install highs)
    if pkg-config --exists highs 2>/dev/null; then
        pkg-config --variable=prefix highs 2>/dev/null; return 0
    fi

    # 3. Common prefixes (Homebrew on Apple Silicon, classic /usr/local, plain /usr)
    for p in /opt/homebrew /usr/local /usr; do
        if [ -f "$p/lib/libhighs.so" ]       || [ -f "$p/lib/libhighs.dylib" ] || \
           [ -f "$p/lib/x86_64-linux-gnu/libhighs.so" ] || \
           [ -f "$p/lib/aarch64-linux-gnu/libhighs.so" ]; then
            echo "$p"; return 0
        fi
    done

    # 4. Build from source
    echo "[BUILD] HiGHS not found on this machine. Building from source..." >&2
    "$SOLVER_DIR/build_highs_local.sh"
    echo "$LOCAL_HIGHS"
}

HIGHS_PREFIX="$(_find_highs_prefix)"
echo "[BUILD] HiGHS prefix: $HIGHS_PREFIX"

export HIGHS_PREFIX
export LD_LIBRARY_PATH="$HIGHS_PREFIX/lib:${LD_LIBRARY_PATH:-}"

# ── Compile ───────────────────────────────────────────────────────────────────
echo "[BUILD] Compiling C++ solver..."
cd "$SOLVER_DIR/pipeline"
rm -rf build
mkdir -p build

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release

NPROC=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)
cmake --build build --config Release --parallel "$NPROC"

echo "[BUILD] Done. Binary: $(pwd)/build/solver_cpp"

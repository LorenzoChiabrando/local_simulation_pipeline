#!/usr/bin/env bash
# simulation/run.sh — MINeBUGS Simulation local runner
#
# Portable: auto-detects OS and rebuilds the C++ solver from source if the
# pre-compiled binary is missing or incompatible with this machine.
#
# Usage:
#   ./run.sh -m input/models/models.txt -d input/diet/diet.txt
#   ./run.sh -m input/models/models.txt -d input/diet/diet.txt -a input/abundances/abundances.txt -n patient1
#   ./run.sh --mapping-csv ../taxa-mapping/output/run_xxx/results/final_mapping.csv \
#            -d input/diet/diet.txt
set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCE="$SCRIPT_DIR/source"
VENV="$SOURCE/venv"
SOLVER_DIR="$SOURCE/solver"
SOLVER_BIN="$SOLVER_DIR/pipeline/build/solver_cpp"

# ── Venv ──────────────────────────────────────────────────────────────────────
if [ ! -d "$VENV" ]; then
    echo "[setup] Creating virtual environment..."
    python3 -m venv "$VENV"
    "$VENV/bin/pip" install --upgrade pip -q
fi
"$VENV/bin/pip" install -q -r "$SOURCE/requirements.txt"

# ── HiGHS library path ────────────────────────────────────────────────────────
# Sets the OS-appropriate env var so the dynamic linker finds libhighs.
_add_lib_path() {
    local dir="$1"
    [ -d "$dir" ] || return 0
    case "$(uname -s)" in
        Linux*)  export LD_LIBRARY_PATH="$dir:${LD_LIBRARY_PATH:-}" ;;
        Darwin*) export DYLD_LIBRARY_PATH="$dir:${DYLD_LIBRARY_PATH:-}" ;;
    esac
}

LOCAL_HIGHS_LIB="$SOLVER_DIR/highs_local/lib"
_add_lib_path "$LOCAL_HIGHS_LIB"

# Also add pkg-config dir if no local build exists yet
if [ ! -d "$LOCAL_HIGHS_LIB" ] && pkg-config --exists highs 2>/dev/null; then
    _add_lib_path "$(pkg-config --variable=libdir highs 2>/dev/null)"
fi

# ── Solver: use pre-compiled or rebuild ───────────────────────────────────────
# The bundled binary is Linux x86_64. On any other platform (macOS, ARM, etc.)
# or if the binary simply can't load, it is rebuilt automatically from source.
_SOLVER_OK=0
if [ -x "$SOLVER_BIN" ]; then
    _OUT=$("$SOLVER_BIN" 2>&1 || true)
    echo "$_OUT" | grep -q "MINeBUGS" && _SOLVER_OK=1
fi

if [ "$_SOLVER_OK" -eq 0 ]; then
    echo "[setup] Solver binary missing or not compatible — rebuilding from source..."
    (cd "$SOLVER_DIR" && ./build_pipeline.sh)
    # Refresh: build_pipeline.sh may have created/updated highs_local
    _add_lib_path "$LOCAL_HIGHS_LIB"
fi

export SOLVER_BINARY_PATH="$SOLVER_BIN"

# ── Run ───────────────────────────────────────────────────────────────────────
cd "$SCRIPT_DIR"
exec "$VENV/bin/python3" "$SOURCE/run.py" "$@"

#!/usr/bin/env bash
# Generate the source manifest and dependency rules only. The top-level
# Makefile compiles and links in MKMF_BUILD_DIR, which must match BUILD_DIR.
set -eu

ROOT_DIR=$(cd "$(dirname "$0")/.." && pwd)
BUILD_DIR=${BUILD_DIR:-$ROOT_DIR/build/FlowSieve_Fortran}
MKMF=${MKMF:-$ROOT_DIR/tools/mkmf/bin/mkmf}
LIST_PATHS=${LIST_PATHS:-}
CPPDEFS=${CPPDEFS:-}
MKMF_TEMPLATE=${MKMF_TEMPLATE:-$ROOT_DIR/config/mkmf/flowsieve-intel.mk}

case "$MKMF_TEMPLATE" in
    /*) ;;
    *) MKMF_TEMPLATE="$ROOT_DIR/$MKMF_TEMPLATE" ;;
esac

if ! command -v "$MKMF" >/dev/null 2>&1; then
    echo "error: mkmf was not found; set MKMF=/path/to/mkmf" >&2
    exit 1
fi

MKMF_BIN=$(command -v "$MKMF")
if [ -z "$LIST_PATHS" ]; then
    LIST_PATHS=$(dirname "$MKMF_BIN")/list_paths
fi

if [ ! -x "$LIST_PATHS" ]; then
    echo "error: list_paths was not found next to mkmf; set LIST_PATHS=/path/to/list_paths" >&2
    exit 1
fi

mkdir -p "$BUILD_DIR"
cd "$BUILD_DIR"

"$LIST_PATHS" -o path_names "$ROOT_DIR/src"
"$MKMF_BIN" \
    -t "$MKMF_TEMPLATE" \
    -p FlowSieve_Fortran \
    -c "$CPPDEFS" \
    -I "$ROOT_DIR/src" \
    path_names

echo "Generated $BUILD_DIR/Makefile"

#!/usr/bin/env bash
set -e
here=$(cd "$(dirname "$0")" && pwd)
# Preserve GRID_TYPE for single-grid invocations. Explicit options take precedence.
if [[ $# == 0 ]]; then
    case "${GRID_TYPE:-A}" in
        A) set -- --a-to-a ;;
        C) set -- --c-to-c ;;
        *) echo "GRID_TYPE must be A or C" >&2; exit 2 ;;
    esac
fi
exec bash "$here/../../run_helmholtz_case.sh" "$here" analytical \
    "$here/../analytical_full_sphere_helmholtz_test.py" "$@"

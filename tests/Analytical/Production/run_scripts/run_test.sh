#!/usr/bin/env bash
set -e
case_dir=$(cd "$(dirname "$0")/.." && pwd)
exec bash "$case_dir/../../common/run_scripts/run_helmholtz_case.sh" "$case_dir" analytical analytical_full_sphere_helmholtz_test.py "$@"

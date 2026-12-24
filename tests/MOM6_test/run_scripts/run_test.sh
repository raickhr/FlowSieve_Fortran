#!/usr/bin/env bash
set -e
case_dir=$(cd "$(dirname "$0")/.." && pwd)
exec bash "$case_dir/../common/run_scripts/run_helmholtz_case.sh" "$case_dir" MOM6 plot_mom6_helmholtz.py "$@"

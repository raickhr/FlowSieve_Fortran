#!/usr/bin/env bash
set -e
case_dir=$(cd "$(dirname "$0")/.." && pwd)
exec bash "$case_dir/../common/run_scripts/run_helmholtz_case.sh" "$case_dir" ERA5 plot_era5_helmholtz.py "$@"

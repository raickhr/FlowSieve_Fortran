#!/usr/bin/env bash
set -e
here=$(cd "$(dirname "$0")" && pwd)
exec bash "$here/../run_helmholtz_case.sh" "$here" ERA5 "$here/plot_era5_helmholtz.py" "$@"

#!/usr/bin/env bash
set -e
here=$(cd "$(dirname "$0")" && pwd)
exec bash "$here/../run_helmholtz_case.sh" "$here" ROMS "$here/plot_roms_helmholtz.py" "$@"

#!/bin/sh
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
PYTHON=$(command -v python3 || command -v python || echo python3)
"$PYTHON" "$SCRIPT_DIR/FEMDcoupler_run.py" "$@"
rc=$?
[ "$rc" -ne 0 ] && [ -t 0 ] && { printf "Press Enter to exit."; read -r _; }
exit "$rc"
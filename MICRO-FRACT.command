#!/bin/bash
# MICRO-FRACT launcher for macOS: double-click to open the explorer.
# First run: creates a private Python environment in this folder (needs Python 3.10+ and internet once).
cd "$(dirname "$0")" || exit 1
exec bash ./microfract.sh "$@"

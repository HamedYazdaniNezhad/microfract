#!/bin/bash
# MICRO-FRACT launcher for Linux and macOS: ./microfract.sh [gui|reproduce|test|info] [options]
# First run: creates a private Python environment in .venv next to this file (needs Python 3.10+ and internet once).
set -e
cd "$(dirname "$0")"
if [ ! -x .venv/bin/python ]; then
  PY=$(command -v python3 || command -v python || true)
  if [ -z "$PY" ]; then echo "Python 3.10 or newer is required (or use the MICRO-FRACT executable)."; exit 1; fi
  echo "Setting up MICRO-FRACT in $(pwd)/.venv (first run only)..."
  "$PY" -m venv .venv
  .venv/bin/python -m pip install --upgrade pip >/dev/null
  .venv/bin/python -m pip install -e .
fi
exec .venv/bin/python -m microfract "${@:-gui}"

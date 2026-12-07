# Changelog

## 0.4.0
- Interactive explorer (`microfract gui`): ten modules from source to laminate, step-by-step equations with the
  user's numbers, plots, CSV/JSON export; works in the browser alone or with the local Python engine.
- Browser engine `microfract/webapp/core.js`, cross-checked against the Python models (`tests/test_webapp_core.py`).
- Local server with boundary-element and phase-field endpoints (`microfract/server.py`, `microfract/engine.py`).
- Command-line tool `microfract` (gui, reproduce, figures, test, info) and `python -m microfract`.
- Double-click launchers for Windows, macOS and Linux; PyInstaller recipe and build script; GitHub workflows for
  tests, executables and publishing the single-file explorer.
- Wording: breakdown and charging lengths stated against fibre half-length.

## 0.3.0
- Models, data and pipeline of the article; 35 tests.

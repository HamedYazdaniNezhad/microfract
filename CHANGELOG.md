# Changelog

## Website, after the 0.6.0 archive (2026-12-31)

The archived version 0.6.0 (doi:10.5281/zenodo.25832654) is unchanged. On the website and in the repository:

- Overview video, second edition (2 min 25 s): the carbon-fibre, fibre-end, summary and closing scenes are revised, and the crack scene is replaced by the held-load heating run of the 22-fibre cell.
- Cracking page: the strength after load-free heating to 200 °C is stated as computed (a loss below 1 %).

## 0.6.0 (2026-12-31)

- Overview: the fibre-resin cracking study now follows the video as a worked research section, with key numbers, a temperature slider over the computed interface damage, and a list of what has and has not been checked.
- Cracking page: comparison with published strength data after oven irradiation (not reproduced), fuller captions and references.
- How to cite: citation text, BibTeX and DOI on the overview, the cracking page, the header and the footer; `tools/set_doi.py` writes a DOI everywhere.
- Equation list on the overview is collapsed by default.

## 0.5.0 (2026-12-23)

- New `mwfrac/`: current and temperature along fibres, and fibre-resin debonding with a sharp cohesive crack.
- New explorer page with its figures, checks, limits and a code download.
- Crack-growth module now states that its fibre heating is imposed, not computed from the field.

## Unreleased

- Overview: two-minute explainer video (plays on arrival, muted; `docs/media/`).
- Overview: worked example, heating a carbon-fibre/PEEK tape to 450 °C, with a calculator for energy, flux, field and power,
  and buttons that open modules 8, 9, 1 and 4 with the example's inputs.
- Links to the source code and the funding acknowledgement (EPSRC EP/R016828/1) on every page.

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

# Contributing to MICRO-FRACT

Improvements, new materials, new modules and corrections are welcome.

## Set up

```
git clone <repository>
cd microfract
pip install -e .[test]
pytest -q            # all tests must pass; the browser cross-check needs Node.js and is skipped without it
microfract gui       # the explorer, served from your working copy
```

## Rules that keep the models trustworthy

1. **Known answers.** Every new model or change comes with a test against an exact solution, a limit, a
   conservation law or a published measurement (see `tests/`).
2. **Sources.** Every new input value carries its source in `reproduce/inputs.py` and `SOURCES.md`; values chosen
   without a measurement are labelled as such.
3. **One set of equations.** A function ported to `microfract/webapp/core.js` names the Python function it mirrors,
   and `tests/test_webapp_core.py` compares the two. Change both together.
4. **Show the working.** A new explorer module lists each step it computes, with its equation and the substituted
   numbers, as the existing modules in `microfract/webapp/app.js` do.
5. **No fitting to fracture data.** Fracture results are predictions; parameters come from independent data.

## Adding an explorer module

Modules are declared in `microfract/webapp/app.js` with `def({...})`: an id, title, scale, inputs (label, symbol,
unit, default) and a `run(values)` function returning result cards, plots and calculation steps. Fast models run in
the browser through `core.js`; a model that needs Python gets an endpoint in `microfract/engine.py` and
`microfract/server.py`.

## Releasing

Update the version in `pyproject.toml`, `microfract/__init__.py`, `microfract/webapp/app.js` and `CITATION.cff`,
run `python tools/build_standalone.py` so that `docs/index.html` matches, add a `CHANGELOG.md` entry, then tag
(`git tag vX.Y.Z`). The tag builds the executables; GitHub Pages republishes `docs/index.html` from `main`.

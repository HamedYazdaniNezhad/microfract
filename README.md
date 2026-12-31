# MICRO-FRACT: microwave field-to-fracture models for polymer composites

<!-- doi-start -->[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25832654.svg)](https://doi.org/10.5281/zenodo.25832654)<!-- doi-end -->

Deterministic models that follow a 0.9–18 GHz microwave field from the source, through polymer molecules,
ferroelectric particles, carbon fibres and their interfaces, to crack growth and laminate heating. Every model is
verified against an exact solution or published data, and none is fitted to fracture data.

Code and data for the article *Fibres, not fields, turn microwaves into fracture in polymer composites*
(H. Yazdani Nezhad et al., submitted).

## Get it

The package is open source at <https://github.com/HamedYazdaniNezhad/microfract>. Download it with
**Code > Download ZIP** on that page (or `git clone`), and unzip it anywhere. The explorer is also online at
<https://hamedyazdaninezhad.github.io/microfract/>; it opens with an explainer video of two and a half minutes, a worked research study (where and when a microwave-heated carbon fibre cracks
its resin) and a worked example (how fast microwaves can heat a carbon-fibre/PEEK tape to 450 °C), with buttons that open
each module already filled in.

## Three ways to use it

| You want to | Do this | Needs |
|---|---|---|
| Explore the models now | Open `docs/index.html` in any browser (or its published web address) | nothing |
| Run everything, including the phase-field and boundary-element solvers | Double-click `MICRO-FRACT.bat` (Windows) or `MICRO-FRACT.command` (macOS), or run `./microfract.sh` (Linux) | Python 3.10+, internet on first run |
| Run without installing Python | Download `MICRO-FRACT-<system>.zip` from the repository's Releases page (once a release is published), unzip anywhere, run `MICRO-FRACT` | nothing |
| Develop or script | `pip install -e .[test]`, then `microfract` or `import microfract_em` | Python 3.10+ |

The launchers create a private environment in `.venv` inside this folder the first time, then open the explorer.
Nothing is installed system-wide; delete the folder to remove everything.
If double-clicking does nothing on macOS or Linux, open a terminal in the folder and type `bash microfract.sh`.

## Fibre-resin cracking model

`mwfrac/` computes the heating along carbon fibres in a microwave field and the debonding it causes in epoxy under load
(see `mwfrac/README.md`). Its results, checks and limits are on the explorer page *Worked research: fibre-resin cracking*.
The heating part is compared with published dielectric data; the predicted debonding has not yet been measured.

## The explorer

`microfract gui` (or any launcher) opens the explorer in your browser, served from your own computer
(`127.0.0.1` only). Ten modules, each with inputs, results, plots, CSV/JSON export, and **every equation shown with
your numbers substituted**:

| # | Module | Scale | Engine |
|---|---|---|---|
| 1 | Microwave sources and applied field (cavity, TE10 waveguide, absorbed-power limit) | 10 cm | browser |
| 2 | Polymer: dielectric heating against field-specific strain; dipole work; Davidson–Cole loss of curing epoxy | 0.1 nm – 1 cm | browser |
| 3 | BaTiO3–epoxy: screened field, domain switching, piezo/electrostrictive bounds, Turner/Kerner expansion | 200 nm | browser |
| 4 | Fibre as a lossy antenna: line-model current, Joule heating, breakdown fields, closed forms (1)–(3) | 7 µm × mm | browser |
| 5 | Fibre end: boundary-element field enhancement | 10 µm | browser table, exact solve with Python |
| 6 | Fibre–matrix interface: equation (4) against field traction | 1–10 µm | browser |
| 7 | Crack growth: glass-transition switch, phase-field results | 0.2 mm | browser, new runs with Python |
| 8 | Laminate: exact layered plane-wave absorption, frequency sweep | 0.1–25 mm | browser |
| 9 | Laminate heating and cure (oven or microwave), calibration | mm – cm | browser |
| 10 | Fibre-Bragg-grating conversion, field from heating rate (equations 6–7) | grating | browser |

The browser engine (`microfract/webapp/core.js`) is a line-by-line port of the Python models;
`tests/test_webapp_core.py` checks it against the Python package to 10⁻⁶ or better on every run.

`python tools/build_standalone.py` writes the whole explorer as one self-contained file, `docs/index.html`, which
works offline and on any web server. To publish it with GitHub Pages: Settings > Pages > Deploy from a branch >
`main`, `/docs`. After changing `microfract/webapp`, run the script again so that `docs/index.html` matches.

## Command line

```
microfract gui [--port 8765] [--no-browser]     # the explorer (default command)
microfract reproduce --out paper_outputs        # stages 0-4 of the paper, about 20 s
microfract reproduce --out paper_outputs --phasefield   # plus 21 phase-field runs, about 10 min
microfract figures --out paper_outputs          # plain versions of the data panels
microfract test                                 # test suite
python -m fbg.reanalysis LOG1 LOG2 --exposure 30 50 --out fbg_out   # grating re-analysis (Fig. 6)
```

`python -m microfract ...` does the same without the console script.

## Stand-alone executables

PyInstaller builds an executable for the system it runs on, so each system builds its own:

```
pip install .[build]
python packaging/build_executable.py      # -> dist/MICRO-FRACT/ and dist/MICRO-FRACT-<system>-<arch>.zip
```

Pushing a version tag (`git tag v0.4.0 && git push --tags`) runs `.github/workflows/build-executables.yml`, which
builds Windows, macOS and Linux executables and attaches the zips to the GitHub release. The executable opens the
explorer with the full Python engine; `MICRO-FRACT info`, `MICRO-FRACT reproduce` and the other commands also work.
On macOS, the first launch of an unsigned app needs right-click → Open.

## Models and their verification

| Stage | Module | What it computes | Verified against |
|---|---|---|---|
| 0 Sources | `microfract_em/sources.py` | ISM bands, source powers, cavity and TE10 waveguide fields | Li et al. (2022) cavity field (793.5 V/m at 100 W) |
| 1 Neat polymers | `microfract_proc/polymer_dielectric.py` | ε*(cure, T, f); bounds on Maxwell strain, dipole order, bond work | Zong et al. (2005) model; grating strains of Li et al. (2022) |
| 2 BaTiO3–epoxy | `polymer_dielectric.py` | Maxwell-Garnett internal field, electrostriction, Turner/Kerner CTE | grating strains of Li et al. (2022) |
| 3 Fibre end | `microfract_em/fibre_end_bem.py`, `fibre_line.py` | end-field enhancement (axisymmetric BEM), line-model current, Joule heating, breakdown fields, interface stress | exact hemisphere and hemi-ellipsoid to 4 × 10⁻⁶; Edgcombe–Valdrè fit |
| 3 Fracture | `microfract_frac/`, `reproduce/phasefield_interface.py` | AT2 phase field with eigenstrains beside a heated fibre | patch and convergence tests (`tests/test_frac.py`) |
| 4 Laminate | `microfract_em/layered_wave.py`, `microfract_proc/cure_1d.py` | layered plane-wave absorption, Vf sensitivity, cure-exotherm conduction | R + T + A = 1; skin depth; Kwak et al. (2015); Esposito et al. (2016) |
| 5 Grating records | `fbg/reanalysis.py` | strain and temperature from raw Bragg wavelengths, field edges, steps, split peaks, field from heating rate | synthetic logs with known edges, steps and split peaks (`tests/test_fbg.py`) |

Inputs and their sources: `reproduce/inputs.py` and `SOURCES.md`. Values chosen by the authors where no
measurement exists are labelled there and in the paper's Methods. The molecular-dynamics templates and bridge laws
of the earlier starter kit are described in `docs/tier1_workflow.md`.

## Layout

```
microfract/            command-line tool, local server, explorer (webapp/), heavy-model API (engine.py)
microfract_em/         sources, fibre line model, boundary elements, layered plane waves
microfract_proc/       polymer dielectrics, laminate cure
microfract_frac/       mesh, FEM, heat, AT2 phase-field fracture
microfract_bridge/     constitutive laws linking scales
fbg/                   raw grating re-analysis
reproduce/             inputs with sources, paper pipeline, figures
tests/                 pytest suite, including the browser-engine cross-check
packaging/             executable recipe and build script
tools/                 single-file explorer builder
tier1_md/              LAMMPS templates (GPL-2.0-compatible)
```

## Contributing

See `CONTRIBUTING.md`. In short: add a test with a known answer for every change, keep the browser port in
`core.js` in step with the Python function it mirrors, and cite the source of every new input value.

## Funding

This work was supported by the UK Engineering and Physical Sciences Research Council (EPSRC), grant
[EP/R016828/1](https://gtr.ukri.org/projects?ref=EP%2FR016828%2F1) (STRAINcomp, New Investigator Award).

## How to cite

Please cite the software for the models, the code and the explorer, and the article for the published results.

**Software:** Yazdani Nezhad, H. (2026). MICRO-FRACT: deterministic field-to-fracture models for microwave processing of
polymer composites (version 0.6.0) [Software]. <!-- cite-url-start -->Zenodo. https://doi.org/10.5281/zenodo.25832654<!-- cite-url-end -->

**Article:** Yazdani Nezhad, H. et al. Fibres, not fields, turn microwaves into fracture in polymer composites.
Manuscript under review (2026).

`CITATION.cff` holds the same information in machine-readable form; GitHub shows it under **Cite this repository**.

## Licences

Python and JavaScript code Apache-2.0 (`LICENSE`); KaTeX (bundled in `microfract/webapp/vendor/katex`) MIT;
LAMMPS templates in `tier1_md/` GPL-2.0-compatible; data outputs CC BY 4.0.

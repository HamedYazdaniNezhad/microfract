# mwfrac: microwave heating of carbon fibres and the debonding it causes in resin

| File | What it does |
|---|---|
| `fibre_field.py` | Current, heating power and temperature for a set of fibres (thin-fibre integral equation, optional contacts); effective permittivity of a dilute suspension |
| `fracture.py` | Cross-section and fibre-end cells with a sharp cohesive crack and temperature-dependent resin |
| `run_fracture.py`, `run_all.py` | Stretch the cells at fixed temperatures; mesh, layout and toughness checks |
| `heating.py` | Hold a load and raise the temperature until the interface gives way |
| `residual.py` | Heat with no load, cool, then stretch (strength after exposure) |
| `nguyen2012_digitised.csv` | Strength and temperature read by eye from Nguyen et al. 2012, Figs 6 and 9b |
| `run_everything.sh` | Runs all debonding cases (about an hour on two cores) |
| `tests/` | Checks on the stiffness and thermal strain of the cells |
| `comsol/` | COMSOL Java model, run guide and fibre positions (not yet run in COMSOL) |

Needs Python 3.10+, NumPy, SciPy, Matplotlib. The verification and figure calculations are not part of this package.

```
python -m pytest -q tests
./run_everything.sh
python heating.py rve 0.5 soft
```

Main assumptions: elastic resin (no matrix cracking or plasticity), uniform temperature in each cell, assumed interface toughness (10 J/m2) and cure temperature (80 C), resin properties from typical literature values, no contact resistance data.

The field and fibre settings are in the scripts; debonding results are written to `out/`.

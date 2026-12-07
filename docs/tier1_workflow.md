# Tier 1 molecular workflow and bridge laws (from the v0.1 starter kit)

Open tools for predicting how a microwave field changes fracture in polymer
composites, from molecules to microcracks. This is the seed of the code family
described in the MICRO-FRACT ERC concept: Tier 1 (molecular), Tier 2 (bridge),
Tier 0 + Tier 3 (local field and microscale fracture).

**Status.** Python tools and the 2D prototype are tested here (21 tests). The
LAMMPS input files are templates written against the LAMMPS manual but not
executed in this environment, which had no LAMMPS. All material numbers in the
demo are placeholders; demo outputs are verification and sensitivity results,
not predictions.

## Layout

```
tier1_md/
  lammps/in.nemd_field.lmp            oscillating-field NEMD, remote (bath-only) thermostat,
                                      optional anisotropic barostat for eigenstrain
  lammps/in.thermal_twin.lmp          same run with no field and the same energy input (fix heat)
  lammps/in.equilibrium_dielectric.lmp  equilibrium run for linear-response eps''
  lammps/in.cure_under_field.lmp      REACTER curing with/without field; mid-cure snapshots
  lammps/notes_conductive_fibre.md    constant-potential (ELECTRODE) routes for carbon fibre
  tools/dielectric_analysis.py        eps'' from current or dipole ACF; NEMD lock-in; linearity
  tools/make_thermal_twin.py          builds the twin heat schedule from a field-on run
  tools/network_topology.py           gel fraction, loops, dangling ends, strand lengths
microfract_bridge/                    Tier 2 laws: dielectric (HN + Arrhenius), field eigenstrain
                                      fit, Eyring yield with field term, Lake-Thomas, Bell rate
                                      with force + field terms, AT2 strength, cohesive laws,
                                      replica statistics, JSON parameter sets with provenance
microfract_frac/                      Tier 0 electrostatics with floating conductors, steady heat,
                                      AT2 phase-field fracture with 3D eigenstrains (plane strain)
  demo_field_to_fracture.py           reference vs thermal twin vs field-on sweep
tests/                                pytest suite (synthetic data with known answers)
examples/demo_output/                 figures and summary.json from the demo
```

## Quick start

```bash
pip install numpy scipy matplotlib pytest
python -m pytest -q tests/
python -m microfract_frac.demo_field_to_fracture --nx 80 --out examples/demo_output
```

Tier 1 workflow per case and replica (LAMMPS, units real):

```bash
lmp -in in.nemd_field.lmp -var E0 0.005 -var fGHz 2.45 -var ncyc 10 -var seed 101 -var tag r01
python ../tools/make_thermal_twin.py nemd_r01.dat --fghz 2.45 --out twin_schedule_r01.lmp
lmp -in in.thermal_twin.lmp -var seed 101 -var tag r01
# repeat for 5-10 seeds and 3+ field amplitudes inside the linear regime
```

Then fit the bridge laws:

```python
from microfract_bridge import eigenstrain, ParameterSet
fit, intercepts = eigenstrain.fit_field_eigenstrain(E_loc, strain_on, strain_twin)
ParameterSet("epoxy LY1564", case_id=1, state="cured",
             eigenstrain=fit.to_dict(), calibrated_on=["Zong 2005 dielectric"]).save("case1.json")
```

`ParameterSet` refuses fracture datasets as calibration data: fracture data are
reserved for blind validation.

## First prototype results (placeholder material data)

From `examples/demo_output/` (0.4 mm epoxy cell, edge crack, one carbon-fibre
segment 20 um ahead of the tip, 2.45 GHz, applied field 1.4e4 V/m, assumed
eps'' = 0.05, 30 K bulk temperature rise; two mesh/length-scale resolutions):

| Quantity | h = 5 um | h = 10 um |
| --- | --- | --- |
| Field concentration at fibre end (99th pct / max in matrix) | 3.6 / 4.0 | 2.7 / 3.0 |
| Local dielectric temperature rise at the applied field | 0.049 K | 0.054 K |
| Crack-growth load, thermal twin vs reference | -1.6 % | -0.8 % |
| Crack-growth load, field-specific eigenstrain up to 2e-3 vs twin | -0.2 to +1.1 % | -0.02 to +0.4 % |

Reading: at realistic fields conduction erases local dielectric hot spots;
fibre-matrix thermal mismatch from bulk heating matters more than any
field-specific strain up to 2e-3, whose effect sits within the scheme's
numerical scatter. Field concentration grows with mesh refinement (sharp
fibre corners), so production runs need rounded fibre ends and convergence
studies. For Tier 1 this sets a target: field-specific effects must exceed
~1e-3 strain at hot spots, or act through bond scission, to change fracture.

## Design rules

1. **Linear response first.** Real microwave fields (~10^4 V/m) are far below
   what NEMD can resolve; eps'' from equilibrium fluctuations is exact there.
2. **Thermal twin for every field-on run.** Field-specific effect := field-on
   minus twin, over replica-paired sets.
3. **Only replica means cross tiers**, once their 95% interval is below 10% of
   the effect (`microfract_bridge.stats`).
4. **Closed-form laws in the bridge**, no neural surrogates.
5. **One free energy** in Tier 3 (thermal + field eigenstrains + phase field).

## Moving to production

* Tier 3: port the same weak forms to FEniCSx (adaptive mesh, 3D, fixed
  physical length scale), add the Eyring yield law for crack-tip plasticity,
  and a full Maxwell solve with fibre-network conductivity for Tier 0.
* Tier 1: field-aware ML potential (MACE-Field / latent-Ewald style) for
  accuracy checks; constant-potential fibre electrodes.

## Licence

Apache-2.0 for the Python packages and input templates (see LICENSE).
Set the copyright holder according to your host institution's policy before
public release. Any future LAMMPS source-code plugin should be GPL-2.0 to stay
compatible with LAMMPS.

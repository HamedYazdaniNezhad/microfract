# Conductive carbon fibre in Tier 1 (cases 3, 4, 7, 8)

Fixed-charge force fields treat graphitic carbon as neutral, so they miss the
induced surface charge that concentrates the field and drives interphase
heating. Two routes, in order of preference:

## Route A: two electrodes, field as a potential difference (recommended)

Build the box as `fibre surface | polymer | counter-electrode`, both electrodes
graphitic. Use the LAMMPS ELECTRODE package (constant potential method,
Ahrens-Iwers et al., J. Chem. Phys. 157, 084801, 2022) and impose a
time-varying potential difference whose amplitude gives the desired local field
E_loc from Tier 0. Electrode charges then respond self-consistently to the
polymer configuration at every step. Typical command family (check the manual
for your version; the syntax below is indicative only):

```
kspace_style  ewald/electrode 1.0e-7       # or pppm/electrode
fix           conp fibre electrode/conp v_phiF <eta> couple counter v_phiC symm on
```

with `phiF - phiC = E_loc * d * sin(w t)` defined as equal-style variables.
Use the Thomas-Fermi option for non-ideal (finite screening length) carbon.

## Route B: floating fibre in an external field

`fix efield` plus a charge-neutral floating electrode (`electrode/conq 0.0`).
Only use this if your LAMMPS version includes the external field in the
electrode charge update; otherwise the fibre will not polarise. Test first:
a single graphene sheet in vacuum under `fix efield` must develop a dipole that
cancels the field inside it.

## Always

* Report results against a perfectly conducting boundary as a limiting case.
* Joule heating inside the fibre is not resolved by MD; it comes from the
  Tier-0 Maxwell solve (fibre-network conductivity) and enters Tier 1 only as
  a heat flux at the fibre surface (fix heat on the first carbon layers).
* Add vacancy defects and oxygen groups on the fibre surface; pristine graphite
  overestimates slip and underestimates interfacial shear stress.

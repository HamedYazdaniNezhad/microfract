# COMSOL version: how to run it

`MwFibreFracture.java` builds three components. It has been written against the COMSOL Java API but **not yet run in COMSOL**, so expect to correct small things on first use. Send any error message back with its line number.

Modules: AC/DC (or RF), Heat Transfer, Structural Mechanics, Nonlinear Structural Materials.

## 1. Field and heat (component 1, study std1)

One fibre of half length 1.5 mm, half model, field along the fibre, 2.45 GHz. Run `std1` (Frequency, then Time Dependent).

Check against the open solver (11 kV/m, 3 mm fibre, 25 C resin):

| Quantity | Open solver | How to read it in COMSOL |
|---|---|---|
| Heating at fibre middle, steady | about 65 K | temperature rise at (r = a, z = 0), long time |
| Heating at fibre end, steady | about 8 K | temperature rise at (r = a, z = hf) |
| Total power in the fibre | about 24 mW | twice the volume integral of the loss density over the half fibre |

The open solver treats heat conduction along the fibre as negligible; COMSOL includes it.
The fibre is slender (length to diameter about 430): refine the mesh at the end and check convergence.
COMSOL also resolves the field concentration and resin heating at the fibre end, which the open solver does not. For that, round the end of the fibre (fillet of radius a) and refine there.

## 2. and 3. Debonding cells (components 2 and 3)

Geometry, materials and thermal expansion are set up. Add in the desktop:

1. **Interface.** In the geometry's last step choose *Form Assembly* and create identity pairs on the fibre surfaces (or use *Interior Contact* on the fibre boundaries with *Form Union*).
2. Under that contact node add **Adhesion**, then **Decohesion**: displacement-based damage, linear traction-separation law.
   * tensile and shear strength: `46[MPa]*(0.1+0.9*sf/sf25)`
   * critical energy release rate, both modes: `10[J/m^2]*(0.1+0.9*sf/sf25)`
   * penalty stiffness per unit area: `2e17[Pa/m]`
   * add a parameter `sf25 = 1/(1+exp((25[degC]-Tg)/wT))`. For the "constant interface" cases drop the bracket.
3. **Boundary conditions, component 2** (generalised plane strain, *2D approximation* setting of Solid Mechanics):
   left edge u = 0, lower left corner v = 0, right edge u = `eps_x*40[um]`.
4. **Boundary conditions, component 3:** axis symmetry, bottom v = 0, top v = `eps_x*60[um]`.
5. **Stationary study** with an auxiliary sweep of `eps_x` (continuation). Sweep `Tc` as an outer parameter: 25, 60, 75, 87, 100 degC. Do not set `Tc` equal to `Tsf`.
6. In the open solver the strain is counted from the load-free length at each temperature. In COMSOL, find the `eps_x` that gives zero reaction and measure from there.

Fibre positions are in `fibre_centres_um.csv`.

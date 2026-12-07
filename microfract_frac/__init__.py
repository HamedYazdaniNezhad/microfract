"""MICRO-FRACT Tier 0 + Tier 3 prototype (2D, plane strain, P1 triangles).

A compact, dependency-light (numpy/scipy) reference implementation of the
field -> heat -> eigenstrain -> phase-field fracture chain. It is meant for
verification and for exploring which molecular inputs matter. Production
runs should move to FEniCSx (same weak forms) with adaptive meshing and
full Maxwell solves including fibre-network currents.
"""
from .mesh import rectangle_mesh
from .tier0_field import electrostatic_field
from .heat import steady_temperature
from .phasefield import PhaseFieldSolver, Material

__all__ = ["rectangle_mesh", "electrostatic_field", "steady_temperature", "PhaseFieldSolver", "Material"]

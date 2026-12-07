"""Electromagnetic models: fibre-end field (BEM), fibre line model, layered laminate absorption, sources."""
from .fibre_end_bem import (apex_fef, bem_solve, dipole, fibre_end, fibre_end_table, hemi_ellipsoid,
                            hemi_ellipsoid_exact)
from .fibre_line import (Fibre, breakdown_fields, fef, interface_stress_per_kelvin, line_lambda, line_model,
                         steady_rise_isolated)
from .layered_wave import depth_fraction, ply_stack, skin_depth, solve
from .sources import SOURCES, absorbed_limit_field, multimode_cavity_field, te10_field

__all__ = [n for n in dir() if not n.startswith("_")]

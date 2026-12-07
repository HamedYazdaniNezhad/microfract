"""Process-scale models: polymer dielectric laws, field-specific strain bounds, laminate cure conduction."""
from .polymer_dielectric import ZONG_JEFFAMINE, ZONG_DDS, davidson_cole_loss, field_strain_bounds
from .cure_1d import CureLaminate, calibrate_rate

__all__ = ["ZONG_JEFFAMINE", "ZONG_DDS", "davidson_cole_loss", "field_strain_bounds", "CureLaminate", "calibrate_rate"]

"""All debonding cases, plus mesh and fibre-layout checks. Usage: python run_all.py PART NPARTS"""
import sys
import run_fracture as rf

extra = [dict(tag="rve_soft_25_fine", kind="rve", T=25, follows=True, h=0.35e-6),
         dict(tag="rve_soft_25_seed5", kind="rve", T=25, follows=True, seed=5),
         dict(tag="rve_soft_25_seed7", kind="rve", T=25, follows=True, seed=7),
         dict(tag="end_soft_25_fine", kind="end", T=25, follows=True, h=0.15e-6),
         dict(tag="rve_soft_25_gc50", kind="rve", T=25, follows=True, gc=50.0),
         dict(tag="end_soft_25_gc50", kind="end", T=25, follows=True, gc=50.0)]

if __name__ == "__main__":
    part, n = int(sys.argv[1]), int(sys.argv[2])
    for c in (list(rf.all_cases()) + extra)[part::n]:
        rf.run(**c)

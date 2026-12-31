"""Residual strength: heat with no applied load, cool to 25 C, then stretch, keeping the interface damage."""
import json
import numpy as np
from scipy.sparse.linalg import splu
import fracture as fr
import run_fracture as rf


def heat_unloaded(kind, peak, tg, step=5.0):
    mesh, axisym = (rf.rve()[1], False) if kind == "rve" else (rf.end(), True)
    res = fr.Resin(tg=tg)
    D = open_ = None
    for T in np.r_[np.arange(25.0, peak, step), peak]:
        c = fr.Cell(*mesh, axisym=axisym, T=T, resin=res, interface=fr.Interface())
        if D is None:
            D, open_ = np.zeros((len(c.coh), 2)), np.ones((len(c.coh), 2), bool)
        x, y = c.nodes[:, 0], c.nodes[:, 1]
        if axisym:                         # loaded face stays plane, carries no resultant force
            fixed = np.r_[2 * np.where(np.isclose(x, 0))[0], 2 * np.where(np.isclose(y, 0))[0] + 1]
            loaded, length = 2 * np.where(np.isclose(y, 60e-6))[0] + 1, 60e-6
        else:
            fixed = np.r_[2 * np.where(np.isclose(x, 0))[0], 2 * np.where(np.isclose(x, 0) & np.isclose(y, 0))[0] + 1]
            loaded, length = 2 * np.where(np.isclose(x, rf.SIDE))[0], rf.SIDE
        con = np.r_[fixed, loaded]
        free = np.setdiff1d(np.arange(c.ndof), con)
        unit = np.r_[np.zeros(len(fixed)), np.full(len(loaded), length)]
        for it in range(300):
            K = (c.Kb + c._cohesive_matrix(D, open_)).tocsr()
            lu = splu(K[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True))
            u0 = np.zeros(c.ndof)
            u0[free] = lu.solve(c.fb[free])
            u1 = np.zeros(c.ndof)
            u1[con] = unit
            u1[free] = lu.solve(c.fb[free] - K[free][:, con] @ unit)
            s0 = (K @ u0 - c.fb)[loaded].sum()
            s1 = (K @ u1 - c.fb)[loaded].sum()
            u = u0 - s0 / (s1 - s0) * (u1 - u0)
            jump = np.einsum("eqci,ei->eqc", c.G, u[c.cd])
            Dn = np.maximum(D, c._damage(np.hypot(np.clip(jump[..., 0], 0, None), jump[..., 1])))
            on = jump[..., 0] > 0
            change = np.abs(Dn - D).max()
            flips = (on != open_) & (np.abs(jump[..., 0]) > 1e-10)
            D, open_ = Dn, on
            if change < 2e-3 and not flips.any():
                break
    return D, mesh, axisym, c


def residual(kind, peak, tg):
    D, mesh, axisym, hot = heat_unloaded(kind, peak, tg)
    c = fr.Cell(*mesh, axisym=axisym, T=25.0, resin=fr.Resin(tg=tg), interface=fr.Interface())
    args = (rf.STRAINS["end"], 60e-6, 15e-6) if axisym else (rf.STRAINS["rve"], rf.SIDE, rf.SIDE)
    hist = c.run(*args, damage0=D if peak > 25 else None)
    first = next((h for h in hist if h["full"] > 0), None)            # first fully separated point
    return dict(kind=kind, peak_T=peak, tg=tg, max_stress_MPa=max(h["stress"] for h in hist) / 1e6,
                open_strain=first and first["strain"], open_stress_MPa=first and first["stress"] / 1e6,
                interface_damaged=float((hot.w * (D > 0)).sum() / hot.w.sum()), max_damage=float(D.max()),
                interface_separated=float(fr.separated_fraction(hot.w, D)))


if __name__ == "__main__":
    rows = []
    for kind in ("rve", "end"):
        for tg in (115.0, 87.0):
            for peak in (25.0, 60.0, 100.0, 130.0, 150.0, 175.0, 200.0):
                rows.append(residual(kind, peak, tg))
                print(rows[-1], flush=True)
    json.dump(rows, open(rf.OUT / "residual.json", "w"), indent=1)

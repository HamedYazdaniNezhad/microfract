"""Hold a mechanical load and ramp the temperature (microwave heating), with irreversible debonding.

Usage: python heating.py KIND LOAD_FRACTION [soft|const]   (load as a fraction of the 25 C peak stress)
"""
import json, sys
import numpy as np
from scipy.sparse.linalg import splu
import fracture as fr
import run_fracture as rf


def _solve(K, f, free, con, ubar):
    lu = splu(K[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True))
    u = np.zeros(K.shape[0])
    u[con] = ubar
    u[free] = lu.solve(f[free] - K[free][:, con] @ ubar)
    return u, lu


def hold_load(kind, load_fraction, follows=True, temps=np.arange(25.0, 110.1, 1.0), max_iter=300, tol=2e-3):
    """Nominal stress is held; the macro strain is found at every step. Returns history and last state."""
    z = np.load(rf.OUT / f"{kind}_soft_25.npz")
    target = load_fraction * max(s["stress"] for s in json.loads(str(z["hist"])))
    if kind == "rve":
        mesh, axisym, height, width = rf.rve()[1], False, rf.SIDE, rf.SIDE
    else:
        mesh, axisym, height, width = rf.end(), True, 60e-6, 15e-6
    D = open_ = None
    hist, frames = [], []
    for T in temps:
        cell = fr.Cell(*mesh, axisym=axisym, T=T, interface=fr.Interface(follows_resin=follows))
        if D is None:
            D, open_ = np.zeros((len(cell.coh), 2)), np.ones((len(cell.coh), 2), bool)
        x, y = cell.nodes[:, 0], cell.nodes[:, 1]
        if axisym:
            fixed = np.r_[2 * np.where(np.isclose(x, 0))[0], 2 * np.where(np.isclose(y, 0))[0] + 1]
            loaded = 2 * np.where(np.isclose(y, height))[0] + 1
            area, length = np.pi * width ** 2, height
        else:
            fixed = np.r_[2 * np.where(np.isclose(x, 0))[0], 2 * np.where(np.isclose(x, 0) & np.isclose(y, 0))[0] + 1]
            loaded = 2 * np.where(np.isclose(x, width))[0]
            area, length = height, width
        con = np.r_[fixed, loaded]
        free = np.setdiff1d(np.arange(cell.ndof), con)
        unit = np.r_[np.zeros(len(fixed)), np.full(len(loaded), length)]
        ok = False
        for it in range(1, max_iter + 1):
            Kc = cell._cohesive_matrix(D, open_)
            K = (cell.Kb + Kc).tocsr()
            u0, lu = _solve(K, cell.fb, free, con, 0 * unit)
            u1 = u0.copy()
            u1[con] = unit
            u1[free] = lu.solve(cell.fb[free] - K[free][:, con] @ unit)
            s0 = (K @ u0 - cell.fb)[loaded].sum() / area
            s1 = (K @ u1 - cell.fb)[loaded].sum() / area
            eps = (target - s0) / (s1 - s0)
            u = u0 + eps * (u1 - u0)
            jump = np.einsum("eqci,ei->eqc", cell.G, u[cell.cd])
            delta = np.hypot(np.clip(jump[..., 0], 0, None), jump[..., 1])
            Dn = np.maximum(D, cell._damage(delta))
            on = jump[..., 0] > 0
            change = np.abs(Dn - D).max()
            flips = (on != open_) & (np.abs(jump[..., 0]) > 1e-10)
            D, open_ = Dn, on
            debond = fr.separated_fraction(cell.w, D)
            started = float((cell.w * (D > 0)).sum() / cell.w.sum())
            if change < tol and not flips.any():
                ok = True
                break
            if debond > 0.9:
                break
        eps_el = np.einsum("mij,mj->mi", cell.B, u[cell.dof]) - cell.eth
        sig = np.einsum("mij,mj->mi", cell.D, eps_el)
        U = 0.5 * (cell.vol * (sig * eps_el).sum(1))
        resin = cell.region < 0
        cell.u, cell.sig, cell.Dmg = u, sig, D
        row = dict(T=float(T), strain=float(eps), stress=float(target), debond=debond, started=started, dmax=float(D.max()),
                   energy_resin=float(U[resin].sum()), energy_fibre=float(U[~resin].sum()), iterations=it, converged=ok)
        hist.append(row)
        state = (cell, fr.resin_energy_density(cell))
        frames.append((state[1].astype(np.float32), D.min(1).astype(np.float32), u.astype(np.float32)))
        if not ok:            # no equilibrium at this load: the interface runs away
            break
    return hist, state, target, frames


if __name__ == "__main__":
    kind, frac = sys.argv[1], float(sys.argv[2])
    law = sys.argv[3] if len(sys.argv) > 3 else "soft"
    hist, (cell, W), target, frames = hold_load(kind, frac, law == "soft")
    np.savez_compressed(rf.OUT / f"heat_{kind}_{law}_{int(100 * frac)}.npz", hist=json.dumps(hist), nodes=cell.nodes, tris=cell.tris,
                        region=cell.region, coh=cell.coh, D=cell.Dmg, u=cell.u, W=W, target=target,
                        W_steps=np.array([f[0] for f in frames]), D_steps=np.array([f[1] for f in frames]), u_steps=np.array([f[2] for f in frames]))
    first = next((s["T"] for s in hist if s["debond"] > 0), None)
    print(f"{kind} {law} load {frac}: stress {target/1e6:.1f} MPa, first separated point at {first}, last T {hist[-1]['T']}, "
          f"debond {hist[-1]['debond']:.2f}, equilibrium {hist[-1]['converged']}")

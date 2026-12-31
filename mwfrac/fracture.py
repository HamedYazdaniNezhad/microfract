"""Thermo-mechanical debonding of fibres in resin with zero-thickness cohesive interfaces.

Two idealisations share one solver (linear triangles, small strain):
  * transverse cross-section with several fibres, generalised plane strain (stands for the middle of
    a fibre, and for continuous unidirectional reinforcement);
  * axisymmetric cell around one fibre end.

The interface crack is sharp: nodes are doubled along the fibre surface and joined by a bilinear
traction-separation law with irreversible damage. The resin is elastic with temperature-dependent
properties; its highest principal stress is reported so matrix cracking can be judged.

Temperature is uniform over a cell (cells are tens of micrometres, temperature varies over millimetres).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import Delaunay

# ---------------------------------------------------------------- materials
T_STRESS_FREE = 80.0          # deg C, cure temperature at which thermal strain is zero (assumed)


@dataclass
class Resin:
    e_glass: float = 3.0e9
    e_rubber: float = 30e6
    nu_glass: float = 0.35
    nu_rubber: float = 0.48
    tg: float = 87.0
    width: float = 5.0        # logistic scale, K
    cte_glass: float = 75e-6
    cte_rubber: float = 180e-6

    def fraction(self, T):
        return 1.0 / (1.0 + np.exp((T - self.tg) / self.width))

    def modulus(self, T):
        return self.e_rubber + (self.e_glass - self.e_rubber) * self.fraction(T)

    def poisson(self, T):
        return self.nu_rubber + (self.nu_glass - self.nu_rubber) * self.fraction(T)

    def thermal_strain(self, T):
        """Integral of the expansion coefficient from the stress-free temperature."""
        def F(t):
            w = self.width
            soft = w * np.logaddexp(0.0, (t - self.tg) / w)      # integral of (1 - fraction)
            return self.cte_glass * t + (self.cte_rubber - self.cte_glass) * soft
        return F(T) - F(T_STRESS_FREE)


@dataclass
class Interface:
    strength: float = 46e6    # Pa
    gc: float = 10.0          # J/m2 (assumed; not measured for this system)
    stiffness: float = 2e17   # Pa/m, stiff enough not to add compliance at a few-micrometre spacing
    follows_resin: bool = True   # strength and toughness fall with the resin modulus (floor 10 %)

    def at(self, T, resin: Resin):
        s = 1.0
        if self.follows_resin:
            s = 0.1 + 0.9 * resin.fraction(T) / resin.fraction(25.0)
        return self.strength * min(s, 1.0), self.gc * min(s, 1.0)


FIBRE = dict(E_axial=230e9, E_trans=15e9, nu_ta=0.02, nu_trans=0.3, G_axial=27e9, cte_axial=-0.4e-6, cte_trans=7e-6)


def fibre_stiffness(axis):
    """4x4 stiffness in (11, 22, 33, gamma12) for a transversely isotropic fibre; axis = 1-based fibre direction."""
    Et, Ea, nt, Ga = FIBRE["E_trans"], FIBRE["E_axial"], FIBRE["nu_trans"], FIBRE["G_axial"]
    nu_at = FIBRE["nu_ta"] * Ea / Et          # major Poisson ratio
    S = np.zeros((3, 3))
    a = axis - 1
    for i in range(3):
        for j in range(3):
            if i == j:
                S[i, i] = 1 / (Ea if i == a else Et)
            elif i == a or j == a:
                S[i, j] = -nu_at / Ea
            else:
                S[i, j] = -nt / Et
    D = np.zeros((4, 4))
    D[:3, :3] = np.linalg.inv(S)
    D[3, 3] = Et / (2 * (1 + nt)) if axis == 3 else Ga
    return D


def iso_stiffness(E, nu):
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    D = np.zeros((4, 4))
    D[:3, :3] = lam
    D[np.arange(3), np.arange(3)] += 2 * mu
    D[3, 3] = mu
    return D


def separated_fraction(w, D):
    """Area fraction of interface that carries no traction (opening past the final value, D = 1)."""
    return float((w * (D >= 1.0)).sum() / w.sum())


# ---------------------------------------------------------------- meshes
def pack_fibres(side, n, radius, gap, seed=1, iters=4000):
    """Random non-overlapping circles inside a square, by repeated pushing apart."""
    rng = np.random.default_rng(seed)
    lo, hi = radius + gap, side - radius - gap
    c = rng.uniform(lo, hi, (n, 2))
    target = 2 * radius + gap
    for _ in range(iters):
        d = c[:, None] - c[None]
        r = np.linalg.norm(d, axis=2) + np.eye(n) * 1e9
        over = np.clip(target - r, 0, None)
        if over.max() < 1e-9:
            return c
        c = np.clip(c + 0.5 * (over[..., None] * d / r[..., None]).sum(1) + rng.normal(0, 0.002 * radius, c.shape), lo, hi)
    raise RuntimeError("could not pack the fibres")


def rve_mesh(side, centres, radius, h):
    """Points on each circle plus guard rings and a hexagonal fill, triangulated; returns nodes, tris, region."""
    nc = max(24, int(2 * np.pi * radius / h))
    th = 2 * np.pi * np.arange(nc) / nc
    ring = np.column_stack([np.cos(th), np.sin(th)])
    half = np.column_stack([np.cos(th + np.pi / nc), np.sin(th + np.pi / nc)])
    pts = [c + radius * ring for c in centres]
    n_edge = nc * len(centres)
    guards = []
    for c in centres:
        guards += [c + (radius - 0.8 * h) * half, c + (radius + 0.8 * h) * half]
    g = np.vstack(guards)
    dist = np.linalg.norm(g[:, None] - centres[None], axis=2) - radius
    g = g[(np.abs(dist).min(1) > 0.6 * h) & (g > 0.3 * h).all(1) & (g < side - 0.3 * h).all(1)]
    m = int(round(side / h))
    edge = np.linspace(0, side, m + 1)
    border = np.unique(np.vstack([np.column_stack([edge, 0 * edge]), np.column_stack([edge, 0 * edge + side]),
                                  np.column_stack([0 * edge, edge]), np.column_stack([0 * edge + side, edge])]), axis=0)
    ys = np.arange(h, side - 0.5 * h, h * np.sqrt(3) / 2)
    hexa = np.vstack([np.column_stack([np.arange(h * (0.5 + 0.5 * (k % 2)), side - 0.5 * h, h), np.full(len(np.arange(h * (0.5 + 0.5 * (k % 2)), side - 0.5 * h, h)), y)]) for k, y in enumerate(ys)])
    dist = np.abs(np.linalg.norm(hexa[:, None] - centres[None], axis=2) - radius).min(1)
    hexa = hexa[dist > 1.4 * h]
    nodes = np.vstack(pts + [border, g, hexa])
    tris = Delaunay(nodes).simplices
    p = nodes[tris]
    area = 0.5 * ((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    tris = np.where((area < 0)[:, None], tris[:, [0, 2, 1]], tris)[np.abs(area) > 1e-4 * h * h]
    cen = nodes[tris].mean(1)
    region = np.full(len(tris), -1)
    for k, c in enumerate(centres):
        region[np.linalg.norm(cen - c, axis=1) < radius] = k
    iface = []
    for k in range(len(centres)):
        ids = k * nc + np.arange(nc)
        iface += [(ids[i], ids[(i + 1) % nc], k) for i in range(nc)]
    assert n_edge <= len(nodes)
    return nodes, tris, region, iface


def end_mesh(R, H, a, z_end, h_min, h_max):
    """Structured (r, z) grid refined near the fibre surface and end."""
    def graded(lo, hi, focus):
        x = [lo]
        while x[-1] < hi - 1e-12:
            step = min(h_max, h_min + 0.18 * min(abs(x[-1] - f) for f in focus))
            x.append(min(hi, x[-1] + step))
        x = np.array(x)
        for f in focus:
            x[np.argmin(np.abs(x - f))] = f
        return np.unique(x)
    r, z = graded(0.0, R, [a]), graded(0.0, H, [z_end])
    nr, nz = len(r), len(z)
    Rg, Zg = np.meshgrid(r, z, indexing="xy")
    nodes = np.column_stack([Rg.ravel(), Zg.ravel()])
    nid = lambda i, j: j * nr + i                                      # noqa: E731
    tris = []
    for j in range(nz - 1):
        for i in range(nr - 1):
            q = (nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1))
            tris += [(q[0], q[1], q[2]), (q[0], q[2], q[3])] if (i + j) % 2 == 0 else [(q[0], q[1], q[3]), (q[1], q[2], q[3])]
    tris = np.array(tris)
    cen = nodes[tris].mean(1)
    region = np.where((cen[:, 0] < a) & (cen[:, 1] < z_end), 0, -1)
    ia, je = np.argmin(np.abs(r - a)), np.argmin(np.abs(z - z_end))
    iface = [(nid(ia, j), nid(ia, j + 1), 0) for j in range(je)]          # lateral surface
    iface += [(nid(i + 1, je), nid(i, je), 0) for i in range(ia)]          # end face
    return nodes, tris, region, iface


def split_interface(nodes, tris, region, iface):
    """Give fibre elements their own copies of the interface nodes; return cohesive elements (a, b, a', b')."""
    nodes = nodes.copy()
    tris = tris.copy()
    ids = np.unique(np.array([[a, b] for a, b, _ in iface]))
    twin = {int(i): len(nodes) + k for k, i in enumerate(ids)}
    nodes = np.vstack([nodes, nodes[ids]])
    for e in np.where(region >= 0)[0]:
        tris[e] = [twin.get(int(v), v) for v in tris[e]]
    coh = np.array([[a, b, twin[int(a)], twin[int(b)]] for a, b, _ in iface])
    return nodes, tris, coh


# ---------------------------------------------------------------- solver
class Cell:
    def __init__(self, nodes, tris, region, iface, axisym, T, resin=Resin(), interface=Interface()):
        nodes, tris, coh = split_interface(nodes, tris, region, iface)
        self.nodes, self.tris, self.coh, self.region, self.axisym = nodes, tris, coh, region, axisym
        self.T, self.resin = T, resin
        self.strength, self.gc = interface.at(T, resin)
        self.k = interface.stiffness
        nn = len(nodes)
        self.ndof = 2 * nn + (0 if axisym else 1)
        p = nodes[tris]
        x, y = p[..., 0], p[..., 1]
        b = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], 1)
        c = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], 1)
        two_a = (x * b).sum(1)
        M = len(tris)
        B = np.zeros((M, 4, 7))
        B[:, 0, 0:6:2] = b / two_a[:, None]
        B[:, 1, 1:6:2] = c / two_a[:, None]
        B[:, 3, 0:6:2] = c / two_a[:, None]
        B[:, 3, 1:6:2] = b / two_a[:, None]
        vol = 0.5 * two_a
        if axisym:            # (r, z, theta): hoop strain u_r / r at the centroid
            rc = x.mean(1)
            B[:, 2, 0:6:2] = 1 / (3 * rc[:, None])
            vol = vol * 2 * np.pi * rc
        else:                 # generalised plane strain: one common out-of-plane strain
            B[:, 2, 6] = 1.0
        D = np.empty((M, 4, 4))
        eth = np.empty((M, 4))
        is_f = region >= 0
        D[~is_f] = iso_stiffness(resin.modulus(T), resin.poisson(T))
        eth[~is_f] = resin.thermal_strain(T) * np.array([1, 1, 1, 0])
        D[is_f] = fibre_stiffness(2 if axisym else 3)
        dT = T - T_STRESS_FREE
        al, at = FIBRE["cte_axial"], FIBRE["cte_trans"]
        eth[is_f] = dT * np.array([at, al, at, 0] if axisym else [at, at, al, 0])
        self.B, self.D, self.eth, self.vol = B, D, eth, vol
        dof = np.empty((M, 7), int)
        dof[:, 0:6:2] = 2 * tris
        dof[:, 1:6:2] = 2 * tris + 1
        dof[:, 6] = 2 * nn if not axisym else 0      # unused column is all zero when axisymmetric
        self.dof = dof
        Ke = vol[:, None, None] * np.einsum("mji,mjk,mkl->mil", B, D, B)
        fe = vol[:, None] * np.einsum("mji,mjk,mk->mi", B, D, eth)
        self.Kb = sp.csr_matrix((Ke.ravel(), (np.repeat(dof, 7, 1).ravel(), np.tile(dof, (1, 7)).ravel())), shape=(self.ndof,) * 2)
        self.fb = np.bincount(dof.ravel(), fe.ravel(), self.ndof)
        # cohesive geometry: two Gauss points per element
        a, bb = nodes[coh[:, 0]], nodes[coh[:, 1]]
        t = bb - a
        L = np.linalg.norm(t, axis=1)
        t = t / L[:, None]
        n = np.column_stack([t[:, 1], -t[:, 0]])
        fib_nodes = np.zeros(nn, bool)
        fib_nodes[tris[is_f].ravel()] = True
        # make the normal point from the fibre into the resin
        owner = {}
        for tr in tris[is_f]:
            for i, j in ((0, 1), (1, 2), (2, 0)):
                owner[frozenset((int(tr[i]), int(tr[j])))] = tr
        for e in range(len(coh)):
            own = owner[frozenset((int(coh[e, 2]), int(coh[e, 3])))]
            if np.dot(nodes[own].mean(0) - a[e], n[e]) > 0:
                n[e] = -n[e]
        self.cn, self.ct, self.cl = n, t, L
        gp = np.array([0.5 - 0.5 / np.sqrt(3), 0.5 + 0.5 / np.sqrt(3)])
        self.gp = gp
        G = np.zeros((len(coh), 2, 2, 8))           # element, gauss point, (normal, tangential), 8 dofs
        for q, s in enumerate(gp):
            for k, (idx, sign, N) in enumerate(((0, -1, 1 - s), (1, -1, s), (2, 1, 1 - s), (3, 1, s))):
                col = slice(2 * idx, 2 * idx + 2)        # order: resin a, resin b, fibre a, fibre b
                G[:, q, 0, col] = -sign * N * n
                G[:, q, 1, col] = -sign * N * t
        self.G = G
        w = 0.5 * L[:, None] * np.ones((1, 2))
        if axisym:
            w = w * 2 * np.pi * np.abs(a[:, 0:1] + gp[None, :] * (bb[:, 0:1] - a[:, 0:1]))
        self.w = w
        cd = np.empty((len(coh), 8), int)
        cd[:, 0::2] = 2 * coh
        cd[:, 1::2] = 2 * coh + 1
        self.cd = cd

    def _cohesive_matrix(self, D, open_):
        kn = self.k * np.where(open_, 1 - D, 1.0)          # full stiffness in compression
        ks = self.k * (1 - D)
        kk = np.stack([kn, ks], 2) * self.w[..., None]
        Ke = np.einsum("eqci,eqc,eqcj->eij", self.G, kk + 1e-9 * self.k * self.w[..., None], self.G)
        cd = self.cd
        return sp.csr_matrix((Ke.ravel(), (np.repeat(cd, 8, 1).ravel(), np.tile(cd, (1, 8)).ravel())), shape=(self.ndof,) * 2)

    def _damage(self, delta):
        d0 = self.strength / self.k
        df = max(2 * self.gc / self.strength, 1.01 * d0)
        with np.errstate(divide="ignore", invalid="ignore"):
            D = np.where(delta > d0, df * (delta - d0) / (delta * (df - d0)), 0.0)
        return np.clip(D, 0.0, 1.0)

    def run(self, strains, height, width, max_iter=200, tol=2e-3, stop_drop=0.5, damage0=None):
        """Stretch the cell (x for a cross-section, z for a fibre end) and follow debonding.

        strains are measured from the load-free state at this temperature."""
        nodes, nn = self.nodes, len(self.nodes)
        x, y = nodes[:, 0], nodes[:, 1]
        if self.axisym:
            fixed = np.r_[2 * np.where(np.isclose(x, 0))[0], 2 * np.where(np.isclose(y, 0))[0] + 1]
            loaded = 2 * np.where(np.isclose(y, height))[0] + 1
            area = np.pi * width ** 2
            length = height
        else:
            fixed = np.r_[2 * np.where(np.isclose(x, 0))[0], 2 * np.where(np.isclose(x, 0) & np.isclose(y, 0))[0] + 1]
            loaded = 2 * np.where(np.isclose(x, width))[0]
            area = height            # per unit thickness
            length = width
        con = np.r_[fixed, loaded]
        free = np.setdiff1d(np.arange(self.ndof), con)
        D = np.zeros((len(self.coh), 2)) if damage0 is None else damage0.copy()      # damage from earlier heating
        open_ = np.ones((len(self.coh), 2), bool)
        # macro strain at which the bonded cell carries no load (thermal contraction or expansion)
        K0 = (self.Kb + self._cohesive_matrix(D, open_)).tocsr()
        lu = splu(K0[free][:, free].tocsc())
        ends = []
        for e0 in (0.0, 0.01):
            ubar = np.r_[np.zeros(len(fixed)), np.full(len(loaded), e0 * length)]
            u0 = np.zeros(self.ndof)
            u0[con] = ubar
            u0[free] = lu.solve(self.fb[free] - K0[free][:, con] @ ubar)
            ends.append((K0 @ u0 - self.fb)[loaded].sum() / area)
        eps_free = -0.01 * ends[0] / (ends[1] - ends[0])
        self.eps_free = eps_free
        u = np.zeros(self.ndof)
        out, peak = [], 0.0
        for eps in strains:
            ubar = np.r_[np.zeros(len(fixed)), np.full(len(loaded), (eps_free + eps) * length)]
            for it in range(1, max_iter + 1):
                K = (self.Kb + self._cohesive_matrix(D, open_)).tocsr()
                rhs = self.fb[free] - K[free][:, con] @ ubar
                u = np.zeros(self.ndof)
                u[con] = ubar
                u[free] = splu(K[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True)).solve(rhs)
                jump = np.einsum("eqci,ei->eqc", self.G, u[self.cd])
                delta = np.hypot(np.clip(jump[..., 0], 0, None), jump[..., 1])
                Dn = np.maximum(D, self._damage(delta))
                on = jump[..., 0] > 0
                change = np.abs(Dn - D).max()
                flips = (on != open_) & (np.abs(jump[..., 0]) > 1e-10)
                D, open_ = Dn, on
                if change < tol and not flips.any():
                    break
            R = self.Kb @ u - self.fb + self._cohesive_matrix(D, open_) @ u
            stress = R[loaded].sum() / area
            eps_el = np.einsum("mij,mj->mi", self.B, u[self.dof]) - self.eth
            sig = np.einsum("mij,mj->mi", self.D, eps_el)
            U = 0.5 * (self.vol * (sig * eps_el).sum(1)).sum()
            m = self.region < 0
            s1 = 0.5 * (sig[m, 0] + sig[m, 1]) + np.hypot(0.5 * (sig[m, 0] - sig[m, 1]), sig[m, 3])
            s1 = np.maximum(s1, sig[m, 2])
            debond, started = separated_fraction(self.w, D), float((self.w * (D > 0)).sum() / self.w.sum())
            out.append(dict(strain=float(eps), dmax=float(D.max()), full=float((D >= 1).any()), stress=float(stress), energy=float(U), debond=debond,
                            started=started,
                            damage=float((self.w * D).sum() / self.w.sum()), matrix_s1=float(np.quantile(s1, 0.999)),
                            iterations=it, converged=it < max_iter))
            peak = max(peak, stress)
            if peak > 0 and stress < stop_drop * peak and debond > 0.02:
                break
        self.u, self.Dmg, self.sig = u, D, sig
        return out


def resin_energy_density(cell):
    eps_el = np.einsum("mij,mj->mi", cell.B, cell.u[cell.dof]) - cell.eth
    return 0.5 * (cell.sig * eps_el).sum(1)

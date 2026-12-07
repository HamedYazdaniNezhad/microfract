"""MICRO-FRACT Tier 1: network topology metrics from a LAMMPS data file.

Used to compare networks cured with the field on, with the field off, and with
the thermal-twin heat schedule (cases 2 and 4). Hydrogens are dropped (mass
< 1.5) so that the metrics describe the heavy-atom backbone.

Metrics
  gel_fraction     largest connected cluster / heavy atoms
  cycle_rank       bonds - atoms + components  (independent loops)
  dangling_ends    heavy atoms with exactly one heavy neighbour
  strand lengths   graph distance from each crosslink to its k nearest
                   crosslinks (bonds), summarised by mean / median / 10th pct.
                   Short strands carry load first (shortest-path picture of
                   network fracture nucleation).

    python network_topology.py cured_a095.data --crosslink-types 3 --k 3
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, asdict

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, shortest_path


def read_lammps_data(path: str):
    """Minimal reader: Masses, Atoms (full or molecular style: id mol type ...), Bonds."""
    with open(path) as fh:
        lines = [ln.split("#")[0].rstrip() for ln in fh]
    sections, cur = {}, None
    keys = {"Masses", "Atoms", "Bonds", "Velocities", "Angles", "Dihedrals", "Impropers",
            "Pair Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs"}
    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        if s in keys:
            cur = s
            sections[cur] = []
            continue
        if cur:
            sections[cur].append(s.split())
    masses = {int(r[0]): float(r[1]) for r in sections.get("Masses", [])}
    atoms = {int(r[0]): int(r[2]) for r in sections["Atoms"]}          # id -> type
    bonds = np.array([[int(r[2]), int(r[3])] for r in sections.get("Bonds", [])], dtype=int)
    return masses, atoms, bonds


@dataclass
class Topology:
    heavy_atoms: int
    bonds: int
    components: int
    gel_fraction: float
    cycle_rank: int
    dangling_ends: int
    crosslinks: int
    strand_mean: float
    strand_median: float
    strand_p10: float


def analyse(masses, atoms, bonds, crosslink_types=(), k=3, max_sources=2000, seed=0) -> Topology:
    heavy = sorted(a for a, t in atoms.items() if masses.get(t, 99.0) >= 1.5)
    index = {a: i for i, a in enumerate(heavy)}
    hb = np.array([[index[a], index[b]] for a, b in bonds if a in index and b in index], dtype=int)
    n = len(heavy)
    if hb.size == 0:
        raise ValueError("no heavy-atom bonds found")
    adj = coo_matrix((np.ones(2 * len(hb)), (np.r_[hb[:, 0], hb[:, 1]], np.r_[hb[:, 1], hb[:, 0]])),
                     shape=(n, n)).tocsr()
    ncomp, labels = connected_components(adj, directed=False)
    gel = np.bincount(labels).max() / n
    degree = np.asarray((adj > 0).sum(axis=1)).ravel()
    xl = np.array([index[a] for a in heavy if atoms[a] in set(crosslink_types) and degree[index[a]] >= 3])
    strands = np.array([np.nan])
    if xl.size > k:
        rng = np.random.default_rng(seed)
        src = xl if xl.size <= max_sources else rng.choice(xl, max_sources, replace=False)
        dist = shortest_path(adj, directed=False, unweighted=True, indices=src)[:, xl]
        dist[dist == 0] = np.inf                       # exclude self
        dist.sort(axis=1)
        strands = dist[:, :k][np.isfinite(dist[:, :k])]
    return Topology(n, len(hb), int(ncomp), float(gel), int(len(hb) - n + ncomp),
                    int((degree == 1).sum()), int(xl.size),
                    float(np.mean(strands)), float(np.median(strands)), float(np.percentile(strands, 10)))


def _main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("data_file")
    ap.add_argument("--crosslink-types", default="", help="comma-separated atom types of crosslink atoms (e.g. amine N)")
    ap.add_argument("--k", type=int, default=3)
    args = ap.parse_args()
    types = [int(t) for t in args.crosslink_types.split(",") if t]
    topo = analyse(*read_lammps_data(args.data_file), crosslink_types=types, k=args.k)
    for key, val in asdict(topo).items():
        print(f"{key:15s} {val}")


if __name__ == "__main__":
    _main()

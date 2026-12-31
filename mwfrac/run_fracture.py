"""Run the debonding cases and save histories and end states (resumable)."""
import json, sys
from pathlib import Path
import numpy as np
import fracture as fr

SIDE, RAD = 40e-6, 3.5e-6
OUT = Path(__file__).parent / "out"
OUT.mkdir(exist_ok=True)
STRAINS = {"rve": np.arange(0.00025, 0.0201, 0.0005), "end": np.arange(0.0005, 0.0405, 0.001)}


def rve(h=0.5e-6, seed=3):
    centres = fr.pack_fibres(SIDE, 22, RAD, 0.6e-6, seed=seed)
    return centres, fr.rve_mesh(SIDE, centres, RAD, h)


def end(h_min=0.25e-6):
    return fr.end_mesh(15e-6, 60e-6, RAD, 30e-6, h_min, 6 * h_min)


def run(tag, kind, T, follows, strength=46e6, gc=10.0, h=None, seed=3):
    f = OUT / f"{tag}.npz"
    if f.exists():
        return
    itf = fr.Interface(strength=strength, gc=gc, follows_resin=follows)
    if kind == "rve":
        _, mesh = rve(h or 0.5e-6, seed)
        cell = fr.Cell(*mesh, axisym=False, T=T, interface=itf)
        hist = cell.run(STRAINS["rve"], SIDE, SIDE)
    else:
        mesh = end(h or 0.25e-6)
        cell = fr.Cell(*mesh, axisym=True, T=T, interface=itf)
        hist = cell.run(STRAINS["end"], 60e-6, 15e-6)
    np.savez_compressed(f, hist=json.dumps(hist), nodes=cell.nodes, tris=cell.tris, region=cell.region, coh=cell.coh,
                        D=cell.Dmg, u=cell.u, W=fr.resin_energy_density(cell), eps_free=cell.eps_free)
    pk = max(hist, key=lambda s: s["stress"])
    print(f"{tag:28s} peak {pk['stress']/1e6:6.1f} MPa at {pk['strain']:.4f}  debond(end) {hist[-1]['debond']:.2f} "
          f"unconverged {sum(not s['converged'] for s in hist)}", flush=True)


def all_cases():
    for T in (25, 60, 75, 87, 100):
        for follows, law in ((True, "soft"), (False, "const")):
            for kind in ("end", "rve"):
                yield dict(tag=f"{kind}_{law}_{T}", kind=kind, T=T, follows=follows)


if __name__ == "__main__":
    for c in all_cases():
        run(**c)

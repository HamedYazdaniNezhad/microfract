"""Command-line entry point: `microfract <command>` or `python -m microfract <command>`."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from . import __version__

ROOT = Path(__file__).resolve().parents[1]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="microfract", description="MICRO-FRACT: microwave field-to-fracture models for polymer composites.")
    ap.add_argument("--version", action="version", version=f"MICRO-FRACT {__version__}")
    sub = ap.add_subparsers(dest="cmd")
    g = sub.add_parser("gui", help="open the interactive explorer in your web browser (default)")
    g.add_argument("--port", type=int, default=8765)
    g.add_argument("--no-browser", action="store_true", help="start the server without opening a browser")
    r = sub.add_parser("reproduce", help="recompute the paper's results")
    r.add_argument("--out", default="paper_outputs")
    r.add_argument("--phasefield", action="store_true", help="also run the 21 phase-field cases (about 10 min)")
    f = sub.add_parser("figures", help="plain versions of the paper's data panels")
    f.add_argument("--out", default="paper_outputs")
    sub.add_parser("test", help="run the test suite (needs pytest)")
    sub.add_parser("info", help="print version, paths and module list")
    a = ap.parse_args(argv)
    cmd = a.cmd or "gui"
    if cmd == "gui":
        from .server import serve
        serve(getattr(a, "port", 8765), open_browser=not getattr(a, "no_browser", False))
    elif cmd == "reproduce":
        from reproduce import run_all
        sys.argv = ["run_all", "--out", a.out] + (["--phasefield"] if a.phasefield else [])
        run_all.main()
    elif cmd == "figures":
        from reproduce import make_figures
        sys.argv = ["make_figures", "--out", a.out]
        make_figures.main()
    elif cmd == "test":
        raise SystemExit(subprocess.call([sys.executable, "-m", "pytest", "-q", str(ROOT / "tests")], cwd=ROOT))
    elif cmd == "info":
        import microfract_em, microfract_frac, microfract_proc, microfract_bridge
        print(f"MICRO-FRACT {__version__}\nsource: {ROOT}\nmodules: microfract_em, microfract_proc, microfract_frac, microfract_bridge, fbg, reproduce")


def gui_main():
    main(["gui"])

"""Build the stand-alone executable for the system you run this on.

    python packaging/build_executable.py

Needs: pip install .[build]  (PyInstaller cannot cross-compile, so build Windows executables on Windows,
macOS ones on macOS). The result is dist/MICRO-FRACT/ plus a zip of it ready to share.
"""
import platform
import shutil
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
subprocess.check_call([sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean", str(root / "packaging" / "microfract.spec")], cwd=root)
name = {"Windows": "windows", "Darwin": "macos", "Linux": "linux"}.get(platform.system(), platform.system().lower())
arch = platform.machine().lower()
zipbase = root / "dist" / f"MICRO-FRACT-{name}-{arch}"
shutil.make_archive(str(zipbase), "zip", root / "dist", "MICRO-FRACT")
print(f"Built {root / 'dist' / 'MICRO-FRACT'} and {zipbase}.zip")

# PyInstaller recipe for the stand-alone MICRO-FRACT executable.
# Build on the target system (Windows, macOS or Linux):   pip install .[build]   then   pyinstaller packaging/microfract.spec
# Output: dist/MICRO-FRACT (folder with MICRO-FRACT.exe on Windows, MICRO-FRACT on macOS/Linux).
from pathlib import Path
from PyInstaller.utils.hooks import collect_submodules

root = Path(SPECPATH).parent
hidden = []
for pkg in ("microfract", "microfract_em", "microfract_proc", "microfract_frac", "microfract_bridge", "fbg", "reproduce"):
    hidden += collect_submodules(pkg)

a = Analysis([str(root / "packaging" / "launcher.py")], pathex=[str(root)],
             datas=[(str(root / "microfract" / "webapp"), "microfract/webapp")],
             hiddenimports=hidden + ["scipy.special.cython_special"], excludes=["tkinter", "PyQt5", "PySide6", "IPython"])
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="MICRO-FRACT", console=True)
coll = COLLECT(exe, a.binaries, a.datas, name="MICRO-FRACT")

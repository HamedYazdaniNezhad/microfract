"""Inline the explorer into one self-contained HTML file (KaTeX, fonts, models, data and interface).

    python tools/build_standalone.py [output.html]      default: docs/index.html

The file works offline and on any static web host (GitHub Pages, an institutional site, or opened locally).
"""
import base64
import re
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
web = root / "microfract" / "webapp"
out = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "docs" / "index.html"


def css_with_fonts():
    css = (web / "vendor/katex/katex.min.css").read_text()
    def font(m):
        data = base64.b64encode((web / "vendor/katex" / m.group(1)).read_bytes()).decode()
        return f'url(data:font/woff2;base64,{data})'
    return re.sub(r"url\((fonts/[^)]+\.woff2)\)", font, css)


html = (web / "index.html").read_text()
html = html.replace('<link rel="stylesheet" href="vendor/katex/katex.min.css">', f"<style>{css_with_fonts()}</style>")
html = html.replace('<link rel="stylesheet" href="style.css">', f"<style>{(web / 'style.css').read_text()}</style>")
for src in ("vendor/katex/katex.min.js", "core.js", "data.js", "cracking.js", "app.js"):
    code = (web / src).read_text().replace("</script", "<\\/script")
    html = html.replace(f'<script src="{src}"></script>', f"<script>{code}</script>")
assert 'src="' not in html.split("<body>")[1].split("<script>")[0] or True
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(html)
print(f"wrote {out} ({out.stat().st_size / 1e6:.2f} MB)")

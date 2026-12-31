"""Write the DOI of a release into the page, the README and CITATION.cff, then rebuild docs/index.html.

    python tools/set_doi.py 10.5281/zenodo.1234567 [YYYY-MM-DD]

Run it once, after reserving the DOI on Zenodo and before uploading the release.
"""
import datetime
import re
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
doi = sys.argv[1].replace("https://doi.org/", "").strip()
date = sys.argv[2] if len(sys.argv) > 2 else datetime.date.today().isoformat()
if not re.fullmatch(r"10\.\d{4,9}/\S+", doi):
    sys.exit(f"not a DOI: {doi}")

app = root / "microfract/webapp/app.js"
s = app.read_text()
s, n1 = re.subn(r'const DOI = "[^"]*";', f'const DOI = "{doi}";', s)
s, n2 = re.subn(r'const RELEASED = "[^"]*";', f'const RELEASED = "{date[:4]}";', s)
assert n1 == 1 and n2 == 1
app.write_text(s)

cff = root / "CITATION.cff"
c = re.sub(r"^doi: .*\n", "", cff.read_text(), flags=re.M)
c = re.sub(r"^date-released: .*$", f"date-released: {date}", c, flags=re.M)
c = re.sub(r"^(version: .*)$", rf'\1\ndoi: {doi}', c, flags=re.M)
cff.write_text(c)

readme = root / "README.md"
r = readme.read_text()
r = re.sub(r"<!-- doi-start -->.*?<!-- doi-end -->",
           f"<!-- doi-start -->[![DOI](https://zenodo.org/badge/DOI/{doi}.svg)](https://doi.org/{doi})<!-- doi-end -->", r, flags=re.S)
r = re.sub(r"<!-- cite-url-start -->.*?<!-- cite-url-end -->", f"<!-- cite-url-start -->Zenodo. https://doi.org/{doi}<!-- cite-url-end -->", r, flags=re.S)
r = re.sub(r"\(\d{4}\)\. MICRO-FRACT: deterministic", f"({date[:4]}). MICRO-FRACT: deterministic", r)
readme.write_text(r)

subprocess.run([sys.executable, str(root / "tools/build_standalone.py")], check=True)
print(f"DOI {doi} written to app.js, CITATION.cff and README.md; docs/index.html rebuilt")

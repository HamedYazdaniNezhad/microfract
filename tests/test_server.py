"""Local explorer server: serves the page, reports the engine, and runs the boundary-element model."""
import json
import threading
import urllib.request

import pytest

from microfract.server import make_server


@pytest.fixture(scope="module")
def url():
    srv = make_server(0)
    th = threading.Thread(target=srv.serve_forever, daemon=True)
    th.start()
    yield f"http://127.0.0.1:{srv.server_address[1]}"
    srv.shutdown()
    srv.server_close()


def get(u):
    with urllib.request.urlopen(u, timeout=30) as r:
        return r.status, r.read()


def post(u, obj):
    req = urllib.request.Request(u, data=json.dumps(obj).encode(), headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def test_page_and_assets(url):
    for path in ("/", "/core.js", "/app.js", "/data.js", "/cracking.js", "/style.css", "/vendor/katex/katex.min.js", "/vendor/katex/katex.min.css"):
        code, body = get(url + path)
        assert code == 200 and len(body) > 100, path


def test_ping(url):
    code, body = get(url + "/api/ping")
    j = json.loads(body)
    assert code == 200 and j["engine"] is True


def test_bem_matches_table(url):
    code, j = post(url + "/api/bem", {"h_over_a": 30})
    assert code == 200
    assert abs(j["FEF"] / 27.657 - 1) < 1e-3          # tabulated value in microfract_em.fibre_line


def test_bad_input_is_rejected(url):
    code, j = post(url + "/api/bem", {"h_over_a": -1})
    assert code == 400 and "error" in j

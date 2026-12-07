"""Local web server for the MICRO-FRACT explorer: serves the page and runs the heavy models on request.
Binds to 127.0.0.1 only."""
from __future__ import annotations

import json
import threading
import webbrowser
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from pathlib import Path

from . import __version__, engine

WEBAPP = Path(str(resources.files("microfract") / "webapp"))
MAX_BODY = 1 << 16


class Handler(SimpleHTTPRequestHandler):
    server_version = f"MICRO-FRACT/{__version__}"

    def log_message(self, fmt, *args):          # quiet console
        pass

    def _json(self, code, obj):
        body = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path.split("?")[0] in ("/api/ping", "/api/ping/"):
            return self._json(200, {"engine": True, "version": __version__})
        if self.path in ("", "/"):
            self.path = "/index.html"
        return super().do_GET()

    def do_POST(self):
        n = int(self.headers.get("Content-Length", 0))
        if n > MAX_BODY:
            return self._json(413, {"error": "request too large"})
        try:
            p = json.loads(self.rfile.read(n) or b"{}")
            route = self.path.split("?")[0].rstrip("/")
            if route == "/api/bem":
                return self._json(200, engine.bem(p["h_over_a"]))
            if route == "/api/phasefield":
                return self._json(200, engine.phasefield(p))
            return self._json(404, {"error": "unknown endpoint"})
        except (KeyError, ValueError, TypeError) as e:
            return self._json(400, {"error": str(e)})
        except Exception as e:                    # report solver failures to the page
            return self._json(500, {"error": f"{type(e).__name__}: {e}"})


def make_server(port: int = 0) -> ThreadingHTTPServer:
    return ThreadingHTTPServer(("127.0.0.1", port), partial(Handler, directory=str(WEBAPP)))


def serve(port: int = 8765, open_browser: bool = True) -> None:
    try:
        srv = make_server(port)
    except OSError:
        srv = make_server(0)                       # port taken: pick a free one
    url = f"http://127.0.0.1:{srv.server_address[1]}/"
    print(f"MICRO-FRACT {__version__} explorer running at {url}\nPress Ctrl+C to stop.", flush=True)
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()

"""Render the self-contained interactive viewer.

The viewer is a single HTML file: one ``<canvas>`` with virtualised rows, the
compact JSON payload inlined in a ``<script type="application/json">`` block and
a JS mirror of :func:`synowl.synteny.classify` so the distance-cutoff slider
re-classifies thousands of genomes without a Python round trip.
"""

from __future__ import annotations

import json
import os
from typing import Dict, Optional

TEMPLATE_NAME = "viewer_template.html"
APP_TEMPLATE_NAME = "app_template.html"


def template_path() -> str:
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), TEMPLATE_NAME)


def app_template_path() -> str:
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), APP_TEMPLATE_NAME)


def viewer_parts() -> tuple:
    """Split the viewer template into (style, body, js).

    The local app reuses the viewer verbatim rather than maintaining a second
    copy: it splices these three pieces into its own page and calls the same
    ``wireOnce()`` / ``bootViewer(payload)`` entry points.
    """
    text = open(template_path(), "r", encoding="utf-8").read()
    style = text.split("<style>", 1)[1].split("</style>", 1)[0]
    body = text.split("<!--VIEWER_BODY_START-->", 1)[1].split("<!--VIEWER_BODY_END-->", 1)[0]
    js = text.split("/*VIEWER_JS_START*/", 1)[1].split("/*VIEWER_JS_END*/", 1)[0]
    return style, body, js


def build_app_page() -> str:
    """The single-page local app: setup screen + the viewer, in one document."""
    style, body, js = viewer_parts()
    body = body.replace("__TITLE__", '<span id="vtitle">Synteny</span>')
    page = open(app_template_path(), "r", encoding="utf-8").read()
    return (
        page.replace("/*__VIEWER_STYLE__*/", style)
        .replace("<!--__VIEWER_BODY__-->", body)
        .replace("/*__VIEWER_JS__*/", js)
    )


def _escape_for_script(text: str) -> str:
    """Make a JSON blob safe inside a <script> element."""
    return text.replace("</", "<\\/").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")


def render_viewer(
    payload: Dict,
    out_path: str,
    *,
    title: str = "Gene neighbourhood synteny",
    mode: str = "inline",
    data_url: str = "synteny.json",
) -> str:
    """Write ``out_path``.

    ``mode='inline'`` embeds the payload (works from ``file://``).
    ``mode='external'`` fetches ``data_url`` instead, which needs a web server
    (``synowl serve``) but keeps the HTML tiny for very large datasets.
    """
    with open(template_path(), "r", encoding="utf-8") as handle:
        template = handle.read()

    if mode == "external":
        template = template.replace(
            '<script id="synteny-data" type="application/json">__SYNTENY_DATA__</script>', ""
        )
        template = template.replace(
            'const DATA = JSON.parse(document.getElementById("synteny-data").textContent);',
            "const DATA = (function(){var x=new XMLHttpRequest();"
            "x.open('GET'," + json.dumps(data_url) + ",false);x.send();"
            "return JSON.parse(x.responseText);})();",
        )
    else:
        blob = _escape_for_script(json.dumps(payload, separators=(",", ":")))
        template = template.replace("__SYNTENY_DATA__", blob)

    template = template.replace("__TITLE__", title)

    os.makedirs(os.path.dirname(os.path.abspath(out_path)) or ".", exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        handle.write(template)
    return out_path


def serve(directory: str, port: int = 8765, open_browser: bool = True) -> None:
    """Serve ``directory`` over HTTP (needed only for ``--viewer-mode external``)."""
    import functools
    import http.server
    import socketserver
    import threading
    import webbrowser

    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=directory)
    socketserver.TCPServer.allow_reuse_address = True
    with socketserver.TCPServer(("127.0.0.1", port), handler) as httpd:
        url = f"http://127.0.0.1:{port}/viewer.html"
        print(f"Serving {directory} at {url}  (Ctrl-C to stop)")
        if open_browser:
            threading.Timer(0.6, lambda: webbrowser.open(url)).start()
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nstopped")

"""
chunya as an installable web app (no Python needed to use it).

    build(dir)   writes a static folder: index.html (everything inline), manifest, service worker, icons.
                 Host it anywhere over https (e.g. GitHub Pages) or on localhost.
    serve()      builds into ~/.cache/chunya/app, serves it on http://localhost:8711 and opens the browser,
                 where Chrome/Edge offer "Install Chunya". The installed app then runs offline from its cache.
"""
import hashlib
import json
import shutil
from pathlib import Path

from ._page import _STATIC, page_options, render

PORT = 8711
CACHE_DIR = Path.home() / ".cache" / "chunya" / "app"
ICONS = ("icon-192.png", "icon-512.png")
MOYO = ("moyo-wasm.js", "moyo_wasm_bg.wasm", "moyo-LICENSE-MIT.txt")  # space groups of opened files (spglib's moyo)
# "Open with chunya" (File Handling API): extensions only; POSCAR, CHGCAR... (no extension) are dropped or opened with ⌘O
EXTENSIONS = [".cif", ".mcif", ".vasp", ".poscar", ".contcar", ".xdatcar", ".xyz", ".extxyz", ".cube", ".cub", ".grd", ".traj"]

HEAD = """
<link rel="manifest" href="manifest.webmanifest">
<meta name="theme-color" content="#1f2125">
<link rel="apple-touch-icon" href="icon-192.png">
<script src="moyo-wasm.js"></script>
"""

SW = """// chunya service worker: the app works offline from this cache; a new build (new cache name) replaces it
const CACHE = "chunya-__VERSION__";
const FILES = ["./", "index.html", "manifest.webmanifest", "icon-192.png", "icon-512.png", "moyo-wasm.js", "moyo_wasm_bg.wasm"];
self.addEventListener("install", e => { e.waitUntil(caches.open(CACHE).then(c => c.addAll(FILES))); self.skipWaiting(); });
self.addEventListener("activate", e => {
  e.waitUntil(caches.keys().then(ks => Promise.all(ks.filter(k => k.startsWith("chunya-") && k !== CACHE).map(k => caches.delete(k))))
    .then(() => self.clients.claim()));
});
self.addEventListener("fetch", e => {
  if (e.request.method !== "GET") return;
  if (e.request.mode === "navigate") {  // pages: the network first (a newer app, or another chunya page on this port)
    e.respondWith(fetch(e.request).catch(() => caches.match("index.html")));
    return;
  }
  e.respondWith(caches.match(e.request, {ignoreSearch: true}).then(r => r || fetch(e.request)));
});
"""


def manifest():
    return {
        "name": "Chunya", "short_name": "Chunya",
        "description": "Molecular and crystal structures, polyhedra, isosurfaces and trajectories",
        "start_url": "./", "scope": "./", "display": "standalone",
        "background_color": "#1f2125", "theme_color": "#1f2125",
        "icons": [{"src": f"icon-{n}.png", "sizes": f"{n}x{n}", "type": "image/png", "purpose": "any"} for n in (192, 512)],
        "file_handlers": [{"action": "./", "accept": {"application/octet-stream": EXTENSIONS},
                           "icons": [{"src": "icon-192.png", "sizes": "192x192", "type": "image/png"}]}],
        "launch_handler": {"client_mode": "focus-existing"},
    }


def build(outdir):
    """Write the app (index.html, manifest.webmanifest, sw.js, icons) to `outdir`; returns its path."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    payload = {"tabs": [], "opts": page_options(), "app": True}
    html = render(payload, head=HEAD)
    version = hashlib.sha256(html.encode() + b"".join((_STATIC / f).read_bytes() for f in MOYO)).hexdigest()[:12]
    (out / "index.html").write_text(html)
    (out / "manifest.webmanifest").write_text(json.dumps(manifest(), indent=1))
    (out / "sw.js").write_text(SW.replace("__VERSION__", version))
    for f in ICONS + MOYO:
        shutil.copy(_STATIC / f, out / f)
    return out


def _serve(root, port, open_browser, message, tries=20):
    """Serve the folder `root` on http://localhost:<port> (the next free port if taken) until Ctrl-C."""
    import http.server
    import webbrowser

    class Handler(http.server.SimpleHTTPRequestHandler):
        extensions_map = {**http.server.SimpleHTTPRequestHandler.extensions_map,
                          ".webmanifest": "application/manifest+json", ".js": "text/javascript",
                          ".wasm": "application/wasm"}

        def __init__(self, *a, **kw):
            super().__init__(*a, directory=str(root), **kw)

        def log_message(self, *a):  # quiet
            pass

    for p in range(port, port + tries):
        try:
            httpd = http.server.ThreadingHTTPServer(("127.0.0.1", p), Handler)
            break
        except OSError:
            continue
    else:
        raise SystemExit(f"chunya: ports {port}-{port + tries - 1} are all in use")
    url = f"http://localhost:{httpd.server_address[1]}/"  # port 0: any free one
    with httpd:
        print(message.format(url=url), flush=True)
        if open_browser:
            webbrowser.open(url)
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            pass


def serve(port=PORT, open_browser=True, directory=None):
    """Build the app and serve it on http://localhost:<port> until Ctrl-C (install it from the browser)."""
    root = build(directory or CACHE_DIR)
    _serve(root, port, open_browser, "chunya app: {url}  (install it from the browser's address bar; Ctrl-C stops the "
                                     "server,\nthe installed app keeps working offline)")


def serve_files(files, port=8712, open_browser=True, **options):
    """One page with a tab per file, served on http://localhost:<port> until Ctrl-C: for browsers that cannot open
    local pages (an editor's preview pane, a remote machine through a forwarded port)."""
    import tempfile

    from ._page import view

    names, tabs = set(), {}
    for f in files:
        name, k = Path(f).name, 2
        while name in names:  # two POSCARs from different folders: POSCAR, POSCAR (2)
            name, k = f"{Path(f).name} ({k})", k + 1
        names.add(name)
        tabs[name] = str(f)
    v = view(tabs if len(tabs) > 1 else (next(iter(tabs.values())) if tabs else None), **options)
    root = Path(tempfile.mkdtemp(prefix="chunya-"))
    (root / "index.html").write_text(v.html)
    _serve(root, port, open_browser, "chunya: {url}  (" + (", ".join(tabs) or "empty page") + "; Ctrl-C stops)")

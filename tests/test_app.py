import json
import re

from ase.build import bulk

import chunya
from chunya.__main__ import main
from chunya._app import build


def test_build_app(tmp_path):
    out = build(tmp_path / "app")
    files = sorted(p.name for p in out.iterdir())
    assert files == ["icon-192.png", "icon-512.png", "index.html", "manifest.webmanifest", "moyo-LICENSE-MIT.txt",
                     "moyo-wasm.js", "moyo_wasm_bg.wasm", "sw.js"]
    m = json.loads((out / "manifest.webmanifest").read_text())
    assert m["display"] == "standalone" and {i["sizes"] for i in m["icons"]} == {"192x192", "512x512"}
    assert ".cif" in m["file_handlers"][0]["accept"]["application/octet-stream"]
    html = (out / "index.html").read_text()
    assert '<link rel="manifest" href="manifest.webmanifest">' in html and '"app":true' in html
    assert '<script src="moyo-wasm.js"></script>' in html and "moyo_wasm_bg.wasm" in (out / "sw.js").read_text()
    assert "cdn.jsdelivr" not in html  # offline: 3Dmol inline
    sw = (out / "sw.js").read_text()
    assert 'e.request.mode === "navigate"' in sw  # pages network-first: another chunya page on this port is not hidden
    v1 = re.search(r'CACHE = "(chunya-\w+)"', sw).group(1)
    assert v1 != "chunya-__VERSION__"


def test_pages_are_not_the_app():
    html = chunya.view(bulk("Cu")).html
    assert "manifest.webmanifest" not in html and '"app":true' not in html
    assert '<script src="moyo-wasm.js">' not in html  # spglib (Python) gives their space groups
    assert "<!--app--><!--/app-->" in html  # the slot a saved page drops


def test_cli_build_app(tmp_path, capsys):
    main(["--build-app", str(tmp_path / "a")])
    assert (tmp_path / "a" / "index.html").exists() and str(tmp_path / "a") in capsys.readouterr().out
    main([str(tmp_path / "missing.cif")] if False else ["-o", str(tmp_path / "e.html")])
    assert "chunya" in (tmp_path / "e.html").read_text()


def test_viewer_reads_the_address(tmp_path):
    html = (build(tmp_path / "app") / "index.html").read_text()
    for key in ('Q.getAll("file")', 'Q.getAll("add")', 'Q.get("supercell")', 'Q.get("panel")'):
        assert key in html


def test_cli_serve(tmp_path):
    """chunya --serve FILE FILE: one page, a tab per file, on localhost."""
    import subprocess
    import sys
    import urllib.request
    from pathlib import Path

    from ase.io import write

    write(tmp_path / "Cu.cif", bulk("Cu", cubic=True))
    (tmp_path / "b").mkdir()
    write(tmp_path / "b" / "Cu.cif", bulk("Cu"))  # same name: shown as "Cu.cif (2)"
    src = str(Path(__file__).parents[1] / "src")
    proc = subprocess.Popen([sys.executable, "-m", "chunya", "--serve", "--no-browser", "--port", "0",
                             str(tmp_path / "Cu.cif"), str(tmp_path / "b" / "Cu.cif")],
                            stdout=subprocess.PIPE, text=True, env={**__import__("os").environ, "PYTHONPATH": src})
    try:
        line = proc.stdout.readline()
        url = re.search(r"http://localhost:(\d+)/", line)
        assert url and int(url.group(1)) > 0, line
        html = urllib.request.urlopen(url.group(0), timeout=10).read().decode()
        assert '"title":"Cu.cif"' in html and '"title":"Cu.cif (2)"' in html
    finally:
        proc.terminate()
        proc.wait(timeout=10)

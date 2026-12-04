"""Speed and memory of the page in a real browser, for trajectories (Playwright + Chromium or Google Chrome).

The Python tests only time building the page. A trajectory's cost is in the browser: each frame step rebuilds
the structure, and "show all frames" adds thousands of overlay atoms. This test opens generated trajectories
and measures what a user feels: time to the first render, ticking "show all frames", frame steps with and
without it, and the JS heap after many steps. Skipped when Playwright or a browser is not available.

    pytest tests/test_perf_browser.py -s          # prints the numbers
"""
import json
import os
import shutil
import time
from pathlib import Path

import numpy as np
import pytest

pw = pytest.importorskip("playwright.sync_api")
import chunya  # noqa: E402

CHROME_CANDIDATES = [os.environ.get("CHUNYA_CHROME", ""), "/opt/pw-browsers/chromium",
                     "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                     shutil.which("chromium") or "", shutil.which("google-chrome") or ""]

# (atoms per frame, frames): the case that froze the panel, and a bigger one
CASES = {"md_192x126": ((2, 2, 6), 126), "md_768x200": ((4, 4, 6), 200)}
LIMITS = {"first_render_s": 8.0, "toggle_ms": 600, "frame_ms": 150, "frame_all_ms": 200, "heap_growth_mb": 60}


def trajectory(path: Path, rep: tuple, nframes: int) -> Path:
    from ase.build import bulk
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io import write
    base = bulk("MgO", "rocksalt", a=4.21, cubic=True).repeat(rep)   # 8 atoms per cubic cell
    rng = np.random.default_rng(0)
    frames = []
    for k in range(nframes):
        a = base.copy()
        a.positions += rng.normal(0, 0.08, a.positions.shape)
        a.calc = SinglePointCalculator(a, energy=-1.0 * k, forces=rng.normal(0, 0.1, (len(a), 3)))
        frames.append(a)
    write(path, frames, format="extxyz")
    return path


def launch(p):
    for exe in CHROME_CANDIDATES:
        if exe and Path(exe).exists():
            return p.chromium.launch(executable_path=exe, headless=True,
                                     args=["--enable-precise-memory-info", "--js-flags=--expose-gc"])
    try:
        return p.chromium.launch(headless=True, args=["--enable-precise-memory-info", "--js-flags=--expose-gc"])
    except Exception as e:
        pytest.skip(f"no browser for Playwright: {e}")


MEASURE = r"""async () => {
  const heap = () => { if (window.gc) window.gc(); return performance.memory.usedJSHeapSize / 1e6; };
  const steps = (n) => { const a = []; for (let i = 0; i < n; i++) { const t = performance.now(); setFrame(T.fi + 1); a.push(performance.now() - t); }
                         a.sort((x, y) => x - y); return a[Math.floor(n / 2)]; };
  const out = {atoms: T.frames[0].symbols.length, frames: T.frames.length, build_ms: window.timing.build_ms};
  steps(3); out.frame_ms = steps(20);
  const h0 = heap();
  const c = document.getElementById('t_all'); let t = performance.now(); c.checked = true; c.onchange();
  out.toggle_ms = performance.now() - t; out.all_frames_note = document.getElementById('allnote').textContent;
  steps(15); const h1 = heap(); out.all_frames_heap_mb = h1 - h0;   // after the recent-frames cache is full
  out.frame_all_ms = steps(30); steps(30);
  out.heap_growth_mb = heap() - h1;          // after 60 more frame steps: must not keep growing
  return out;
}"""


@pytest.mark.parametrize("case", list(CASES))
def test_trajectory_page_stays_responsive(tmp_path, case):
    rep, nframes = CASES[case]
    t = time.perf_counter()
    html = chunya.view(trajectory(tmp_path / f"{case}.extxyz", rep, nframes)).html
    py_s = time.perf_counter() - t
    page_file = tmp_path / f"{case}.html"
    page_file.write_text(html)
    with pw.sync_playwright() as p:
        browser = launch(p)
        page = browser.new_page(viewport={"width": 1200, "height": 800})
        t = time.perf_counter()
        page.goto(page_file.as_uri())
        page.wait_for_function("window.timing && window.timing.build_ms > 0 && typeof T !== \"undefined\" && T && T.frames.length", timeout=60000)
        first_render_s = time.perf_counter() - t
        r = page.evaluate(MEASURE)
        browser.close()
    r.update(case=case, python_build_s=round(py_s, 2), page_mb=round(len(html) / 1e6, 2), first_render_s=round(first_render_s, 2))
    print("\n" + json.dumps({k: round(v, 1) if isinstance(v, float) else v for k, v in r.items()}))
    assert r["first_render_s"] < LIMITS["first_render_s"]
    assert r["toggle_ms"] < LIMITS["toggle_ms"], r
    assert r["frame_ms"] < LIMITS["frame_ms"], r
    assert r["frame_all_ms"] < LIMITS["frame_all_ms"], r
    assert r["heap_growth_mb"] < LIMITS["heap_growth_mb"], r

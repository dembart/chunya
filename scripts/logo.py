"""chunya logo: the paper cut-out clown, in the app's colors.

    python scripts/logo.py   # writes logo.png and the app icons in src/chunya/static
"""
import numpy as np
from PIL import Image, ImageDraw, ImageFilter

S = 2048
BG = "#1f2125"          # app background
GREEN = "#7fd1a4"       # accent (dark theme)
GREEN_D = "#2f8f63"     # accent (light theme)
PAPER = "#e6e6e6"       # foreground grey-white
GREY = "#9aa0a6"        # muted grey
INK = "#1f2125"
rng = np.random.default_rng(7)


def curve(points, n=400, wobble=0.004, closed=True):
    """Smooth closed Catmull-Rom curve through control points, with a little paper-cut wobble."""
    P = np.array(points, float)
    if closed:
        P = np.vstack([P[-1], P, P[0], P[1]])
    out = []
    for i in range(1, len(P) - 2):
        p0, p1, p2, p3 = P[i - 1], P[i], P[i + 1], P[i + 2]
        for t in np.linspace(0, 1, n // (len(P) - 3), endpoint=False):
            t2, t3 = t * t, t * t * t
            out.append(0.5 * ((2 * p1) + (-p0 + p2) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t2 + (-p0 + 3 * p1 - 3 * p2 + p3) * t3))
    out = np.array(out)
    # low-frequency wobble along the normal, like scissors
    k = len(out)
    phase = rng.uniform(0, 2 * np.pi, 3)
    s = np.linspace(0, 2 * np.pi, k, endpoint=False)
    w = wobble * (np.sin(3 * s + phase[0]) + 0.6 * np.sin(7 * s + phase[1]) + 0.3 * np.sin(13 * s + phase[2]))
    d = np.roll(out, -1, 0) - np.roll(out, 1, 0)
    nrm = np.stack([d[:, 1], -d[:, 0]], 1)
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-12
    out = out + nrm * w[:, None]
    return [(x * S, y * S) for x, y in out]


def blob(cx, cy, rx, ry, n=10, irr=0.06, rot=0.0):
    a = np.linspace(0, 2 * np.pi, n, endpoint=False) + rot
    r = 1 + rng.uniform(-irr, irr, n)
    return [(cx + rx * r[i] * np.cos(a[i]), cy + ry * r[i] * np.sin(a[i])) for i in range(n)]


# ---- shapes (unit square), back to front
collar = [(0.30, 0.93), (0.40, 0.89), (0.50, 0.905), (0.62, 0.885), (0.70, 0.93), (0.70, 1.08), (0.30, 1.08)]
face = [(0.29, 0.645), (0.36, 0.622), (0.48, 0.615), (0.60, 0.622), (0.675, 0.645),  # brow line under the hat
        (0.705, 0.652), (0.74, 0.662), (0.752, 0.685), (0.735, 0.71), (0.70, 0.722),   # right ear flap
        (0.69, 0.80), (0.635, 0.875), (0.50, 0.905), (0.365, 0.875), (0.305, 0.80),
        (0.29, 0.722), (0.255, 0.71), (0.238, 0.685), (0.25, 0.662), (0.27, 0.652)]    # left ear flap
hat = [(0.43, 0.06), (0.47, 0.085), (0.50, 0.19), (0.535, 0.32), (0.58, 0.445),
       (0.665, 0.55), (0.65, 0.625), (0.50, 0.645), (0.34, 0.64), (0.30, 0.605),
       (0.365, 0.53), (0.395, 0.42), (0.405, 0.30), (0.405, 0.17)]
dots = [blob(0.455, 0.185, 0.036, 0.040, rot=0.3), blob(0.465, 0.335, 0.048, 0.045, rot=1.1),
        blob(0.40, 0.535, 0.048, 0.050, rot=0.7), blob(0.555, 0.545, 0.052, 0.048, rot=2.0)]
mouth = [(0.37, 0.765), (0.48, 0.772), (0.61, 0.758), (0.59, 0.812), (0.50, 0.838), (0.41, 0.825)]
eyes = [blob(0.415, 0.705, 0.017, 0.017, n=8, irr=0.08), blob(0.565, 0.70, 0.017, 0.017, n=8, irr=0.08)]

im = Image.new("RGBA", (S, S), BG)
shadow = Image.new("L", (S, S), 0)
sd = ImageDraw.Draw(shadow)
layers = [(collar, GREY), (face, PAPER), (hat, GREEN)]
polys = [(curve(p, wobble=0.003), c) for p, c in layers]
off = int(S * 0.010)
for pts, _ in polys:  # one soft shadow under the paper pieces
    sd.polygon([(x + off * 0.6, y + off) for x, y in pts], fill=150)
shadow = shadow.filter(ImageFilter.GaussianBlur(S * 0.008))
im.paste(Image.new("RGBA", (S, S), (0, 0, 0, 255)), (0, 0), shadow)
d = ImageDraw.Draw(im)
for pts, c in polys:
    d.polygon(pts, fill=c)
# a faint fold line on the collar, like the taped paper of the original
d.line([(0.50 * S, 0.905 * S), (0.505 * S, 1.0 * S)], fill="#8a9096", width=int(S * 0.004))
for b in dots:
    d.polygon(curve(b, n=120, wobble=0.0015), fill=GREEN_D)
d.polygon(curve(mouth, n=200, wobble=0.002), fill=GREEN_D)
for b in eyes:
    d.polygon(curve(b, n=60, wobble=0.0), fill=INK)
    ex, ey = np.mean(b, axis=0)
    d.ellipse([(ex - 0.006) * S, (ey - 0.007) * S, (ex - 0.001) * S, (ey - 0.002) * S], fill="#5a5f66")

# rounded app-icon corners
mask = Image.new("L", (S, S), 0)
ImageDraw.Draw(mask).rounded_rectangle([0, 0, S - 1, S - 1], radius=int(S * 0.22), fill=255)
icon = Image.new("RGBA", (S, S), (0, 0, 0, 0))
icon.paste(im, (0, 0), mask)
from pathlib import Path

root = Path(__file__).resolve().parents[1]
static = root / "src" / "chunya" / "static"
small = lambda n: icon.resize((n, n), Image.Resampling.LANCZOS)
small(512).save(root / "logo.png")
small(512).save(static / "icon-512.png")
small(192).save(static / "icon-192.png")
small(64).save(static / "favicon-64.png")  # inlined into every page by _page.render
print("logo.png, icon-512.png, icon-192.png, favicon-64.png")

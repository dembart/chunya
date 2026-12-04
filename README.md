<img src="logo.png" width="196" alt="Chunya" style="display: block; margin: 0 auto;">


# Chunya

Interactive viewer for molecules, crystals, and atomic trajectories in Jupyter
and the browser. Explore bonds, coordination polyhedra, and isosurfaces, or save
a self-contained HTML page for offline viewing.

## Install

Install from GitHub with Python 3.9 or newer and Git.

```sh
python -m pip install "git+https://github.com/dembart/chunya.git"
```

The optional pymatgen extra is available from GitHub too.

```sh
python -m pip install "chunya[pymatgen] @ git+https://github.com/dembart/chunya.git"
```

You can also install from an existing checkout.

```sh
python -m pip install .
```

## Quick start

Open a structure from the command line, save an HTML page, or compare files in separate tabs.

```sh
chunya LiFePO4.cif
chunya POSCAR -o structure.html
chunya --serve POSCAR CONTCAR
```

In Jupyter, leave `view(atoms)` as the last expression in a cell to display it
inline. Use `.save()` to write a standalone page.

```python
from ase.build import bulk
from chunya import view

atoms = bulk("Cu", "fcc", a=3.61)
view(atoms, supercell=(2, 2, 2)).save("copper.html")
```

Common inputs include CIF, POSCAR/CONTCAR, XYZ/Extended XYZ, ASE `.traj`,
XDATCAR, and OUTCAR. For isosurfaces, use cube, GRD, CHGCAR, or LOCPOT files,
or pass a NumPy grid from Python. The Python API also accepts ASE `Atoms`,
pymatgen `Structure`, and lists of frames.

## In the viewer

- Drag files into the viewer to open structures, add frames, or overlay isosurfaces.
- Use **Layers** to control atoms, bonds, and polyhedra. Use the ruler and angle
  tools to measure the structure.
- Step through trajectories with **←** and **→**. Press **Space** to play or pause.
- Right-click to save a PNG, export the current frame or full trajectory, or save
  all tabs as a single HTML page.

## Browser app

Run `chunya --app` and choose **Install Chunya** in Chrome or Edge. The installed
app works offline. To build a static copy for hosting, run
`chunya --build-app site/chunya`.

## Coding agents

The [shared Chunya skill](skills/chunya/SKILL.md) is discoverable by Codex in this
checkout. To install it for use across projects, run this from the checkout and
choose your agent.

```sh
gh skill install . chunya --from-local --scope user
```

Invoke it with `$chunya` in Codex or `/chunya` in Claude Code.

## Development

```sh
python -m pip install -e '.[test]'
python -m pytest
```

The JavaScript tests use Node.js when available.

## License

Chunya is [MIT licensed](LICENSE). The bundled 3Dmol.js library is
[BSD-3-Clause licensed](src/chunya/static/3Dmol-LICENSE.txt).

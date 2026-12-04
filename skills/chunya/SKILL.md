---
name: chunya
description: Open, inspect, or compare molecular and crystal structures in Chunya. Use for interactive previews or shareable HTML from structure files, trajectories, volumetric grids, ASE Atoms, or pymatgen structures.
---

# Chunya structure viewer

Use Chunya when the user asks to see or inspect a structure, compare structure files,
step through a trajectory, or look at an isosurface. If a task only produces structure
files, offer a preview when it would help the user inspect the result.

## Open an interactive preview

- Check for `chunya` on the active environment's PATH. `python -m chunya` is equivalent.
  When working from this checkout with dependencies available, use
  `PYTHONPATH=src python -m chunya` from the repository root to preview the current source.
  If the environment needs an installation, the checkout supports `python -m pip install .`.
- Run the server in a background terminal session. Pass absolute paths for the files to
  open. Each path gets its own tab, which is useful for comparing an initial and relaxed
  structure.

  ```bash
  chunya --serve --no-browser --port 8712 /absolute/path/POSCAR /absolute/path/CONTCAR
  ```

- Open the loopback URL printed by the server. Chunya may use the next port if the requested
  one is occupied. Use the harness's browser preview when available and keep the tab open
  for the user. A terminal-only session can give the user the verified URL or provide a
  standalone HTML file.
- Verify that the expected tabs or frames loaded before reporting success. The header
  shows atom count, symmetry when available, and cell volume for crystals. Inspect the
  rendered scene when the question concerns a feature such as coordination or an
  isosurface. Keep the server running while the preview is in use.
- For a remote host, forward the actual bound port to the browser machine. For example,
  `ssh -N -L 8712:127.0.0.1:8712 host` exposes a remote viewer on local port 8712.

For an empty app where the user can drop files, run `chunya --app --no-browser` and open the
printed URL. To export a single structure as offline HTML, run
`chunya /absolute/path/POSCAR -o structure.html`.

## Use with Python

`chunya.view(atoms)` displays inline in Jupyter. Use `chunya.view(atoms).save("structure.html")`
for a standalone page. Pass a dict such as `chunya.view({"Initial": initial, "Relaxed": relaxed})`
for named tabs. For structure and grid overlays in the same tab, use
`chunya.view(atoms, volume=grid_path, level=0.05)`.

CIF, POSCAR/CONTCAR, and XYZ are common structure inputs. XDATCAR, OUTCAR, ASE `.traj`,
and multi-frame Extended XYZ open with a frame slider. Chunya's **Save trajectory…**
context-menu action exports the loaded frames with available energies and forces.
Python `view()` can reduce long trajectories through `frames` or `max_frames`. Check the
loaded count when the user needs every frame, and set `max_frames` accordingly.

For the starting view, use `--theme` or `--style` on the CLI. The served page also
accepts `?supercell=2,2,1&along=c` for a tiled cell and a view along the c axis.

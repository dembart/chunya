"""
chunya: interactive crystal-structure viewer for Jupyter and the browser.

    import chunya
    chunya.view("LiFePO4.cif")                       # inline in Jupyter
    chunya.view(atoms, supercell=(1, 2, 2), theme="light")
    chunya.view("CHGCAR", level=0.05)                # structure + isosurface
    chunya.view("XDATCAR", frames=slice(0, None, 10))  # trajectory with a frame slider
    chunya.view(atoms).save("page.html")             # standalone page (works offline)

The page shows the unit cell, atoms (VESTA colors), bonds and coordination polyhedra following VESTA's
default rules, optional isosurfaces of volumetric data, and measures distances, angles and polyhedra.
3Dmol.js (BSD-3-Clause) is bundled and embedded in every page.
"""
from ._page import View, view

__all__ = ["view", "View"]
__version__ = "0.1.0"

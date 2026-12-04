from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, molecule
from ase.io import write

from chunya._inputs import load, read_volume, volume_grid
from conftest import DATA, write_chgcar


def test_atoms_and_files(lfp, tmp_path):
    frames, grid = load(lfp)
    assert len(frames) == 1 and frames[0] is lfp and grid is None
    frames, _ = load(DATA / "LiFePO4.cif")
    assert len(frames[0]) == 28
    write(tmp_path / "POSCAR", lfp, format="vasp")
    frames, _ = load(str(tmp_path / "POSCAR"))
    assert frames[0].get_chemical_formula() == lfp.get_chemical_formula()


def test_missing_file():
    with pytest.raises(FileNotFoundError):
        load("nope.cif")


def test_wrong_type():
    with pytest.raises(TypeError):
        load(42)


def test_pymatgen_keeps_oxidation_states():
    pytest.importorskip("pymatgen")
    from pymatgen.core import Structure

    s = Structure.from_file(DATA / "LiFePO4.cif")
    s.add_oxidation_state_by_element({"Li": 1, "Fe": 2, "P": 5, "O": -2})
    (a,), _ = load(s)
    assert len(a) == 28
    assert sorted(set(a.arrays["oxi_states"])) == [-2, 1, 2, 5]


def test_trajectories(tmp_path):
    traj = [bulk("Cu", cubic=True) for _ in range(5)]
    for k, a in enumerate(traj):
        a.positions[0, 0] += 0.1 * k
    assert len(load(traj)[0]) == 5
    write(tmp_path / "t.extxyz", traj)
    assert len(load(tmp_path / "t.extxyz")[0]) == 5
    assert len(load(tmp_path / "t.extxyz", slice(0, None, 2))[0]) == 3
    (f,), _ = load(tmp_path / "t.extxyz", 3)
    assert np.isclose(f.positions[0, 0], 0.3)
    assert len(load(tmp_path / "t.extxyz", [0, 4])[0]) == 2
    write(tmp_path / "XDATCAR", traj, format="vasp-xdatcar")
    assert len(load(tmp_path / "XDATCAR")[0]) == 5
    with pytest.raises(ValueError):
        load([])


def test_cube_and_chgcar(lfp, tmp_path):
    rng = np.random.default_rng(0)
    data = rng.random((6, 7, 8))
    write(tmp_path / "x.cube", lfp, data=data)
    frames, grid = load(tmp_path / "x.cube")
    assert len(frames[0]) == 28 and np.allclose(grid, data)
    assert np.allclose(volume_grid(tmp_path / "x.cube"), data)

    write_chgcar(tmp_path / "CHGCAR", lfp, data)
    frames, grid = read_volume(tmp_path / "CHGCAR")
    assert np.allclose(grid, data, atol=1e-6)  # density (file values / V), as ASE reads it


def test_volume_grid_checks():
    assert volume_grid(None) is None
    with pytest.raises(ValueError):
        volume_grid(np.zeros((3, 3)))


def test_molecule():
    (m,), _ = load(molecule("H2O"))
    assert isinstance(m, Atoms) and len(m) == 3


def test_chgcar_channels(lfp, tmp_path):
    from chunya._inputs import read_volume

    total, mag = np.full((4, 5, 6), 2.0), np.full((4, 5, 6), 0.5)
    write_chgcar(tmp_path / "CHGCAR", lfp, total, mag)
    assert np.allclose(read_volume(tmp_path / "CHGCAR")[1], 2.0)
    assert np.allclose(read_volume(tmp_path / "CHGCAR", "magnetization")[1], 0.5)
    assert np.allclose(read_volume(tmp_path / "CHGCAR", "up")[1], 1.25) and np.allclose(read_volume(tmp_path / "CHGCAR", "down")[1], 0.75)
    with pytest.raises(ValueError, match="channel 'mz'"):
        read_volume(tmp_path / "CHGCAR", "mz")
    # (no ASE cross-check: ASE 3.23 cannot read spin-polarized CHGCARs; the JS and Python readers are checked together)


REAL_SPIN_CHGCAR = Path.home() / "Downloads/chargemol_09_26_2017/examples_to_run/LiMn2O4_VASP_collinear_magnetism_example/CHGCAR"


@pytest.mark.skipif(not REAL_SPIN_CHGCAR.exists(), reason="the chargemol LiMn2O4 example is not on this machine")
def test_real_spin_polarized_chgcar():
    from chunya._inputs import read_chgcar

    atoms, ch = read_chgcar(REAL_SPIN_CHGCAR)  # VASP 5, collinear spins (ferrimagnetic Mn); ASE 3.23 cannot read it
    V = atoms.get_volume()
    assert atoms.get_chemical_formula() == "Li8Mn16O32" and sorted(ch) == ["magnetization", "total"]
    assert np.isclose(ch["total"].mean() * V, 328.0, atol=1e-3) and np.isclose(ch["magnetization"].mean() * V, 4.968, atol=1e-3)

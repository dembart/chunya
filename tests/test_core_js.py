"""The page's JS core (parsers, neighbors, bonds, polyhedra, hulls) against ase / scipy references, under node."""
import json
from collections import Counter

import numpy as np
import pytest
from ase.build import bulk, molecule
from ase.io import read, write
from ase.neighborlist import neighbor_list

from chunya._vesta import VESTA_POLYHEDRA
from conftest import DATA, write_chgcar


def same_sites(xyz_a, xyz_b, cell, tol=1e-3):
    """Same set of sites, modulo order and lattice translations."""
    inv = np.linalg.inv(np.asarray(cell))
    fa, fb = np.asarray(xyz_a) @ inv, np.asarray(xyz_b) @ inv
    if len(fa) != len(fb):
        return False
    for f in fa:
        d = fb - f
        d -= np.round(d)
        if np.min(np.linalg.norm(d @ cell, axis=1)) > tol:
            return False
    return True


def reference_polyhedra(atoms):
    """(element, CN) counts of VESTA polyhedra computed with ase (as chunya did in Python)."""
    sym = np.array(atoms.get_chemical_symbols())
    rules = {c: {l: d for l, d in r.items() if l in set(sym)} for c, r in VESTA_POLYHEDRA.items() if c in set(sym)}
    rules = {c: r for c, r in rules.items() if r}
    i, j, d = neighbor_list("ijd", atoms, max(x for r in rules.values() for x in r.values()))
    out = Counter()
    for c in np.flatnonzero(np.isin(sym, list(rules))):
        cn = sum(1 for k in np.flatnonzero(i == c) if sym[j[k]] in rules[sym[c]] and d[k] <= rules[sym[c]][sym[j[k]]])
        if cn >= 4:
            out[(str(sym[c]), cn)] += 1
    return out


@pytest.mark.parametrize("name", ["LiFePO4.cif", "LiFePO4_Pnma.cif"])
def test_cif_and_polyhedra(js, name):
    ref = read(DATA / name)
    (f,) = js("file", DATA / name)["frames"]
    assert Counter(f["symbols"]) == Counter(ref.get_chemical_symbols())
    assert np.allclose(f["cell"], ref.cell, atol=1e-6)
    assert same_sites(f["xyz"], ref.positions, ref.cell)
    assert Counter((p["elem"], p["cn"]) for p in f["polyhedra"]) == reference_polyhedra(ref)
    assert len(f["bonds"]) == 4 * 6 + 4 * 6 + 4 * 4  # Li-O, Fe-O, P-O
    assert f["data"]["oxi_states"].count(-2) == 16
    from scipy.spatial import ConvexHull

    for p in f["polyhedra"]:  # hull volumes and shapes: octahedra and tetrahedra
        assert p["nfaces"] == {6: 8, 4: 4}[p["cn"]] and p["nedges"] == {6: 12, 4: 6}[p["cn"]]
    vols = sorted(round(p["volume"], 4) for p in f["polyhedra"] if p["elem"] == "Fe")
    fe = [i for i, s in enumerate(ref.get_chemical_symbols()) if s == "Fe"]
    i, j, D = neighbor_list("ijD", ref, 2.447)
    ref_vols = sorted(round(ConvexHull(ref.positions[c] + D[i == c][[ref[x].symbol == "O" for x in j[i == c]]]).volume, 4) for c in fe)
    assert np.allclose(vols, ref_vols, atol=1e-3)


def test_cif_symmetry_ops_and_quotes(js, tmp_path):
    cif = tmp_path / "nacl.cif"
    cif.write_text("""data_NaCl
_cell_length_a 5.64(1)
_cell_length_b 5.64
_cell_length_c 5.64
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F m -3 m'
loop_
_space_group_symop_operation_xyz
x,y,z
x,y+1/2,z+1/2
x+1/2,y,z+1/2
x+1/2,y+1/2,z
-x,-y,-z
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na+ 0 0 0
Cl1 Cl- 0.5 0.5 0.5
""")
    (f,) = js("file", cif)["frames"]
    assert Counter(f["symbols"]) == {"Na": 4, "Cl": 4}
    assert same_sites(f["xyz"], bulk("NaCl", "rocksalt", a=5.64, cubic=True).positions, np.eye(3) * 5.64)
    assert f["data"]["site"][:1] == ["Na1"] and set(f["data"]["oxi_states"]) == {1, -1}


def test_poscar_xdatcar_xyz(js, lfp, tmp_path):
    write(tmp_path / "POSCAR", lfp, format="vasp", direct=True)
    (f,) = js("file", tmp_path / "POSCAR")["frames"]
    assert f["symbols"] == lfp.get_chemical_symbols() and np.allclose(f["xyz"], lfp.positions, atol=1e-5)
    write(tmp_path / "CONTCAR", lfp, format="vasp", direct=False)
    (f,) = js("file", tmp_path / "CONTCAR")["frames"]
    assert np.allclose(f["xyz"], lfp.positions, atol=1e-5)

    traj = [lfp.copy() for _ in range(3)]
    for k, a in enumerate(traj):
        a.positions[0] += 0.1 * k
    write(tmp_path / "XDATCAR", traj, format="vasp-xdatcar")
    r = js("file", tmp_path / "XDATCAR")
    assert r["kind"] == "xdatcar" and len(r["frames"]) == 3
    assert np.allclose(r["frames"][2]["xyz"][0], traj[2].positions[0], atol=1e-5)

    for a in traj:
        a.set_array("charge", np.arange(len(a), dtype=float))
    write(tmp_path / "t.extxyz", traj, format="extxyz")
    r = js("file", tmp_path / "t.extxyz")
    assert len(r["frames"]) == 3 and r["frames"][0]["periodic"]
    assert np.allclose(r["frames"][1]["cell"], lfp.cell) and r["frames"][1]["data"]["charge"][5] == 5
    mol = molecule("CH3CH2OH")
    (tmp_path / "m.xyz").write_text(f"{len(mol)}\nethanol\n" + "".join(f"{a.symbol} {a.x} {a.y} {a.z}\n" for a in mol))
    (m,) = js("file", tmp_path / "m.xyz")["frames"]
    assert not m["periodic"] and Counter(m["symbols"]) == {"H": 6, "C": 2, "O": 1}
    assert len(m["bonds"]) == 8  # covalent fallback: 5 C-H, C-C, C-O, O-H


def test_cube_and_chgcar(js, lfp, tmp_path):
    data = np.random.default_rng(0).random((5, 6, 7))
    write(tmp_path / "x.cube", lfp, data=data)
    r = js("file", tmp_path / "x.cube")
    assert r["volume"]["n"] == [5, 6, 7] and np.allclose(r["volume"]["values"], data.ravel(), atol=1e-5)
    assert np.allclose(r["volume"]["cell"], lfp.cell, atol=1e-4)
    assert same_sites(r["frames"][0]["xyz"], lfp.positions, lfp.cell)

    write_chgcar(tmp_path / "CHGCAR", lfp, data)
    r = js("file", tmp_path / "CHGCAR")
    from ase.calculators.vasp import VaspChargeDensity

    ref = VaspChargeDensity(str(tmp_path / "CHGCAR")).chg[-1]
    assert np.allclose(ref, data)
    assert r["volume"]["n"] == [5, 6, 7] and np.allclose(r["volume"]["values"], ref.ravel(), rtol=1e-5)


@pytest.mark.parametrize("case", ["lfp", "skewed", "small", "molecule"])
def test_neighbors_match_ase(js, lfp, tmp_path, case):
    if case == "lfp":
        atoms, cutoff = lfp, 3.2
    elif case == "skewed":  # oblique cell, atoms outside the cell
        atoms = bulk("Cu", "fcc", a=3.6)
        atoms = atoms.repeat((2, 1, 1))
        atoms.positions += [5.0, -3.0, 1.0]
        cutoff = 4.0
    elif case == "small":  # cutoff larger than the cell: several images of the same atom
        atoms, cutoff = bulk("Al", "fcc", a=4.05), 6.0
    else:
        atoms, cutoff = molecule("C6H6"), 2.5
    periodic = bool(atoms.pbc.any())
    f = {"xyz": atoms.positions.tolist(), "cell": np.asarray(atoms.cell).tolist() if periodic else None,
         "periodic": periodic, "cutoff": cutoff, "symbols": atoms.get_chemical_symbols()}
    (tmp_path / "f.json").write_text(json.dumps(f))
    got = sorted((i, j, round(d, 5)) for i, j, d in js("neighbors", tmp_path / "f.json"))
    i, j, d = neighbor_list("ijd", atoms, cutoff)
    ref = sorted((int(a), int(b), round(float(c), 5)) for a, b, c in zip(i, j, d))
    assert got == ref


def test_hull(js, tmp_path):
    from scipy.spatial import ConvexHull

    pts = np.random.default_rng(3).normal(size=(9, 3))
    (tmp_path / "p.json").write_text(json.dumps(pts.tolist()))
    h = js("hull", tmp_path / "p.json")
    ch = ConvexHull(pts)
    assert np.isclose(h["volume"], ch.volume) and h["nfaces"] == len(ch.simplices)
    cube = [[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    (tmp_path / "c.json").write_text(json.dumps(cube))
    h = js("hull", tmp_path / "c.json")
    assert np.isclose(h["volume"], 1) and h["nedges"] == 12 and h["nfaces"] == 12  # square faces: 2 triangles, 4 edges
    (tmp_path / "flat.json").write_text(json.dumps([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]]))
    assert js("hull", tmp_path / "flat.json") is None


def test_grd(js, lfp, tmp_path):
    data = np.random.default_rng(2).random((5, 6, 7))
    par = lfp.cell.cellpar()
    (tmp_path / "x.grd").write_text("# made by hand\n" + " ".join(map(str, par)) + "\n5 6 7\n"
                                    + "\n".join("%.8g" % v for v in data.ravel()) + "\n")
    r = js("file", tmp_path / "x.grd")
    assert r["kind"] == "grd" and r["frames"][0]["symbols"] == [] and r["volume"]["n"] == [5, 6, 7]
    assert np.allclose(r["volume"]["values"], data.ravel(), atol=1e-6)
    assert np.allclose(r["volume"]["cell"], lfp.cell, atol=1e-6)  # orthorhombic: same orientation as ASE


def frame_json(tmp_path, atoms):
    periodic = bool(atoms.pbc.any())
    f = {"symbols": atoms.get_chemical_symbols(), "xyz": atoms.positions.tolist(),
         "cell": np.asarray(atoms.cell).tolist() if periodic else None, "periodic": periodic}
    p = tmp_path / f"{atoms.get_chemical_formula()}.json"
    p.write_text(json.dumps(f))
    return p


@pytest.mark.parametrize("name, pg", [("LiFePO4.cif", "mmm"), ("LiFePO4_Pnma.cif", "mmm")])
def test_crystal_point_group(js, name, pg):
    (s,) = js("summary", DATA / name)
    assert s["pointgroup"] == pg and s["system"] == "orthorhombic" and s["natoms"] == 28 and s["Z"] == 4
    assert np.isclose(s["volume"], read(DATA / name).get_volume())
    assert s["spacegroup"] == ("Pnma (62)" if "Pnma" in name else None)  # a P1 listing does not claim its group


@pytest.mark.parametrize("make, pg", [
    (lambda: bulk("NaCl", "rocksalt", a=5.64), "m-3m"),                 # primitive fcc cell (needs reduction)
    (lambda: bulk("NaCl", "rocksalt", a=5.64, cubic=True), "m-3m"),
    (lambda: bulk("Si", "diamond", a=5.43), "m-3m"),
    (lambda: bulk("Ti", "hcp", a=2.95, c=4.68), "6/mmm"),
    (lambda: bulk("ZnO", "wurtzite", a=3.25, c=5.2), "6mm"),
    (lambda: bulk("Sn", "bct", a=5.8, c=3.18), "4/mmm"),
])
def test_point_groups_vs_spglib(js, tmp_path, make, pg):
    atoms = make()
    import spglib
    ds = spglib.get_symmetry_dataset((atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers), symprec=0.01)
    ref = ds.pointgroup if hasattr(ds, "pointgroup") else ds["pointgroup"]
    (s,) = js("summary", frame_json(tmp_path, atoms))
    assert s["pointgroup"] == ref == pg


def test_octahedral_molecule(js, tmp_path):
    from ase import Atoms

    d = 1.56
    sf6 = Atoms("SF6", [[0, 0, 0], [d, 0, 0], [-d, 0, 0], [0, d, 0], [0, -d, 0], [0, 0, d], [0, 0, -d]])
    (s,) = js("summary", frame_json(tmp_path, sf6))
    assert s["pointgroup"] == "Oh"


@pytest.mark.parametrize("name, pg", [("H2O", "C2v"), ("NH3", "C3v"), ("CH4", "Td"), ("C6H6", "D6h"), ("CO2", "D∞h"),
                                      ("CO", "C∞v"), ("C2H6", "D3d"), ("CH3CH2OH", "Cs"), ("H", "Kh"),
                                      ("C60", "Ih"), ("trans-butane", "C2h"), ("H2O2", "C2")])
def test_molecule_point_groups(js, tmp_path, name, pg):
    (s,) = js("summary", frame_json(tmp_path, molecule(name)))
    assert s["pointgroup"] == pg


def test_user_bond_types(js, tmp_path):
    lfp = DATA / "LiFePO4.cif"
    pairs = lambda f: Counter(tuple(sorted((f["symbols"][i], f["symbols"][j]))) for i, j, _ in f["bonds"])
    r = js("file", lfp, {"Li|O": -2.601})  # switched off: no Li-O bonds, no Li polyhedra
    (f,) = r["frames"]
    assert pairs(f) == {("Fe", "O"): 24, ("O", "P"): 16} and {p["elem"] for p in f["polyhedra"]} == {"Fe", "P"}
    li_o = next(t for t in r["types"] if (t["a"], t["b"]) == ("Li", "O"))
    assert li_o["on"] is False and np.isclose(li_o["d"], 2.601) and li_o["kind"] == "vesta*"
    r = js("file", lfp, {"Li|O": 0})  # deleted (the page stores 0): no Li-O bonds; the type is off
    assert ("Li", "O") not in pairs(r["frames"][0])
    assert next(t for t in r["types"] if (t["a"], t["b"]) == ("Li", "O"))["on"] is False
    (f,) = js("file", lfp, {"O|P": 1.0})["frames"]  # either order changes the same type; too short: no P-O bonds
    assert ("O", "P") not in pairs(f) and "P" not in {p["elem"] for p in f["polyhedra"]}
    r = js("file", lfp, {"Fe|Fe": 4.0})  # a new type: Fe-Fe bonds only; the Fe octahedra stay as they were
    (f,) = r["frames"]
    assert pairs(f)[("Fe", "Fe")] > 0 and any(t["kind"] == "added" and t["a"] == "Fe" == t["b"] for t in r["types"])
    assert {p["cn"] for p in f["polyhedra"] if p["elem"] == "Fe"} == {6}
    from ase.build import molecule

    mol = molecule("CH3CH2OH")
    (tmp_path / "m.xyz").write_text(f"{len(mol)}\n\n" + "".join(f"{a.symbol} {a.x} {a.y} {a.z}\n" for a in mol))
    (f,) = js("file", tmp_path / "m.xyz", {"H|C": -1.0})["frames"]  # a covalent type switched off
    assert pairs(f) == {("C", "C"): 1, ("C", "O"): 1, ("H", "O"): 1}


@pytest.mark.parametrize("fmt, name", [("cif", "x.cif"), ("poscar", "POSCAR"), ("xyz", "x.extxyz")])
def test_writers_round_trip(js, tmp_path, fmt, name):
    ref = read(DATA / "LiFePO4_Pnma.cif")  # symmetry-expanded on reading: the writers get 28 atoms
    text = js("export", DATA / "LiFePO4_Pnma.cif", fmt)
    (tmp_path / name).write_text(text)
    back = read(tmp_path / name, format={"cif": "cif", "poscar": "vasp", "xyz": "extxyz"}[fmt])
    assert Counter(back.get_chemical_symbols()) == Counter(ref.get_chemical_symbols())
    assert np.allclose(back.cell.cellpar(), ref.cell.cellpar(), atol=1e-5)
    assert same_sites(back.positions, ref.positions, ref.cell)
    (f,) = js("file", tmp_path / name)["frames"]  # and the page reads its own output back
    assert len(f["symbols"]) == 28 and same_sites(f["xyz"], ref.positions, ref.cell)


@pytest.mark.parametrize("metadata_key", ["chunya_data", "chucha_data"])
def test_trajectory_export_round_trip(js, tmp_path, metadata_key):
    site_data = {"note": ['A "quoted" label with a \\ and a newline\n'], "tensor": [[[1, 2], [3, 4]]]}
    metadata = json.dumps("_JSON " + json.dumps({"data": site_data, "labels": ["site one"]}))
    source = tmp_path / "source.extxyz"
    source.write_text(
        f'1\nProperties=species:S:1:pos:R:3:forces:R:3 energy=-1.2 free_energy=-1.3 {metadata_key}={metadata}\n'
        "He 0 0 0 0.123456789 -0.2 0.3\n"
        "1\nProperties=species:S:1:pos:R:3\nNe 1 0 0\n"
    )
    exported = tmp_path / "exported.extxyz"
    exported.write_text(js("export", source, "trajectory"))
    first, second = read(exported, index=":")
    assert first.calc.results["energy"] == -1.2
    assert first.calc.results["free_energy"] == -1.3
    np.testing.assert_array_equal(first.get_forces(), [[0.123456789, -0.2, 0.3]])
    assert first.info["chunya_data"] == {"data": site_data, "labels": ["site one"]}
    assert second.get_chemical_formula() == "Ne" and second.calc is None
    reopened = js("file", exported)["frames"]
    assert reopened[0]["data"] == {**site_data, "forces": [[0.123456789, -0.2, 0.3]]}


def fake_outcar(path, steps):
    """A minimal OUTCAR with the blocks the page reads: species, counts, and per ionic step cell, positions/forces, energy."""
    lines = [" POTCAR:    PAW_PBE Li_sv 10Sep2004", " POTCAR:    PAW_PBE O 08Apr2002",
             "   TITEL  = PAW_PBE Li_sv 10Sep2004", "   TITEL  = PAW_PBE O 08Apr2002", "   ions per type =               2   1"]
    for cell, xyz, forces, e in steps:
        lines += ["      direct lattice vectors                 reciprocal lattice vectors"]
        lines += [" ".join(f"{x:14.9f}" for x in row) + "   0.0 0.0 0.0" for row in cell] + [""]
        lines += [" free energy    TOTEN  =      -1.00000000 eV"]  # an SCF line: not the step's energy
        lines += [" POSITION                                       TOTAL-FORCE (eV/Angst)", " " + "-" * 83]
        lines += ["".join(f"{v:13.5f}" for v in p) + "".join(f"{v:14.6f}" for v in f) for p, f in zip(xyz, forces)]
        lines += [" " + "-" * 83, f"  free  energy   TOTEN  =  {e:18.8f} eV",
                  f"  energy  without entropy= {e + 0.02:18.8f}  energy(sigma->0) = {e + 0.01:18.8f}", ""]
    path.write_text("\n".join(lines) + "\n")


def test_outcar(js, tmp_path):
    rng = np.random.default_rng(5)
    steps = []
    for k in range(3):
        cell = np.diag([4.0, 4.5, 5.0]) * (1 + 0.01 * k)
        steps.append((cell, rng.random((3, 3)) * 4, rng.normal(size=(3, 3)) * 0.1, -10.5 - 0.1 * k))
    fake_outcar(tmp_path / "OUTCAR", steps)
    r = js("file", tmp_path / "OUTCAR")
    assert r["kind"] == "outcar" and len(r["frames"]) == 3
    for f, (cell, xyz, forces, e) in zip(r["frames"], steps):
        assert f["symbols"] == ["Li", "Li", "O"]
        assert np.allclose(f["cell"], cell, atol=1e-8) and np.allclose(f["xyz"], xyz, atol=1e-5)
        assert np.allclose(f["data"]["force"], forces, atol=1e-6)
    names = [n["name"] for n in js("names", tmp_path / "OUTCAR")]
    assert names == ["OUTCAR #0 · E = -10.5000 eV", "OUTCAR #1 · E = -10.6000 eV", "OUTCAR #2 · E = -10.7000 eV"]
    exported = tmp_path / "outcar.extxyz"
    exported.write_text(js("export", tmp_path / "OUTCAR", "trajectory"))
    first = read(exported, index=0)
    assert first.get_potential_energy() == pytest.approx(steps[0][3] + 0.01)
    assert first.get_potential_energy(force_consistent=True) == pytest.approx(steps[0][3])
    np.testing.assert_allclose(first.get_forces(), steps[0][2], atol=1e-6)
    (tmp_path / "OUTCAR.partial").write_text(" POTCAR:    PAW_PBE O 08Apr2002\n   ions per type = 1\n")
    with pytest.raises(RuntimeError, match="no finished ionic step"):
        js("file", tmp_path / "OUTCAR.partial")


def test_spin_polarized_chgcar(js, lfp, tmp_path):
    rng = np.random.default_rng(6)
    total, mag = rng.random((5, 6, 7)) + 0.5, rng.normal(size=(5, 6, 7)) * 0.3
    write_chgcar(tmp_path / "CHGCAR", lfp, total, mag)
    r = js("channels", tmp_path / "CHGCAR")
    assert r["channels"] == ["total", "magnetization", "up", "down"]
    assert np.allclose(r["total"], total.ravel(), rtol=1e-5) and np.allclose(r["magnetization"], mag.ravel(), rtol=1e-5, atol=1e-7)
    assert np.allclose(r["up"], (0.5 * (total + mag)).ravel(), rtol=1e-5, atol=1e-6)
    from chunya._inputs import read_chgcar

    atoms, ch = read_chgcar(tmp_path / "CHGCAR")  # the Python reader agrees
    assert sorted(ch) == ["magnetization", "total"] and np.allclose(ch["magnetization"], mag, atol=1e-9)
    assert same_sites(atoms.positions, lfp.positions, lfp.cell)


def test_noncollinear_chgcar(js, lfp, tmp_path):
    rng = np.random.default_rng(7)
    blocks = [rng.random((4, 4, 4)) for _ in range(4)]
    write_chgcar(tmp_path / "CHGCAR", lfp, *blocks)
    r = js("channels", tmp_path / "CHGCAR")
    assert r["channels"] == ["total", "mx", "my", "mz"] and np.allclose(r["mz"], blocks[3].ravel(), rtol=1e-5)


def test_ase_trajectory(js, tmp_path):
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io.trajectory import Trajectory

    rng = np.random.default_rng(8)
    with Trajectory(tmp_path / "md.traj", "w") as t:  # crystal: cell changes, energies, forces, magmoms
        for k in range(4):
            a = bulk("Fe", "bcc", a=2.87, cubic=True).repeat((2, 1, 1))
            a.set_cell(a.cell * (1 + 0.01 * k), scale_atoms=True)
            a.positions += rng.normal(scale=0.05, size=a.positions.shape)
            a.set_initial_magnetic_moments([2.2] * len(a))
            a.calc = SinglePointCalculator(a, energy=-8.1 - 0.1 * k, free_energy=-8.2 - 0.1 * k, forces=rng.normal(size=(len(a), 3)))
            t.write(a)
    ref = read(tmp_path / "md.traj", ":")
    r = js("file", tmp_path / "md.traj")
    assert r["kind"] == "traj" and len(r["frames"]) == 4
    for f, a in zip(r["frames"], ref):
        assert f["symbols"] == a.get_chemical_symbols() and f["periodic"]
        assert np.allclose(f["xyz"], a.positions) and np.allclose(f["cell"], a.cell)
        assert np.allclose(f["data"]["force"], a.get_forces()) and np.allclose(f["data"]["magmoms"], 2.2)
    energies = js("names", tmp_path / "md.traj")
    assert [n["energy"] for n in energies] == pytest.approx([-8.1, -8.2, -8.3, -8.4])
    assert [n["free_energy"] for n in energies] == pytest.approx([-8.2, -8.3, -8.4, -8.5])
    exported = tmp_path / "md.extxyz"
    exported.write_text(js("export", tmp_path / "md.traj", "trajectory"))
    for original, saved in zip(ref, read(exported, index=":")):
        assert saved.calc.results["energy"] == original.calc.results["energy"]
        assert saved.calc.results["free_energy"] == original.calc.results["free_energy"]
        np.testing.assert_array_equal(saved.get_forces(), original.get_forces())

    with Trajectory(tmp_path / "mix.traj", "w") as t:  # a molecule, then other atoms: ase writes a new header
        t.write(molecule("H2O"))
        t.write(molecule("CH4"))
    r = js("file", tmp_path / "mix.traj")
    assert [Counter(f["symbols"]) for f in r["frames"]] == [{"H": 2, "O": 1}, {"H": 4, "C": 1}]
    assert not r["frames"][0]["periodic"] and r["frames"][0]["cell"] is None
    assert np.allclose(r["frames"][1]["xyz"], molecule("CH4").positions)

    (tmp_path / "old.traj").write_bytes(b"PickleTrajectory" + b"\0" * 64)
    with pytest.raises(RuntimeError, match="old pickle trajectory"):
        js("file", tmp_path / "old.traj")


@pytest.mark.parametrize("name, text", [
    ("index.html", "<!DOCTYPE html>\n<html><head><title>a page</title></head><body>hello</body></html>\n"),
    ("notes.txt", "<html>hello</html>"),
])
def test_not_a_structure_is_an_error(js, tmp_path, name, text):
    """A web page or any other non-structure file is refused with a message, not drawn as an empty NaN cell."""
    (tmp_path / name).write_text(text)
    with pytest.raises(RuntimeError, match="no atoms found|could not be read|cell could not be read"):
        js("file", tmp_path / name)


def test_moyo_space_groups_match_spglib(tmp_path, lfp):
    """The app's space groups (moyo, WebAssembly) are spglib's: same number and symbol."""
    import shutil
    import subprocess
    from pathlib import Path

    spglib = pytest.importorskip("spglib")
    node = shutil.which("node") or pytest.skip("node is not installed")
    from ase.build import bulk

    static = Path(__file__).parents[1] / "src" / "chunya" / "static"
    cases = {"LiFePO4": lfp, "NaCl": bulk("NaCl", "rocksalt", a=5.64), "Si": bulk("Si"), "Ti": bulk("Ti"),
             "rattled": bulk("Cu", cubic=True).repeat(2)}
    cases["rattled"].rattle(1e-4, seed=1)
    data = {k: {"basis": np.asarray(a.cell).ravel().tolist(), "frac": a.get_scaled_positions().tolist(), "Z": a.numbers.tolist()}
            for k, a in cases.items()}
    (tmp_path / "cases.json").write_text(json.dumps(data))
    script = f"""
      global.window = {{}}; const fs = require("fs");
      require("vm").runInThisContext(fs.readFileSync({json.dumps(str(static / "moyo-wasm.js"))}, "utf8"));
      window.Moyo.initSync({{module: fs.readFileSync({json.dumps(str(static / "moyo_wasm_bg.wasm"))})}});
      const out = {{}};
      for (const [k, c] of Object.entries(JSON.parse(fs.readFileSync(process.argv[1], "utf8")))) {{
        const r = window.Moyo.analyze_cell(JSON.stringify({{lattice: {{basis: c.basis}}, positions: c.frac, numbers: c.Z}}), 0.01, "Standard");
        out[k] = `${{r.hm_symbol.replace(/\\s+/g, "")}} (${{r.number}})`;
      }}
      console.log(JSON.stringify(out));"""
    got = json.loads(subprocess.run([node, "-e", script, str(tmp_path / "cases.json")], capture_output=True, text=True, check=True).stdout)
    for k, a in cases.items():
        assert got[k] == spglib.get_spacegroup((a.cell, a.get_scaled_positions(), a.numbers), symprec=0.01), k

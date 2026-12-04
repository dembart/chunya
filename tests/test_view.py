import base64
import json
import re

import numpy as np
import pytest
from ase.build import bulk, molecule

import chunya
from chunya._scene import encode_grid
from conftest import DATA


def page_data(view):
    """The JSON the page starts from."""
    m = re.search(r"/\*chunya-data\*/(\{.*?\})/\*end-data\*/", view.html, re.S)
    return json.loads(m.group(1).replace("<\\/", "</"))


def payload(view):
    """First tab, with the page options."""
    d = page_data(view)
    return {**d["tabs"][0], "opts": d["opts"]}


def test_page_is_self_contained(lfp):
    v = chunya.view(lfp)
    for placeholder in ("__TITLE__", "__3DMOL__", "__CORE__", "__TABLES__", "__DATA__"):
        assert placeholder not in v.html
    assert "3Dmol.js 2.5.5" in v.html and "chunya core" in v.html
    assert "cdn.jsdelivr" not in v.html
    assert "cdn.jsdelivr" in chunya.view(lfp, offline=False).html
    d = payload(v)
    assert d["title"] == lfp.get_chemical_formula()
    (f,) = d["frames"]
    assert f["periodic"] and len(f["xyz"]) == 28 and np.allclose(f["cell"], lfp.cell)
    assert d["volumes"] == [] and d["markers"] == []


def test_jupyter_and_save(lfp, tmp_path):
    v = chunya.view(lfp, height=420, save=tmp_path / "a.html")
    assert (tmp_path / "a.html").read_text() == v.html
    r = v._repr_html_()
    assert r.startswith("<iframe srcdoc=") and "height:420px" in r and "<script>" not in r  # escaped


def test_options(lfp):
    d = payload(chunya.view(lfp, supercell=(2, 1, 3), polyhedra=["Fe"], hide=["Li"], theme="light", along="b",
                            rotate_about="c", bonds=False, title="LFP"))
    o = d["opts"]
    assert o["supercell"] == [2, 1, 3] and o["centers"] == ["Fe"] and o["polyhedra"] and o["hide"] == ["Li"]
    assert o["theme"] == "light" and o["view"] == "b" and o["axis"] == "c" and not o["bonds"]
    assert d["title"] == "LFP"


def test_site_data_labels_markers(lfp):
    q = np.arange(len(lfp), dtype=float)
    lfp.set_array("oxi_states", np.where(np.array(lfp.get_chemical_symbols()) == "O", -2.0, 1.0))
    d = payload(chunya.view(lfp, site_data={"q": q}, labels=[f"s{i}" for i in range(28)],
                            markers=[[0, 0, 0], ([1, 1, 1], "M"), {"xyz": [2, 2, 2]}]))
    f = d["frames"][0]
    assert f["data"]["q"] == q.tolist() and f["data"]["oxi_states"][0] in (1.0, -2.0)
    assert f["labels"][3] == "s3"
    assert [m["label"] for m in d["markers"]] == ["marker 0", "M", "marker 2"]
    with pytest.raises(ValueError):
        chunya.view(lfp, labels=["x"])
    with pytest.raises(KeyError):
        chunya.view(lfp, site_data="nope")
    with pytest.raises(ValueError):
        chunya.view(lfp, site_data={"bad": [1, 2]})


def test_trajectory(tmp_path):
    traj = [bulk("Cu", cubic=True) for _ in range(12)]
    for k, a in enumerate(traj):
        a.positions[0] += 0.05 * k
        a.set_array("e", np.full(len(a), float(k)))
    d = payload(chunya.view(traj, site_data="e"))
    assert d["title"] == "Cu4"
    assert len(d["frames"]) == 12
    assert d["frames"][0]["symbols"] == ["Cu"] * 4 and d["frames"][1]["symbols"] is None  # repeated symbols left out
    assert d["frames"][5]["data"]["e"] == [5.0] * 4
    with pytest.warns(UserWarning):
        d = payload(chunya.view(traj, max_frames=5))
    assert len(d["frames"]) == 4
    assert len(payload(chunya.view(traj, frames=slice(0, 6)))["frames"]) == 6


def test_file_tab_uses_filename(tmp_path):
    from ase.io import write

    path = tmp_path / "Copper relaxation.extxyz"
    atoms = bulk("Cu", cubic=True)
    write(path, [atoms, atoms])
    assert payload(chunya.view(path))["title"] == path.name
    assert payload(chunya.view(path, title="Relaxation"))["title"] == "Relaxation"
    assert payload(chunya.view({"Run A": path}))["title"] == "Run A"
    with pytest.warns(UserWarning):
        assert payload(chunya.view(path, max_frames=1))["title"] == path.name
    write(path, atoms)
    assert payload(chunya.view(path))["title"] == path.name
    assert payload(chunya.view(DATA / "LiFePO4.cif"))["title"] == "LiFePO4.cif"


def test_volume(lfp, tmp_path):
    grid = np.random.default_rng(1).random((10, 12, 14))
    grid[0, 0, 0] = np.inf
    d = payload(chunya.view(lfp, volume=grid, presets={"1D": 0.3, "3D": 0.7}, volume_label="eV"))
    (v,) = d["volumes"]
    assert v["n"] == [10, 12, 14] and v["label"] == "eV" and v["presets"] == {"1D": 0.3, "3D": 0.7}
    assert v["level"] == 0.3 and np.allclose(v["cell"], lfp.cell)
    vals = np.frombuffer(base64.b64decode(v["b64"]), "<f4").reshape(10, 12, 14)
    assert np.allclose(vals.ravel()[1:], grid.ravel()[1:]) and vals[0, 0, 0] == np.float32(grid[np.isfinite(grid)].max())
    d = payload(chunya.view(lfp, volume=[grid, grid], level=[0.1, 0.2]))
    assert [v["level"] for v in d["volumes"]] == [0.1, 0.2]
    with pytest.raises(ValueError):
        chunya.view(molecule("H2O"), volume=grid)


def test_volume_from_file(lfp, tmp_path):
    from ase.io import write

    write(tmp_path / "x.cube", lfp, data=np.ones((4, 5, 6)))
    d = payload(chunya.view(tmp_path / "x.cube"))
    assert len(d["frames"][0]["xyz"]) == 28 and d["volumes"][0]["n"] == [4, 5, 6] and d["volumes"][0]["name"] == "x.cube"


def test_grid_resampling_is_periodic():
    x = np.linspace(0, 2 * np.pi, 40, endpoint=False)
    g = np.sin(x)[:, None, None] * np.ones((40, 40, 40))
    shape, b64 = encode_grid(g, 8000)
    assert shape == [20, 20, 20]
    v = np.frombuffer(base64.b64decode(b64), "<f4").reshape(shape)
    assert np.allclose(v[:, 0, 0], np.sin(np.linspace(0, 2 * np.pi, 20, endpoint=False)), atol=0.02)


def test_empty_page_and_molecule():
    d = payload(chunya.view())
    assert d["frames"] == [] and d["title"] == ""
    d = payload(chunya.view(molecule("CH3CH2OH")))
    assert d["frames"][0]["periodic"] is False and d["frames"][0]["cell"] is None


def test_lfp_html_size():
    v = chunya.view(DATA / "LiFePO4.cif")
    assert len(v.html) < 1_000_000


def test_tabs(lfp, tmp_path):
    grid = np.ones((4, 5, 6))
    d = page_data(chunya.view({"LFP": lfp, "map": {"structure": lfp, "volume": grid, "level": 0.5}, "Cu": bulk("Cu")}))
    assert [t["title"] for t in d["tabs"]] == ["LFP", "map", "Cu"]
    assert d["tabs"][1]["volumes"][0]["level"] == 0.5 and d["tabs"][0]["volumes"] == []
    assert len(d["tabs"][2]["frames"][0]["xyz"]) == 1


def test_grd(lfp, tmp_path):
    data = np.random.default_rng(4).random((4, 5, 6))
    (tmp_path / "m.grd").write_text("# x\n" + " ".join(map(str, lfp.cell.cellpar())) + "\n4 5 6\n"
                                    + "\n".join(map(str, data.ravel())) + "\n")
    d = payload(chunya.view(lfp, volume=tmp_path / "m.grd"))
    v = np.frombuffer(base64.b64decode(d["volumes"][0]["b64"]), "<f4").reshape(4, 5, 6)
    assert np.allclose(v, data, atol=1e-6)
    d = payload(chunya.view(tmp_path / "m.grd"))  # a .grd alone: the cell, no atoms
    assert d["frames"][0]["symbols"] == [] and d["title"] == "m.grd" and d["volumes"][0]["n"] == [4, 5, 6]


def test_spacegroup(lfp):
    pytest.importorskip("spglib")
    assert payload(chunya.view(lfp))["frames"][0]["spacegroup"] == "Pnma (62)"
    assert payload(chunya.view(molecule("H2O")))["frames"][0]["spacegroup"] is None


def test_energy_and_forces_from_a_calculator():
    from ase.calculators.singlepoint import SinglePointCalculator

    traj = []
    for k in range(2):
        a = bulk("Cu", cubic=True)
        a.calc = SinglePointCalculator(a, energy=-3.5 - k, free_energy=-3.6 - k, forces=np.full((4, 3), 0.123456789 * k))
        traj.append(a)
    d = payload(chunya.view(traj))
    assert [f["name"] for f in d["frames"]] == ["frame #0 · E = -3.6000 eV", "frame #1 · E = -4.6000 eV"]
    assert [f["energy"] for f in d["frames"]] == [-3.5, -4.5]
    assert [f["free_energy"] for f in d["frames"]] == [-3.6, -4.6]
    assert d["frames"][1]["data"]["force"][0] == [0.123456789] * 3


@pytest.mark.parametrize("metadata_key", ["chunya_data", "chucha_data"])
def test_trajectory_payload_preserves_species_changes_and_exported_site_data(metadata_key):
    water = molecule("H2O")
    water.info[metadata_key] = {"data": {"note": ["oxygen site", "H1", "H2"]}, "labels": ["O site", "H1", "H2"]}
    frames = payload(chunya.view([water, molecule("NH3"), water, water]))["frames"]
    assert frames[0]["symbols"] == frames[2]["symbols"] == water.get_chemical_symbols()
    assert frames[1]["symbols"] == molecule("NH3").get_chemical_symbols()
    assert frames[3]["symbols"] is None
    assert frames[0]["data"]["note"][0] == "oxygen site" and frames[0]["labels"][0] == "O site"


def test_empty_page_logo():
    html = chunya.view().html
    assert '<img id="logo" src="data:image/png;base64,' in html and "__LOGO__" not in html


def test_view_channel_and_signed(lfp, tmp_path):
    from conftest import write_chgcar

    write_chgcar(tmp_path / "CHGCAR", lfp, np.full((4, 4, 4), 1.0), np.linspace(-1, 1, 64).reshape(4, 4, 4))
    (v,) = payload(chunya.view(tmp_path / "CHGCAR", channel="magnetization"))["volumes"]
    assert v["name"] == "CHGCAR (magnetization)" and "signed" not in v  # the page decides (auto)
    (v,) = payload(chunya.view(lfp, volume=np.zeros((3, 3, 3)), signed=True))["volumes"]
    assert v["signed"] is True


def test_traj_from_python(tmp_path):
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io.trajectory import Trajectory

    with Trajectory(tmp_path / "md.traj", "w") as t:
        for k in range(3):
            a = bulk("Cu", cubic=True)
            a.calc = SinglePointCalculator(a, energy=-1.0 * k, forces=np.zeros((4, 3)))
            t.write(a)
    d = payload(chunya.view(tmp_path / "md.traj"))
    assert len(d["frames"]) == 3 and d["frames"][2]["name"] == "md.traj #2 · E = -2.0000 eV"


def test_no_spglib_for_big_cells():
    import time

    big = bulk("Cu", cubic=True).repeat((10, 10, 10))  # 4000 atoms: above the spglib limit
    t = time.perf_counter()
    d = payload(chunya.view(big))
    assert d["frames"][0]["spacegroup"] is None and time.perf_counter() - t < 2


def test_hide_bonds(lfp):
    o = payload(chunya.view(lfp, hide_bonds=[("O", "Li"), "Fe-O", "P"]))["opts"]
    assert o["hide_bonds"] == ["Li|O", "Fe|O", "P"]          # page keys: sorted pairs, or an element for all its bonds
    assert payload(chunya.view(lfp, hide_bonds="Li"))["opts"]["hide_bonds"] == ["Li"]
    assert payload(chunya.view(lfp))["opts"]["hide_bonds"] == []
    with pytest.raises(ValueError, match="hide_bonds"):
        chunya.view(lfp, hide_bonds=["Li-O-P"])

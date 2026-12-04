import json
import shutil
import subprocess
from pathlib import Path

import pytest

HERE = Path(__file__).parent
DATA = HERE / "data"
CLI = HERE / "js" / "core_cli.cjs"


@pytest.fixture(scope="session")
def tables_file(tmp_path_factory):
    from chunya._scene import tables

    p = tmp_path_factory.mktemp("tables") / "tables.json"
    p.write_text(json.dumps(tables()))
    return p


@pytest.fixture(scope="session")
def js(tables_file):
    """Run the page's JS core (chunya-core.js) under node: js(cmd, arg) -> parsed JSON."""
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed")

    def run(cmd, arg, extra=None):
        extra = None if extra is None else (extra if isinstance(extra, str) else json.dumps(extra))
        args = [node, str(CLI), str(tables_file), cmd, str(arg)] + ([extra] if extra is not None else [])
        out = subprocess.run(args, capture_output=True, text=True)
        if out.returncode:
            raise RuntimeError(out.stderr)
        return json.loads(out.stdout)

    return run


@pytest.fixture
def lfp():
    from ase.io import read

    return read(DATA / "LiFePO4.cif")


def write_chgcar(path, atoms, density, *more):
    """CHGCAR with `density` (values / volume, as ASE reads them) and optional further blocks (magnetization, or mx, my,
    mz), with augmentation lines and per-atom moments between the blocks as VASP writes them. ASE 3.23's writer is broken."""
    import io

    import numpy as np
    from ase.io import write

    buf = io.StringIO()
    write(buf, atoms, format="vasp", direct=True)
    n = density.shape
    out = buf.getvalue() + "\n"
    for b, block in enumerate((density,) + more):
        vals = (np.asarray(block) * atoms.get_volume()).transpose(2, 1, 0).ravel()  # x fastest
        out += f"{n[0]:5d}{n[1]:5d}{n[2]:5d}\n" + "\n".join(" ".join(f"{v:.11E}" for v in vals[k:k + 5]) for k in range(0, len(vals), 5)) + "\n"
        if b < len(more):  # between blocks: augmentation occupancies, then the per-atom moments (ASE 3.23 cannot read
            out += "augmentation occupancies   1  4\n  0.1234567E+00  0.2345678E-01 -0.1E-02  0.0E+00\n"  # them at the end)
            out += " ".join(f"{0.5 * (-1) ** i: .12E}" for i in range(len(atoms))) + "\n"
    path.write_text(out)

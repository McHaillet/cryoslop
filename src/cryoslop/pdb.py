"""'Data acquisition' module. Downloads the deposited model instead of the raw data."""

from __future__ import annotations

import os
import shutil
import subprocess
import urllib.request
from pathlib import Path

import numpy as np

# Electrons per element. Close enough for slop.
_Z = {"H": 1, "C": 6, "N": 7, "O": 8, "P": 15, "S": 16, "MG": 12, "NA": 11, "CL": 17, "ZN": 30}

CACHE = Path(os.environ.get("CRYOSLOP_CACHE", ".cryoslop_cache"))


def fetch(pdb_id: str) -> Path:
    """'Download the EMPIAR dataset' (multiple TB) by downloading the PDB entry (about 2 MB)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    pdb_id = pdb_id.upper()
    for ext in ("pdb", "cif"):
        path = CACHE / f"{pdb_id}.{ext}"
        if path.exists():
            return path
        url = f"https://files.rcsb.org/download/{pdb_id}.{ext}"
        try:
            urllib.request.urlretrieve(url, path)
            return path
        except Exception:
            path.unlink(missing_ok=True)
        # Python without system certificates (e.g. some uv/pyenv builds): let curl do it.
        if shutil.which("curl"):
            if subprocess.run(["curl", "-fsSL", "-o", str(path), url]).returncode == 0:
                return path
            path.unlink(missing_ok=True)
    raise RuntimeError(f"Could not fetch {pdb_id}. Not even slop can fix the internet.")


def _parse_pdb(path: Path):
    xyz, z = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                el = line[76:78].strip().upper() or line[12:14].strip().upper()
                if line[17:20] == "HOH":
                    continue
                xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                z.append(_Z.get(el, 6))
            elif line.startswith("ENDMDL"):
                break
    return xyz, z


def _parse_cif(path: Path):
    cols, xyz, z = [], [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                cols.append(line.split(".", 1)[1].strip())
            elif cols and line.startswith(("ATOM", "HETATM")):
                f = line.split()
                if f[cols.index("label_comp_id")] == "HOH":
                    continue
                xyz.append(tuple(float(f[cols.index(c)]) for c in ("Cartn_x", "Cartn_y", "Cartn_z")))
                z.append(_Z.get(f[cols.index("type_symbol")].upper(), 6))
            elif cols and xyz and line.startswith("#"):
                break
    return xyz, z


def load_atoms(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Return centred coordinates (M, 3) in Angstrom and electron weights (M,)."""
    xyz, z = (_parse_pdb if path.suffix == ".pdb" else _parse_cif)(path)
    xyz = np.asarray(xyz, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    xyz -= np.average(xyz, axis=0, weights=z)
    return xyz, z

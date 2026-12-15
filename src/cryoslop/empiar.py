"""Resolve an EMPIAR entry to the PDB model deposited with it: EMPIAR -> EMDB -> PDB."""

from __future__ import annotations

import json
import shutil
import subprocess
import urllib.request

# Used when the EBI APIs can't be reached. Checked against EMPIAR and EMDB.
OFFLINE = {
    "EMPIAR-10061": ("2.2 A resolution cryo-EM structure of beta-galactosidase in complex with a "
                     "cell-permeant inhibitor", "12.4 TB", "5A1A"),
    "EMPIAR-10288": ("Cryo electron microscopy of Cannabinoid Receptor 1-G Protein Complex", "unknown size", "6N4B"),
}

# We have standards.
FORBIDDEN = ("apoferritin", "ferritin", "ribosom")


def _get_json(url: str) -> dict:
    try:
        with urllib.request.urlopen(url, timeout=20) as r:
            return json.load(r)
    except Exception:
        # Python without system certificates (e.g. some uv/pyenv builds): let curl do it.
        if not shutil.which("curl"):
            raise
        out = subprocess.run(["curl", "-fsSL", url], capture_output=True, text=True, check=True)
        return json.loads(out.stdout)


def resolve(empiar_id: str) -> tuple[str, str, str]:
    """Return (title, dataset size, PDB id) for an EMPIAR entry."""
    empiar_id = empiar_id.upper()
    try:
        entry = next(iter(_get_json(f"https://www.ebi.ac.uk/empiar/api/entry/{empiar_id}/").values()))
        title, size = entry["title"], entry.get("dataset_size") or "unknown size"
        if any(word in title.lower() for word in FORBIDDEN):
            raise SystemExit(f"{empiar_id} is '{title}'. CryoSLOP does not do apoferritin or ribosomes. We have standards.")
        pdb_ids = []
        for emd in entry.get("cross_references", []):
            refs = _get_json(f"https://www.ebi.ac.uk/emdb/api/entry/{emd}").get("crossreferences", {})
            pdb_ids += [r["pdb_id"].upper() for r in (refs.get("pdb_list") or {}).get("pdb_reference", [])]
        if not pdb_ids:
            raise SystemExit(f"{empiar_id} ('{title}') has no deposited PDB model. "
                             "Even SLOP needs something to copy from.")
        return title, size, pdb_ids[0]
    except (OSError, subprocess.CalledProcessError, ValueError, StopIteration, KeyError):
        if empiar_id in OFFLINE:
            return OFFLINE[empiar_id]
        raise SystemExit(f"Could not look up {empiar_id} and it is not in the offline table.")

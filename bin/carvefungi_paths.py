"""Locate CarveFungi's reference database, whichever release is installed.

Upstream hardcodes ``../data/reactionDatabase/<file>``, which resolves only when the working
directory is ``bin/``. This module resolves the same files from the repository's own location
instead, so the scripts run from anywhere, and selects between reference releases.

Resolution order
----------------
1. ``$CARVEFUNGI_DATA``            - directory holding the reaction database files.
2. ``<repo>/data/reactionDatabase`` - the layout the repository ships.

Release selection
-----------------
``$CARVEFUNGI_REF_VERSION`` ("2.21" or "3.8") forces a release. Without it the newest release
whose three files are all present is used, so an unmodified checkout keeps working on 2.21.

The 3.8 reference files (universal_v3.8.csv, bigModelv3.8b.sbml, NameMappingFinalv5.csv) are
NOT distributed with this repository - they come from the CarveFungi authors. Install them into
the reaction-database directory to use them.
"""
from __future__ import annotations

import os
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

# newest first: the first fully present release wins when none is requested
REF_SETS: dict[str, dict[str, str]] = {
    "3.8": {"model": "bigModelv3.8b.sbml", "universal": "universal_v3.8.csv",
            "compounds": "NameMappingFinalv5.csv"},
    "2.21": {"model": "bigModelv2.21b.sbml", "universal": "universal_v2.21.csv",
             "compounds": "NameMappingFinalv3.csv"},
}

# the compound-id column is named differently between the two NameMapping releases
COMPOUND_ID_COLUMN = {"3.8": "IDs", "2.21": "id"}

# v3.8 renamed the biomass reaction; resolved at runtime rather than hardcoded
BIOMASS_IDS = ("BIOMASS_C", "BIOMASS")


def data_dir() -> Path:
    d = os.environ.get("CARVEFUNGI_DATA")
    return Path(d).resolve() if d else REPO / "data" / "reactionDatabase"


def ref_version(d: Path | None = None) -> str:
    """Which reference release to use. Raises if none is complete."""
    d = d or data_dir()
    want = os.environ.get("CARVEFUNGI_REF_VERSION")
    if want:
        if want not in REF_SETS:
            raise ValueError(f"CARVEFUNGI_REF_VERSION={want!r}; known: {', '.join(REF_SETS)}")
        missing = [f for f in REF_SETS[want].values() if not (d / f).is_file()]
        if missing:
            raise FileNotFoundError(f"reference release {want} is incomplete in {d}: "
                                    f"missing {', '.join(missing)}")
        return want
    for v, files in REF_SETS.items():
        if all((d / f).is_file() for f in files.values()):
            return v
    raise FileNotFoundError(
        f"no complete reference release in {d}. Expected one of:\n" + "\n".join(
            f"  {v}: {', '.join(files.values())}" for v, files in REF_SETS.items()))


def ref_paths() -> tuple[str, str, str]:
    """-> (universal model SBML, universal CSV, compounds CSV) as strings."""
    d = data_dir()
    f = REF_SETS[ref_version(d)]
    return str(d / f["model"]), str(d / f["universal"]), str(d / f["compounds"])


def compound_id_column() -> str:
    """Name of the compound-id column in this release's NameMapping CSV."""
    return COMPOUND_ID_COLUMN[ref_version()]


def biomass_id(reaction_ids) -> str:
    """The biomass reaction id actually present ('BIOMASS_C' in 3.8, 'BIOMASS' in 2.21)."""
    ids = {r.id for r in reaction_ids} if hasattr(next(iter(reaction_ids), None), "id") else set(reaction_ids)
    for candidate in BIOMASS_IDS:
        if candidate in ids:
            return candidate
    raise KeyError("the universal model contains no biomass reaction "
                   f"(looked for {', '.join(BIOMASS_IDS)})")

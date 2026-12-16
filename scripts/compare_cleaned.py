#!/usr/bin/env python
"""Compare the cleaned v3.8 models against the cleaned v2.21 models.

Same memote.support.consistency_helpers metrics as the earlier raw-model
assessment, so all four stages (raw v2.21, cleaned v2.21, raw v3.8, cleaned
v3.8) are on one scale. Read-only.
"""
from __future__ import annotations

import glob
import json
import warnings

warnings.filterwarnings("ignore")

import cobra  # noqa: E402
from memote.support import consistency_helpers as ch  # noqa: E402
import os

P = os.environ.get("PROJECT", "").rstrip("/") + "/"
if P == "/":
    raise SystemExit("set PROJECT to the project root")

PAIRS = [
    ("1337_KL", "29_sbml_cleaning_v38/02_cleaned/1337_KL__*.cleaned.sbml",
                "19_sbml_cleaning_v3/02_cleaned/1337_KL__*.cleaned.sbml"),
    ("5411_YL", "29_sbml_cleaning_v38/02_cleaned/5411_YL__*.cleaned.sbml",
                "19_sbml_cleaning_v3/02_cleaned/5411_YL__*.cleaned.sbml"),
    ("4204_GC", "29_sbml_cleaning_v38/02_cleaned/4204_GC__*.cleaned.sbml",
                "19_sbml_cleaning_v3/02_cleaned/4204_GC__*.cleaned.sbml"),
]


def measure(path):
    model = cobra.io.read_sbml_model(path)
    model.solver = "glpk"
    internal = ch.get_internals(model)
    n = len(internal)
    mass_bad = sum(not ch.is_mass_balanced(r) for r in internal)
    charge_bad = sum(not ch.is_charge_balanced(r) for r in internal)
    return {
        "file": path.rsplit("/", 1)[-1],
        "rxns": len(model.reactions),
        "mets": len(model.metabolites),
        "genes": len(model.genes),
        "internal": n,
        "mass_unbal": mass_bad,
        "charge_unbal": charge_bad,
        "pct_mass": round(100 * (n - mass_bad) / n, 2) if n else None,
        "pct_charge": round(100 * (n - charge_bad) / n, 2) if n else None,
        "mets_no_formula": sum(1 for m in model.metabolites if not m.formula),
        "growth": round(float(model.slim_optimize()), 6),
    }


def main():
    rows = []
    for species, new_pat, old_pat in PAIRS:
        for version, pattern in (("v3.8", new_pat), ("v2.21", old_pat)):
            hits = sorted(glob.glob(P + pattern))
            if not hits:
                print(f"{species} {version}: MISSING", flush=True)
                continue
            row = {"species": species, "version": version}
            row.update(measure(hits[0]))
            rows.append(row)
            print(json.dumps(row), flush=True)

    if rows:
        cols = list(rows[0].keys())
        with open(P + "29_sbml_cleaning_v38/cleaned_comparison.tsv", "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        print("WROTE cleaned_comparison.tsv", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python
"""MEMOTE-style quality assessment of the v3.8 models against their v2.21 counterparts.

Read-only. Uses the same memote.support.consistency_helpers metrics as
27_carvefungi_reference_audit/apply_to_models.py so the counts are directly
comparable with the repair work.

Output: 28_carvefungi_v38/memote_assessment.tsv  +  memote_assessment.json
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")

import cobra  # noqa: E402
from memote.support import consistency_helpers as ch  # noqa: E402
from memote.support import consistency as cons  # noqa: E402

P = os.environ.get("PROJECT", "").rstrip("/") + "/"
if P == "/":
    raise SystemExit("set PROJECT to the project root")


def pick(pattern):
    hits = sorted(glob.glob(pattern))
    return hits[0] if hits else None


MODELS = [
    ("1337_KL", "v3.8", pick(P + "28_carvefungi_v38/1337_KL/1337_KL--*.sbml")),
    ("1337_KL", "v2.21", pick(P + "20_predict_v3/enrichment/1337/carvefungi/1337_KL--*.sbml")),
    ("5411_YL", "v3.8", pick(P + "28_carvefungi_v38/5411_YL/5411_YL--*.sbml")),
    ("5411_YL", "v2.21", pick(P + "20_predict_v3/enrichment/5411/carvefungi/5411_YL--*.sbml")),
    ("4204_GC", "v3.8", pick(P + "28_carvefungi_v38/4204_GC/4204_GC--*.sbml")),
    ("4204_GC", "v2.21", pick(P + "20_predict_v3/enrichment/4204/carvefungi/4204_GC--*.sbml")),
]


def assess(path):
    t0 = time.time()
    model = cobra.io.read_sbml_model(path)
    model.solver = "glpk"
    internal = ch.get_internals(model)

    mass_bad = [r.id for r in internal if not ch.is_mass_balanced(r)]
    charge_bad = [r.id for r in internal if not ch.is_charge_balanced(r)]
    no_formula = [r.id for r in internal
                  if any(not m.formula for m in r.metabolites)]

    mets_no_formula = [m.id for m in model.metabolites if not m.formula]
    mets_no_charge = [m.id for m in model.metabolites if m.charge is None]
    mets_no_annot = [m.id for m in model.metabolites if not m.annotation]
    rxns_no_annot = [r.id for r in model.reactions if not r.annotation]
    rxns_no_gpr = [r.id for r in model.reactions
                   if not r.gene_reaction_rule.strip()]

    try:
        growth = float(model.slim_optimize())
    except Exception as exc:  # pragma: no cover
        growth = f"ERROR: {exc}"

    # Stoichiometric consistency: memote's headline consistency test.
    try:
        stoich_consistent = bool(cons.check_stoichiometric_consistency(model))
    except Exception as exc:
        stoich_consistent = f"ERROR: {type(exc).__name__}"

    n_int = len(internal)
    return {
        "file": os.path.basename(path),
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
        "exchanges": sum(1 for r in model.reactions if r.id.endswith("_E")),
        "internal_reactions": n_int,
        "mass_unbalanced": len(mass_bad),
        "charge_unbalanced": len(charge_bad),
        "rxns_missing_formula": len(no_formula),
        "pct_mass_balanced": round(100 * (n_int - len(mass_bad)) / n_int, 2) if n_int else None,
        "pct_charge_balanced": round(100 * (n_int - len(charge_bad)) / n_int, 2) if n_int else None,
        "mets_without_formula": len(mets_no_formula),
        "mets_without_charge": len(mets_no_charge),
        "mets_without_annotation": len(mets_no_annot),
        "rxns_without_annotation": len(rxns_no_annot),
        "rxns_without_gpr": len(rxns_no_gpr),
        "growth": growth,
        "stoichiometrically_consistent": stoich_consistent,
        "seconds": round(time.time() - t0, 1),
        "_mass_bad_ids": mass_bad,
        "_charge_bad_ids": charge_bad,
    }


def main():
    results = {}
    for species, version, path in MODELS:
        key = f"{species}__{version}"
        if not path or not os.path.exists(path):
            print(f"MISSING: {key}", flush=True)
            continue
        print(f"--- {key}: {os.path.basename(path)}", flush=True)
        results[key] = assess(path)
        r = results[key]
        print(f"    mass_unbalanced={r['mass_unbalanced']} "
              f"charge_unbalanced={r['charge_unbalanced']} "
              f"no_formula={r['rxns_missing_formula']} "
              f"growth={r['growth']} "
              f"stoich_consistent={r['stoichiometrically_consistent']} "
              f"({r['seconds']}s)", flush=True)

    out = P + "28_carvefungi_v38/"
    with open(out + "memote_assessment.json", "w") as fh:
        json.dump(results, fh, indent=1)

    cols = ["reactions", "metabolites", "genes", "exchanges", "internal_reactions",
            "mass_unbalanced", "charge_unbalanced", "rxns_missing_formula",
            "pct_mass_balanced", "pct_charge_balanced",
            "mets_without_formula", "mets_without_charge",
            "mets_without_annotation", "rxns_without_annotation",
            "rxns_without_gpr", "growth", "stoichiometrically_consistent"]
    with open(out + "memote_assessment.tsv", "w") as fh:
        fh.write("model\t" + "\t".join(cols) + "\n")
        for key, r in results.items():
            fh.write(key + "\t" + "\t".join(str(r.get(c, "")) for c in cols) + "\n")

    print("\nwrote memote_assessment.tsv / .json", flush=True)


if __name__ == "__main__":
    sys.exit(main())

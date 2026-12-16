# CarveFungi — `subo-v38-scip` fork

Fork of [SandraCastilloPriego/CarveFungi](https://github.com/SandraCastilloPriego/CarveFungi).
Upstream's own text follows below; this section is what differs.

## What this branch changes

**Headline: CarveFungi's carving step runs on SCIP instead of CPLEX, so it runs without a
commercial solver licence.** Everything else here is supporting work.

| | this branch | upstream `main` (`51834cb`) |
|---|---|---|
| MILP solver | **SCIP** (PySCIPOpt) | CPLEX (`import cplex`) |
| Runs without a paid licence | **yes** | no — Community Edition refuses models of this size (error 1016) |
| Non-interactive driver | **`bin/run_carvefungi_headless.py`** | notebook / `CreateMetabolicModel.py` |
| Solver-pool controls | **`--scip-verbosity`, `--max-stored-solutions`, `--return-solutions`, `--pool-relgap`** | — |
| Reference release selection | auto-detects 2.21 or 3.8 (`bin/carvefungi_paths.py`) | 3.8 only |

### 1. SCIP in place of CPLEX — the substantive change

The carving MILP was written directly against the CPLEX Python API. CPLEX Community Edition
rejects models of this size, so upstream cannot be run at all without a commercial licence. This
branch expresses the same formulation through **SCIP** via PySCIPOpt: variables, constraints,
objective, solution-pool retrieval and the gap and verbosity controls.

The formulation is unchanged — only the solver it is written against. On the three isolates this
branch was developed against, reconstruction of all three took about 60 minutes.

Four controls are exposed through the headless driver, with no upstream equivalent:
`--scip-verbosity` (0 silences the solver), `--max-stored-solutions` (solution-pool size),
`--return-solutions` (how many pool members are written) and `--pool-relgap` (the relative gap
within which a pool member is accepted).

### 2. A non-interactive driver

`bin/run_carvefungi_headless.py` runs a reconstruction end to end from the command line —
scoring, compartment prediction, carving, merging and export — with a `--check-only` preflight
that validates inputs before committing to a long solve, and a JSON manifest per run. Upstream
drives the pipeline from a notebook or `CreateMetabolicModel.py`.

`scripts/` holds the wrappers used around it: batch reconstruction, SBML cleaning, and MEMOTE
assessment. They take the surrounding project root from `$PROJECT`.

### 3. Reference-release handling

`bin/carvefungi_paths.py` resolves the reaction database from the repository's own location
rather than a relative path, with `$CARVEFUNGI_DATA` and `$CARVEFUNGI_REF_VERSION` overrides,
and auto-detects whether release **2.21** or **3.8** is installed — selecting the matching
filenames and the matching compound-id column (`id` in `NameMappingFinalv3.csv`, `IDs` in
`NameMappingFinalv5.csv`). Upstream `main` targets 3.8 only.

Also: five regex literals made raw (`SyntaxWarning: invalid escape sequence` on Python 3.12), one
unescaped `.` that was meant as a literal dot, and two stale `.pyc` files dropped from version
control.

## Base commit — read before comparing

This branch is cut from **`fd4e100`**, which is **four commits behind** upstream `main`
(`51834cb`, "Adding Essentiality analysis", 2026-09-14). The intervening commits are
`52a9a46`, `9abe837`, `5906a0d`, `51834cb`.

That matters, because upstream made some of the same fixes in those commits. Compared with
`fd4e100` this branch appears to add v3.8 support; compared with **current `main` it does not** —
`51834cb` already names the biomass reaction `BIOMASS_C`, already reads the compound-id column as
`IDs`, and already parameterises the reference paths through a `data_path` variable. Upstream also
renamed `CreateModelEggNogPool.py` to `CreateMetabolicModel.py` and replaced the compartment
predictor (`compartment_prediction.py` plus a bundled Keras model).

**Against current `main`, the genuine differences are the SCIP backend, the headless driver and
the release auto-detection.**

This branch is deliberately **not** rebased onto `51834cb`. It is the record of what actually
produced our models — `fd4e100`-era code run against release-3.8 data — and rebasing would rewrite
it into a history that never ran. Keeping the base where it is means anyone can trace a model back
to the exact code that built it.

The consequence to be aware of: a diff of this branch against `main` will show the biomass-id,
compound-column and path changes as though they were ours to make, when `51834cb` already has its
own versions of all three. If this work is ever proposed upstream, the right move is a fresh
branch cut from `51834cb` carrying just the SCIP backend — not a rebase of this one.

## Reference data

The release-3.8 files — `universal_v3.8.csv`, `bigModelv3.8b.sbml`, `NameMappingFinalv5.csv` —
are **public upstream content**, added in `5906a0d` ("Added new files for the new version"). They
are not present on this branch only because `fd4e100` predates them; `.gitignore` excludes them so
that a local copy dropped into `data/reactionDatabase/` is not committed back by accident. Obtain
them from upstream:

```bash
git fetch upstream
git show 5906a0d:data/reactionDatabase/universal_v3.8.csv     > data/reactionDatabase/universal_v3.8.csv
git show 5906a0d:data/reactionDatabase/bigModelv3.8b.sbml     > data/reactionDatabase/bigModelv3.8b.sbml
git show 5906a0d:data/reactionDatabase/NameMappingFinalv5.csv > data/reactionDatabase/NameMappingFinalv5.csv
```

`bin/carvefungi_paths.py` picks them up automatically once present.

See [CHANGES.md](CHANGES.md) for the file-by-file detail.

---

# CarveFungi

CarveFungi is a genome-scale metabolic model reconstruction pipeline able to create a compartmentalized metabolic model of any fungal specie from its protein sequences. It is implemented using python.

Requirements:
- Tensorflow
- keras
- biopython
- pandas
- numpy
- cobrapy
- EggNog annotation software: https://github.com/eggnogdb/eggnog-mapper
- Download the deep learning models from " https://doi.org/10.5281/zenodo.18953301".


 CarveFungi uses a deep learning model to predict the cellular localization of the proteins and this information is used to score the reactions. 
![Deep neural network](/images/CNN.png)

CarveMe (https://doi.org/10.1093/nar/gky537,https://github.com/cdanielmachado/carveme) uses the scoring of the reactions to obtain a functional metabolic model that is able to produce biomass.

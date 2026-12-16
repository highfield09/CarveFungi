# Changes in this fork

Fork of [SandraCastilloPriego/CarveFungi](https://github.com/SandraCastilloPriego/CarveFungi)
at `fd4e100`, branch `subo-v38-scip`. Five groups of change, all in `bin/` plus a `scripts/`
directory of run wrappers.

## 1. SCIP replaces CPLEX as the MILP backend (`CarveMeFuncPool.py`)

The carving MILP was written against CPLEX. CPLEX Community Edition refuses models of this size
(error 1016), so a licence was required to run the tool at all. This fork ports the formulation
to **SCIP** via PySCIPOpt: variables, constraints, objective, solution-pool retrieval and the
gap/verbosity controls are all expressed through SCIP instead.

Added controls, surfaced through `run_carvefungi_headless.py`:

| option | meaning |
|---|---|
| `--scip-verbosity` | SCIP message level (0 silences the solver) |
| `--max-stored-solutions` | size of the solution pool SCIP keeps |
| `--return-solutions` | how many pool members are written out |
| `--pool-relgap` | relative gap within which a pool member is accepted |

This is the largest change (~700 lines). It does not alter the model formulation, only the
solver it is expressed in.

## 2. Reference release resolved at runtime (`carvefungi_paths.py`, new)

Upstream hardcodes `../data/reactionDatabase/<file>`, which resolves only when the working
directory happens to be `bin/`. This module resolves those files from the repository's own
location, so the scripts run from anywhere, and it selects between reference releases:

* `$CARVEFUNGI_DATA` overrides the reaction-database directory.
* `$CARVEFUNGI_REF_VERSION` (`2.21` or `3.8`) forces a release; otherwise the newest release
  whose three files are all present is used, so an unmodified checkout still works on 2.21.

## 3. Release-agnostic biomass reaction (`CarveMeFuncPool.py`, `CreateModelEggNogPool.py`)

Release 2.21 names the biomass reaction `BIOMASS`; release 3.8 names it `BIOMASS_C`. Upstream
hardcodes `BIOMASS`, so running it against 3.8 fails with

    The universal model does not contain the required BIOMASS reaction.

`biomass_id()` resolves whichever is present, at every site that referenced the name (the guard,
the minimum-growth constraint, the objective, and the biomass rebuild). The tool now runs
against either release without editing. The regex fallbacks in `EggNogScoring.py` are
deliberately left matching the bare string `BIOMASS`, which is a prefix of `BIOMASS_C` and so
matches both, as upstream intends.

## 4. Compound-id column follows the release (`CreateModelEggNogPool.py`)

`NameMappingFinalv3.csv` (2.21) names the compound-id column `id`; `NameMappingFinalv5.csv`
(3.8) names it `IDs`. The five lookups against that column now ask `compound_id_column()`.
Without this the annotation step raises `KeyError: 'id'` *after* the MILP has solved, losing the
whole run.

## 5. Regex string literals made raw (`EggNogScoring.py`, `CreateModelEggNogPool.py`)

Five patterns such as `'UF\d{5}'` were written as plain strings, which Python 3.12 reports as
`SyntaxWarning: invalid escape sequence '\d'`. They are now raw strings. One also had an
unescaped `.` where a literal dot was meant (`-M-\d+.\d+` to `-M-\d+\.\d+`).

## Not included here

The 3.8 reference files (`universal_v3.8.csv`, `bigModelv3.8b.sbml`, `NameMappingFinalv5.csv`)
come from the CarveFungi authors and are **not** redistributed in this fork. Install them into
`data/reactionDatabase/` to run against 3.8.

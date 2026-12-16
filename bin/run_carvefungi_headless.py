#!/usr/bin/env python3
"""
Headless CarveFungi reconstruction for sample 5411_YL using PySCIPOpt/SCIP.

This script reproduces the runtime compatibility work previously performed in
the Jupyter notebook, but runs as a normal Python process:

  * validates the known 5411_YL FASTA, eggNOG and localization inputs;
  * imports the installed SCIP-backed CarveMeFuncPool.py;
  * verifies that PySCIPOpt is the active MILP backend;
  * installs the modern named-column eggNOG parser at runtime;
  * invokes CreateModelEggNogPool.carveFungi_pipeline(...);
  * validates that expected CarveFungi outputs were produced.

Run with ``python -u`` and redirect stdout/stderr directly to a regular file.
That removes Jupyter WebSockets, IOPub buffering and notebook kernel output
pipes from the long-running SCIP solve.
"""

from __future__ import annotations

import argparse
import inspect
import json
import os
import pickle
import platform
import shutil
import subprocess
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from Bio import SeqIO


# This file lives in <CarveFungi>/bin, so the install root is its own parent. $PROJECT (the
# surrounding analysis project) is only needed by callers that pass project-relative inputs.
BIN = Path(__file__).resolve().parent
CARVEFUNGI_ROOT = BIN.parent
PROJECT = Path(os.environ.get("PROJECT", CARVEFUNGI_ROOT.parent.parent))
RESULTS = CARVEFUNGI_ROOT / "results"

DEFAULT_MODEL_ID = "5411_YL"
DEFAULT_FASTA = (
    CARVEFUNGI_ROOT
    / "data"
    / "annotations"
    / "fasta"
    / "5411_YL.proteins.fa"
)
DEFAULT_EGGNOG = (
    CARVEFUNGI_ROOT
    / "data"
    / "annotations"
    / "functional"
    / "5411_YL.emapper.annotations"
)
DEFAULT_LOCALIZATION = (
    CARVEFUNGI_ROOT
    / "data"
    / "annotations"
    / "localization"
    / "5411_YL.loc_pred"
)
UNIVERSAL_CSV = (
    CARVEFUNGI_ROOT
    / "data"
    / "reactionDatabase"
    / "universal_v3.8.csv"
)
UNIVERSAL_SBML = (
    CARVEFUNGI_ROOT
    / "data"
    / "reactionDatabase"
    / "bigModelv3.8b.sbml"
)
COMPOUND_MAP = (
    CARVEFUNGI_ROOT
    / "data"
    / "reactionDatabase"
    / "NameMappingFinalv5.csv"
)

# These four constants pin the *original* 5411_YL inputs (the run this script
# was first written for). They are a "did you hand me exactly the expected
# files" guard, and they only fire when --model-id is the default. A legitimate
# re-prediction changes these counts, so pass --skip-legacy-count-checks then.
EXPECTED_FASTA_PROTEINS = 6424
EXPECTED_EGGNOG_ROWS = 5468
EXPECTED_EC_ROWS = 1537
EXPECTED_LOCALIZATION_ROWS = 6424


def timestamp() -> str:
    return datetime.now().strftime("%Y%m%dT%H%M%S")


def print_header(title: str) -> None:
    print()
    print("=" * 78)
    print(title)
    print("=" * 78, flush=True)


def require_paths(paths: dict[str, Path]) -> None:
    missing: list[tuple[str, Path]] = []

    for label, path in paths.items():
        exists = path.exists()
        print(f"{label:30s} {'OK' if exists else 'MISSING'}  {path}")

        if exists and path.is_symlink():
            print(f"{'':30s} -> {path.resolve()}")

        if not exists:
            missing.append((label, path))

    if missing:
        details = "\n".join(f"- {label}: {path}" for label, path in missing)
        raise FileNotFoundError(
            "Required CarveFungi inputs are missing:\n" + details
        )


def read_eggnog_annotations(path: Path) -> pd.DataFrame:
    """
    Read modern eggNOG-mapper output by locating its comment-prefixed header.
    """

    path = Path(path)
    header: list[str] | None = None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith("#"):
                continue

            candidate = line.lstrip("#").rstrip("\r\n").split("\t")
            lowered = {column.strip().lower() for column in candidate}

            if (
                ("query" in lowered or "query_name" in lowered)
                and "score" in lowered
                and "ec" in lowered
            ):
                header = [column.strip() for column in candidate]
                break

    if header is None:
        raise ValueError(
            "Could not locate an eggNOG header containing query, score and EC "
            f"in {path}"
        )

    table = pd.read_csv(
        path,
        sep="\t",
        comment="#",
        names=header,
        header=None,
        dtype=str,
        low_memory=False,
    )
    table = table.dropna(how="all").copy()

    query_candidates = ["query", "query_name", "#query", "#query_name"]
    query_column = next(
        (name for name in query_candidates if name in table.columns),
        None,
    )

    if query_column is None:
        raise KeyError(
            f"No query column found. Columns: {table.columns.tolist()}"
        )

    if query_column != "query":
        table = table.rename(columns={query_column: "query"})

    for required in ("query", "score", "EC"):
        if required not in table.columns:
            raise KeyError(
                f"Required eggNOG column {required!r} is absent."
            )

    table["query"] = table["query"].astype(str).str.strip()
    table["score_numeric"] = pd.to_numeric(
        table["score"],
        errors="coerce",
    )

    return table


def split_ec_values(value: object) -> list[str]:
    if pd.isna(value):
        return []

    output: list[str] = []

    for item in str(value).split(","):
        ec = item.strip()

        if ec.startswith("EC:"):
            ec = ec[3:]

        if ec and ec != "-":
            output.append(ec)

    return output


def validate_inputs(
    fasta: Path,
    eggnog: Path,
    localization_path: Path,
    model_id: str,
    check_legacy_counts: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    print_header("Input integrity checks")

    functional_annotation = read_eggnog_annotations(eggnog)

    usable_ec = functional_annotation[
        functional_annotation["EC"].notna()
        & functional_annotation["EC"].astype(str).str.strip().ne("")
        & functional_annotation["EC"].astype(str).str.strip().ne("-")
        & functional_annotation["score_numeric"].notna()
    ].copy()

    fasta_ids = [
        record.id
        for record in SeqIO.parse(str(fasta), "fasta")
    ]
    fasta_id_set = set(fasta_ids)

    localization = pd.read_csv(localization_path)

    required_localization_columns = {"E", "M", "P", "O", "Ids"}
    missing_columns = required_localization_columns - set(
        localization.columns
    )

    if missing_columns:
        raise KeyError(
            "Localization file is missing columns: "
            f"{sorted(missing_columns)}"
        )

    score_columns = [
        column
        for column in ("E", "M", "P", "O", "Ex", "N")
        if column in localization.columns
    ]

    for column in score_columns:
        localization[column] = pd.to_numeric(
            localization[column],
            errors="coerce",
        )

    print("FASTA proteins:", len(fasta_ids))
    print("Unique FASTA IDs:", len(fasta_id_set))
    print("eggNOG annotation rows:", len(functional_annotation))
    print("Rows with usable EC annotations:", len(usable_ec))
    print("Localization rows:", len(localization))
    print(
        "Unique localization IDs:",
        localization["Ids"].astype(str).nunique(),
    )

    if check_legacy_counts and model_id == DEFAULT_MODEL_ID and len(fasta_ids) != EXPECTED_FASTA_PROTEINS:
        raise ValueError(
            f"Expected {EXPECTED_FASTA_PROTEINS} FASTA proteins, "
            f"observed {len(fasta_ids)}"
        )

    if len(fasta_ids) != len(fasta_id_set):
        raise ValueError("The protein FASTA contains duplicate IDs.")

    if check_legacy_counts and model_id == DEFAULT_MODEL_ID and len(functional_annotation) != EXPECTED_EGGNOG_ROWS:
        raise ValueError(
            f"Expected {EXPECTED_EGGNOG_ROWS} eggNOG rows, "
            f"observed {len(functional_annotation)}"
        )

    if check_legacy_counts and model_id == DEFAULT_MODEL_ID and len(usable_ec) != EXPECTED_EC_ROWS:
        raise ValueError(
            f"Expected {EXPECTED_EC_ROWS} EC-bearing rows, "
            f"observed {len(usable_ec)}"
        )

    if check_legacy_counts and model_id == DEFAULT_MODEL_ID and len(localization) != EXPECTED_LOCALIZATION_ROWS:
        raise ValueError(
            f"Expected {EXPECTED_LOCALIZATION_ROWS} localization rows, "
            f"observed {len(localization)}"
        )

    if localization["Ids"].astype(str).duplicated().any():
        raise ValueError("The localization file contains duplicate IDs.")

    if localization[score_columns].isna().any().any():
        raise ValueError(
            "The localization file contains missing/non-numeric scores."
        )

    localization_id_set = set(localization["Ids"].astype(str))
    eggnog_id_set = set(functional_annotation["query"].astype(str))
    ec_id_set = set(usable_ec["query"].astype(str))

    if eggnog_id_set - fasta_id_set:
        raise ValueError("Some eggNOG query IDs are absent from the FASTA.")

    if eggnog_id_set - localization_id_set:
        raise ValueError(
            "Some eggNOG query IDs are absent from localization."
        )

    if ec_id_set - localization_id_set:
        raise ValueError(
            "Some EC-bearing IDs are absent from localization."
        )

    if fasta_id_set != localization_id_set:
        raise ValueError(
            "The FASTA and localization ID sets are not identical."
        )

    print("Input identifiers and known counts are valid.", flush=True)

    return functional_annotation, usable_ec


def archive_existing_outputs(model_id: str) -> Path | None:
    RESULTS.mkdir(parents=True, exist_ok=True)

    existing_outputs = sorted(
        path
        for path in RESULTS.iterdir()
        if path.name.startswith(model_id)
    )

    if not existing_outputs:
        print("No existing top-level outputs use this model prefix.")
        return None

    archive_dir = (
        RESULTS
        / "archive"
        / f"{model_id}_{timestamp()}"
    )
    archive_dir.mkdir(parents=True, exist_ok=False)

    print("Archiving existing outputs to:", archive_dir)

    for path in existing_outputs:
        destination = archive_dir / path.name
        print("  ", path, "->", destination)
        shutil.move(str(path), str(destination))

    return archive_dir


def import_carvefungi_modules() -> tuple[object, object, object]:
    if str(BIN) not in sys.path:
        sys.path.insert(0, str(BIN))

    import EggNogScoring
    import CarveMeFuncPool
    import CreateModelEggNogPool

    print_header("Solver and pipeline verification")
    print("EggNogScoring:", Path(EggNogScoring.__file__).resolve())
    print(
        "CreateModelEggNogPool:",
        Path(CreateModelEggNogPool.__file__).resolve(),
    )
    print(
        "CarveMeFuncPool:",
        Path(CarveMeFuncPool.__file__).resolve(),
    )

    if not hasattr(CarveMeFuncPool, "Model"):
        raise RuntimeError(
            "CarveMeFuncPool does not expose PySCIPOpt Model. "
            "The old CPLEX implementation may still be installed."
        )

    backend = CarveMeFuncPool.Model.__module__
    print("CarveFungi MILP backend:", backend)

    if not backend.startswith("pyscipopt"):
        raise RuntimeError(
            f"Expected PySCIPOpt/SCIP backend, observed {backend}"
        )

    minmax_source = inspect.getsource(
        CarveMeFuncPool.minmax_reduction
    )

    if "===== SCIP MILP SIZE =====" not in minmax_source:
        raise RuntimeError(
            "The loaded minmax_reduction function is not the expected "
            "SCIP implementation."
        )

    signature = inspect.signature(
        CreateModelEggNogPool.carveFungi_pipeline
    )
    expected_parameters = [
        "fungi_id",
        "eggnog_file",
        "compartment_file",
    ]

    if list(signature.parameters) != expected_parameters:
        raise RuntimeError(
            "Unexpected carveFungi_pipeline signature. "
            f"Expected {expected_parameters}, "
            f"observed {list(signature.parameters)}"
        )

    # The pipeline performs ordinary COBRApy LP optimization after pruning.
    try:
        import cobra

        configuration = cobra.Configuration()
        configuration.solver = "glpk"
        print("COBRApy downstream LP solver:", configuration.solver)
    except Exception as exc:
        print(
            "WARNING: could not explicitly set COBRApy GLPK solver:",
            exc,
        )

    return EggNogScoring, CarveMeFuncPool, CreateModelEggNogPool


def install_modern_eggnog_parser(
    model_id: str,
    EggNogScoring: object,
    CreateModelEggNogPool: object,
) -> None:
    very_small_number_neg = EggNogScoring.VERY_SMALL_NUMBER_NEG
    scale = EggNogScoring.SCALE

    def get_gene_to_score_dict_eggnog_v2(
        fungi_id: str,
        annotation_file: str | Path,
    ):
        universal = pd.read_csv(UNIVERSAL_CSV).where(
            pd.notnull,
            "",
        )

        universal_ecs = sorted(
            {
                ec.strip()
                for value in universal["ECs"].astype(str)
                for ec in value.split("|")
                if ec.strip()
            }
        )

        annotation = read_eggnog_annotations(
            Path(annotation_file)
        )
        annotation = annotation[
            annotation["EC"].notna()
            & annotation["EC"].astype(str).str.strip().ne("")
            & annotation["EC"].astype(str).str.strip().ne("-")
            & annotation["score_numeric"].notna()
        ].copy()

        if annotation.empty:
            raise ValueError(
                "No usable EC annotations were found in the eggNOG file."
            )

        gene_to_ec_scores: dict[str, dict[str, float]] = {}

        for _, row in annotation.iterrows():
            gene = str(row["query"]).strip()
            score = float(row["score_numeric"])

            if not gene:
                continue

            gene_scores = gene_to_ec_scores.setdefault(gene, {})

            for ec in split_ec_values(row["EC"]):
                previous = gene_scores.get(ec)
                gene_scores[ec] = (
                    score
                    if previous is None
                    else max(previous, score)
                )

        if not gene_to_ec_scores:
            raise ValueError(
                "No gene-to-EC score relationships could be constructed."
            )

        corrected_gene_scores = {
            gene: {
                ec: (
                    very_small_number_neg
                    if ec.endswith(".-")
                    else score
                )
                for ec, score in ec_scores.items()
            }
            for gene, ec_scores in gene_to_ec_scores.items()
        }

        ec_to_score_maximum: dict[str, float] = {}

        for ec_scores in corrected_gene_scores.values():
            for ec, score in ec_scores.items():
                ec_to_score_maximum[ec] = max(
                    ec_to_score_maximum.get(
                        ec,
                        float("-inf"),
                    ),
                    score,
                )

        if not ec_to_score_maximum:
            raise ValueError("No EC scores were available for scaling.")

        maximum_score = max(ec_to_score_maximum.values())

        if maximum_score <= 0:
            raise ValueError(
                "The maximum eggNOG score is not positive: "
                f"{maximum_score}"
            )

        ec_to_score_final = {
            ec: min(score * scale / maximum_score, scale)
            for ec, score in ec_to_score_maximum.items()
        }

        ec_to_gene_scores: dict[str, dict[str, float]] = {}

        for gene, ec_scores in corrected_gene_scores.items():
            for ec, score in ec_scores.items():
                ec_to_gene_scores.setdefault(ec, {})[gene] = score

        ecs_to_genes_dictionary: dict[str, list[str]] = {}

        for ec in universal_ecs:
            gene_scores = ec_to_gene_scores.get(ec, {})

            if gene_scores:
                best = max(gene_scores.values())
                genes = sorted(
                    gene
                    for gene, score in gene_scores.items()
                    if score > best - 50
                )
            else:
                genes = []

            ecs_to_genes_dictionary[ec] = genes

        RESULTS.mkdir(parents=True, exist_ok=True)
        gene_ec_path = RESULTS / f"{fungi_id}_GeneEc.npy"

        with gene_ec_path.open("wb") as handle:
            pickle.dump(
                ecs_to_genes_dictionary,
                handle,
                protocol=pickle.HIGHEST_PROTOCOL,
            )

        print("Modern eggNOG compatibility parser:")
        print("  EC-bearing annotation rows:", len(annotation))
        print(
            "  Genes with at least one EC:",
            len(corrected_gene_scores),
        )
        print(
            "  Distinct annotated EC values:",
            len(ec_to_score_final),
        )
        print(
            "  Universal EC keys:",
            len(ecs_to_genes_dictionary),
        )
        print("  Gene–EC dictionary:", gene_ec_path, flush=True)

        return ec_to_score_final, ecs_to_genes_dictionary

    EggNogScoring.get_gene_to_score_dict = (
        get_gene_to_score_dict_eggnog_v2
    )
    CreateModelEggNogPool.EggNogScoring.get_gene_to_score_dict = (
        get_gene_to_score_dict_eggnog_v2
    )

    # Compatibility workaround used by the notebook.
    CreateModelEggNogPool.np = np

    print("Modern eggNOG parser installed at runtime.", flush=True)


def git_commit() -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=CARVEFUNGI_ROOT,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
    except Exception as exc:
        return f"unavailable ({exc})"


def configure_scip_environment(args: argparse.Namespace) -> None:
    os.environ["CARVEFUNGI_SCIP_VERBOSITY"] = str(
        args.scip_verbosity
    )
    os.environ["CARVEFUNGI_SCIP_MAX_STORED_SOLUTIONS"] = str(
        args.max_stored_solutions
    )
    os.environ["CARVEFUNGI_SCIP_RETURN_SOLUTIONS"] = str(
        args.return_solutions
    )
    os.environ["CARVEFUNGI_SCIP_POOL_RELGAP"] = str(
        args.pool_relgap
    )

    if args.time_limit is not None:
        os.environ["CARVEFUNGI_SCIP_TIME_LIMIT"] = str(
            args.time_limit
        )
    else:
        os.environ.pop(
            "CARVEFUNGI_SCIP_TIME_LIMIT",
            None,
        )

    if args.memory_mb is not None:
        os.environ["CARVEFUNGI_SCIP_MEMORY_MB"] = str(
            args.memory_mb
        )
    else:
        os.environ.pop(
            "CARVEFUNGI_SCIP_MEMORY_MB",
            None,
        )


def validate_outputs(model_id: str) -> list[Path]:
    output_files = sorted(
        path
        for path in RESULTS.iterdir()
        if path.is_file() and path.name.startswith(model_id)
    )

    print_header("Output validation")

    for path in output_files:
        print(f"{path.stat().st_size:12d}  {path.name}")

    expected_gene_ec = RESULTS / f"{model_id}_GeneEc.npy"
    expected_annotations = RESULTS / f"{model_id}_annotations.csv"
    sbml_files = [
        path
        for path in output_files
        if path.suffix.lower() in {".xml", ".sbml"}
    ]

    missing_messages: list[str] = []

    if not expected_gene_ec.is_file():
        missing_messages.append(str(expected_gene_ec))

    if not expected_annotations.is_file():
        missing_messages.append(str(expected_annotations))

    if not sbml_files:
        missing_messages.append(
            f"at least one {model_id}*.sbml or {model_id}*.xml"
        )

    if missing_messages:
        raise RuntimeError(
            "Pipeline returned, but expected outputs are missing:\n- "
            + "\n- ".join(missing_messages)
        )

    print("Expected GeneEc, annotation and SBML outputs exist.")
    return output_files


def write_manifest(
    model_id: str,
    fasta: Path,
    eggnog: Path,
    localization: Path,
    elapsed_seconds: float,
    output_files: Iterable[Path],
    args: argparse.Namespace,
) -> Path:
    manifest = {
        "created_at": datetime.now().astimezone().isoformat(),
        "status": "completed",
        "model_id": model_id,
        "mode": "headless_python_scip",
        "python_executable": sys.executable,
        "python_version": platform.python_version(),
        "carvefungi_root": str(CARVEFUNGI_ROOT),
        "carvefungi_git_commit": git_commit(),
        "elapsed_seconds": elapsed_seconds,
        "inputs": {
            "fasta": str(fasta.resolve()),
            "eggnog": str(eggnog.resolve()),
            "localization": str(localization.resolve()),
        },
        "solver": {
            "backend": "pyscipopt",
            "verbosity": args.scip_verbosity,
            "max_stored_solutions": args.max_stored_solutions,
            "return_solutions": args.return_solutions,
            "pool_relgap": args.pool_relgap,
            "time_limit": args.time_limit,
            "memory_mb": args.memory_mb,
        },
        "outputs": [
            {
                "path": str(path.resolve()),
                "bytes": path.stat().st_size,
            }
            for path in output_files
        ],
    }

    manifest_path = (
        RESULTS
        / f"{model_id}_headless_reconstruction_manifest.json"
    )
    manifest_path.write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )

    return manifest_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run the 5411_YL CarveFungi SCIP reconstruction as a "
            "headless Python process."
        )
    )
    parser.add_argument(
        "--model-id",
        default=DEFAULT_MODEL_ID,
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        default=DEFAULT_FASTA,
    )
    parser.add_argument(
        "--eggnog",
        type=Path,
        default=DEFAULT_EGGNOG,
    )
    parser.add_argument(
        "--localization",
        type=Path,
        default=DEFAULT_LOCALIZATION,
    )
    parser.add_argument(
        "--archive-existing",
        action="store_true",
        help=(
            "Archive existing top-level result files beginning with "
            "the model ID before running."
        ),
    )
    parser.add_argument(
        "--scip-verbosity",
        type=int,
        default=0,
        choices=range(0, 6),
    )
    parser.add_argument(
        "--max-stored-solutions",
        type=int,
        default=100,
    )
    parser.add_argument(
        "--return-solutions",
        type=int,
        default=5,
    )
    parser.add_argument(
        "--pool-relgap",
        type=float,
        default=0.001,
    )
    parser.add_argument(
        "--time-limit",
        type=float,
        default=None,
        help="Optional SCIP time limit in seconds.",
    )
    parser.add_argument(
        "--memory-mb",
        type=float,
        default=None,
        help="Optional SCIP memory limit in MB.",
    )
    parser.add_argument(
        "--skip-legacy-count-checks",
        action="store_true",
        help="skip the hard-coded 5411_YL input-count assertions (needed after "
             "any re-prediction, which legitimately changes those counts)",
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help=(
            "Validate paths, inputs, parser and SCIP routing, then exit "
            "before constructing the reconstruction MILP."
        ),
    )
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    fasta = args.fasta.resolve()
    eggnog = args.eggnog.resolve()
    localization = args.localization.resolve()
    model_id = args.model_id

    print_header("Headless CarveFungi SCIP reconstruction")
    print("Started:", datetime.now().astimezone().isoformat())
    print("Model ID:", model_id)
    print("Python:", sys.executable)
    print("Working directory before setup:", Path.cwd())
    print("SCIP verbosity:", args.scip_verbosity)
    print("FASTA:", fasta)
    print("eggNOG:", eggnog)
    print("Localization:", localization, flush=True)

    configure_scip_environment(args)

    required_paths = {
        "CarveFungi root": CARVEFUNGI_ROOT,
        "bin directory": BIN,
        "results parent": RESULTS.parent,
        "protein FASTA": fasta,
        "eggNOG annotation": eggnog,
        "localization prediction": localization,
        "universal CSV": UNIVERSAL_CSV,
        "universal SBML": UNIVERSAL_SBML,
        "compound mapping": COMPOUND_MAP,
        "EggNogScoring.py": BIN / "EggNogScoring.py",
        "CreateModelEggNogPool.py": BIN / "CreateModelEggNogPool.py",
        "CarveMeFuncPool.py": BIN / "CarveMeFuncPool.py",
    }
    require_paths(required_paths)
    RESULTS.mkdir(parents=True, exist_ok=True)

    validate_inputs(
        check_legacy_counts=not args.skip_legacy_count_checks,
        fasta=fasta,
        eggnog=eggnog,
        localization_path=localization,
        model_id=model_id,
    )

    EggNogScoring, _, CreateModelEggNogPool = (
        import_carvefungi_modules()
    )

    install_modern_eggnog_parser(
        model_id=model_id,
        EggNogScoring=EggNogScoring,
        CreateModelEggNogPool=CreateModelEggNogPool,
    )

    if args.check_only:
        print_header("CHECK-ONLY PASSED")
        print(
            "Inputs, modern eggNOG parser and SCIP routing are valid."
        )
        return 0

    existing_outputs = sorted(
        path
        for path in RESULTS.iterdir()
        if path.name.startswith(model_id)
    )

    if existing_outputs and not args.archive_existing:
        names = "\n".join(
            f"- {path.name}"
            for path in existing_outputs
        )
        raise FileExistsError(
            "Existing top-level outputs could trigger cache reuse or "
            "overwriting. Rerun with --archive-existing.\n" + names
        )

    if existing_outputs:
        archive_existing_outputs(model_id)

    print_header("Starting official CarveFungi pipeline")
    print("Execution directory:", BIN, flush=True)

    original_cwd = Path.cwd()
    start_time = time.time()

    try:
        os.chdir(BIN)
        CreateModelEggNogPool.carveFungi_pipeline(
            model_id,
            str(eggnog),
            str(localization),
        )
    finally:
        os.chdir(original_cwd)

    elapsed_seconds = time.time() - start_time
    output_files = validate_outputs(model_id)

    manifest_path = write_manifest(
        model_id=model_id,
        fasta=fasta,
        eggnog=eggnog,
        localization=localization,
        elapsed_seconds=elapsed_seconds,
        output_files=output_files,
        args=args,
    )

    print_header("HEADLESS RECONSTRUCTION COMPLETED")
    print(
        f"Elapsed: {elapsed_seconds / 60:.2f} minutes"
    )
    print("Manifest:", manifest_path)
    print("Finished:", datetime.now().astimezone().isoformat())
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except SystemExit:
        raise
    except BaseException:
        print_header("HEADLESS RECONSTRUCTION FAILED")
        traceback.print_exc()
        sys.exit(1)

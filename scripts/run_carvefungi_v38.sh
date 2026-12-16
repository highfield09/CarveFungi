#!/usr/bin/env bash
# CarveFungi reconstruction for the three yeast candidates against the
# upstream v3.8 reference (commit 51834cb, 2026-09-14).
#
# Isolation: this uses software/CarveFungi_v3.8, a copy of the v2.21 install
# whose data/reactionDatabase holds universal_v3.8.csv, bigModelv3.8b.sbml and
# NameMappingFinalv5.csv. The production v2.21 install is untouched.
#
# Inputs are byte-identical to the 20_predict_v3 (v2.21) run, so the reference
# version is the only variable between the two sets of models.
#
# Storage policy: all scratch under $HOME/.tmp; nothing in /tmp or /var/tmp.

set -uo pipefail

source "${CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}"
conda activate carvefungi

PROJECT="${PROJECT:?set PROJECT to the project root (the folder holding 20_predict_v3/, 28_carvefungi_v38/, software/)}"
CF="$PROJECT/software/CarveFungi_v3.8"
RUNNER="$CF/bin/run_carvefungi_headless.py"
OUT="$PROJECT/28_carvefungi_v38"
V3="$PROJECT/20_predict_v3"

export TMPDIR="$HOME/.tmp/jobs"
mkdir -p "$TMPDIR" "$OUT/logs"
export PYTHONUNBUFFERED=1
export CARVEFUNGI_SCIP_VERBOSITY=0

STAMP="$(date +%Y%m%dT%H%M%S)"
BATCH="$OUT/logs/batch_${STAMP}"
mkdir -p "$BATCH"
ln -sfn "$BATCH" "$OUT/logs/batch_latest"

exec > >(tee -a "$BATCH/batch.log") 2>&1

echo "============================================================"
echo "CarveFungi v3.8 reconstruction - 3 yeast candidates"
echo "Started:   $(date --iso-8601=seconds)"
echo "Install:   $CF"
echo "Reference: universal_v3.8.csv / bigModelv3.8b.sbml / NameMappingFinalv5.csv"
echo "Batch:     $BATCH"
echo "============================================================"

# Same inputs as the v2.21 v3 run (see enrichment/carvefungi_v3_rerun_*.log).
FASTA_1337="$V3/predict/1337/fun/annotate_results/Kluyveromyces_lactis_KL_1337.proteins.fa"
EGGNOG_1337="$V3/enrichment/1337/evidence/eggnog.emapper.annotations"
LOC_1337="$V3/enrichment/1337/carvefungi/1337_KL.loc_pred"

FASTA_5411="$V3/predict/5411/fun/annotate_results/Yarrowia_lipolytica_YL_5411.proteins.fa"
EGGNOG_5411="$V3/enrichment/5411/evidence/eggnog.emapper.annotations"
LOC_5411="$V3/enrichment/5411/carvefungi/5411_YL.loc_pred"

FASTA_4204="$V3/predict/4204/fun_gc4204_precomputed_augustus/annotate_results/Geotrichum_candidum_GC_4204.proteins.fa"
EGGNOG_4204="$V3/enrichment/4204/evidence/eggnog.emapper.annotations"
LOC_4204="$V3/enrichment/4204/carvefungi/4204_GC.loc_pred"

check_file() {
    if [ ! -f "$1" ]; then
        echo "ERROR: required file not found: $1"
        touch "$BATCH/batch_failed"
        exit 1
    fi
    echo "FOUND: $1"
}

echo
echo "-- input check ------------------------------------------------"
for p in "$RUNNER" \
    "$CF/data/reactionDatabase/universal_v3.8.csv" \
    "$CF/data/reactionDatabase/bigModelv3.8b.sbml" \
    "$CF/data/reactionDatabase/NameMappingFinalv5.csv" \
    "$FASTA_1337" "$EGGNOG_1337" "$LOC_1337" \
    "$FASTA_5411" "$EGGNOG_5411" "$LOC_5411" \
    "$FASTA_4204" "$EGGNOG_4204" "$LOC_4204"
do
    check_file "$p"
done

python -m py_compile "$RUNNER" || { echo "ERROR: runner does not compile"; exit 1; }

run_one() {
    local model_id="$1" fasta="$2" eggnog="$3" loc="$4" mode="$5"
    local run_dir="$BATCH/$model_id"
    mkdir -p "$run_dir"

    local log="$run_dir/${model_id}_${mode}.log"
    local extra=()
    [ "$mode" = "preflight" ] && extra+=(--check-only) || extra+=(--archive-existing)

    echo
    echo "============================================================"
    echo "$model_id  [$mode]  start $(date --iso-8601=seconds)"
    echo "  log: $log"
    echo "============================================================"

    ( cd "$CF/bin" && python "$RUNNER" \
        --model-id "$model_id" \
        --fasta "$fasta" \
        --eggnog "$eggnog" \
        --localization "$loc" \
        --skip-legacy-count-checks \
        --scip-verbosity 0 \
        --max-stored-solutions 100 \
        --return-solutions 5 \
        --pool-relgap 0.001 \
        "${extra[@]}" ) > "$log" 2>&1
    local rc=$?

    echo "$model_id [$mode] exit=$rc  end $(date --iso-8601=seconds)"
    if [ $rc -ne 0 ]; then
        echo "---- last 40 lines of $log ----"
        tail -40 "$log"
        touch "$BATCH/${model_id}_${mode}_failed"
    fi
    return $rc
}

# Phase 1: preflight every species before committing to any long solve.
echo
echo "=== PHASE 1: preflight (--check-only) ==="
pf_fail=0
run_one 1337_KL "$FASTA_1337" "$EGGNOG_1337" "$LOC_1337" preflight || pf_fail=1
run_one 5411_YL "$FASTA_5411" "$EGGNOG_5411" "$LOC_5411" preflight || pf_fail=1
run_one 4204_GC "$FASTA_4204" "$EGGNOG_4204" "$LOC_4204" preflight || pf_fail=1

if [ $pf_fail -ne 0 ]; then
    echo
    echo "ABORT: at least one preflight failed; no reconstruction started."
    touch "$BATCH/batch_failed"
    exit 1
fi

# Phase 2: full reconstructions, sequential.
echo
echo "=== PHASE 2: reconstruction ==="
rc_total=0
for spec in "1337_KL:$FASTA_1337:$EGGNOG_1337:$LOC_1337" \
            "5411_YL:$FASTA_5411:$EGGNOG_5411:$LOC_5411" \
            "4204_GC:$FASTA_4204:$EGGNOG_4204:$LOC_4204"
do
    IFS=':' read -r mid fa eg lo <<< "$spec"
    run_one "$mid" "$fa" "$eg" "$lo" reconstruction || rc_total=1

    # Move results out of the install and into the project folder.
    mkdir -p "$OUT/$mid"
    for f in "$CF/results/${mid}"*.sbml "$CF/results/${mid}"*.csv; do
        [ -e "$f" ] && cp --reflink=never "$f" "$OUT/$mid/" && echo "  kept $(basename "$f")"
    done
done

echo
echo "============================================================"
echo "Finished: $(date --iso-8601=seconds)  overall_rc=$rc_total"
echo "Outputs:  $OUT/<model_id>/"
echo "============================================================"
exit $rc_total

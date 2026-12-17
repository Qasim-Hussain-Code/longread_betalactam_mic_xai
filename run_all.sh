#!/usr/bin/env bash
# run every stage and time it
# step 03 is slow, keep its cache
# usage: bash run_all.sh [--force] [--from NN]
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
mkdir -p logs results/tables results/figures data/raw

FORCE=0
FROM=""
PYTHON="${PYTHON:-python}"

usage() {
    cat <<'EOF'
usage: bash run_all.sh [--force] [--from NN] [--help]

  --force     run a stage even when its output is already there
  --from NN   start at this stage (01, 02, 02c, 03, qc, gate, 04, 05, 99)
  --help      this message

stages:
  00   check whether BV-BRC alone can supply the cohort, not part of the run
  01   the cohort, closed genomes with a quantitative MIC
  02   lineage blocks for the blocked split
  02c  how many isolates have both Illumina and long reads
  03   the mechanism features, from the genome annotation
  qc   how much of the signal is the annotation
  gate the gate report, pass or fail
  04   ablation ladder, controls and SHAP, see results/README.md first
  05   figures
  99   provenance record
EOF
}

################## read the options ##################
while [ $# -gt 0 ]; do
    case "$1" in
        --force) FORCE=1; shift ;;
        --from) FROM="$2"; shift 2 ;;
        --help|-h) usage; exit 0 ;;
        *) echo "unknown option: $1" >&2; usage; exit 2 ;;
    esac
done

SUMMARY="logs/summary.tsv"
[ -f "$SUMMARY" ] || printf "stage\tseconds\tstatus\tfinished\n" > "$SUMMARY"

# no --from, start at the first
started=1
[ -n "$FROM" ] && started=0

run_stage() {
    local tag="$1" script="$2" output="$3"; shift 3
    if [ "$started" -eq 0 ]; then
        if [ "$tag" = "$FROM" ]; then started=1; else return 0; fi
    fi
    if [ "$FORCE" -eq 0 ] && [ -n "$output" ] && [ -e "$output" ]; then
        echo "[$tag] skipped, $output is already there"
        return 0
    fi
    echo "[$tag] $script $*"
    local t0 t1 status
    t0=$(date +%s)
    "$PYTHON" -W ignore -u "$script" "$@"
    status=$?
    t1=$(date +%s)
    printf "%s\t%s\t%s\t%s\n" "$tag" "$((t1 - t0))" "$status" "$(date -u +%FT%TZ)" >> "$SUMMARY"
    if [ "$status" -ne 0 ]; then
        echo "[$tag] failed with status $status" >&2
        exit "$status"
    fi
    echo "[$tag] done in $((t1 - t0)) s"
}

################## run the stages ##################
run_stage 01  scripts/01_fetch_cohort.py        data/raw/cohort_mic_long.csv
run_stage 02  scripts/02_lineage_groups.py      data/raw/lineage_groups.csv
run_stage 02c scripts/02c_paired_read_subset.py results/tables/paired_read_subset.csv
run_stage 03  scripts/03_extract_features.py    data/raw/features_isolate.csv
run_stage qc  scripts/qc_annotation_confound.py data/raw/annotation_completeness.csv
run_stage gate scripts/gate0_feasibility.py     "" --tag full
run_stage 04  scripts/04_train_xai_controlomics.py results/tables/ablation_metrics.csv
run_stage 05  scripts/05_make_figures.py        ""
run_stage 99  scripts/99_provenance.py          ""

echo
echo "stage times are in $SUMMARY"

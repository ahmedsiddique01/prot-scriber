#!/usr/bin/env bash
# Experiment 1: centering. Compares prot-scriber's default centre (the mean) with
#   - the median and the 75th percentile (-q 0.5, -q 0.75; existing option), and
#   - the new --center-at-hit-share S for S = 0.1 ... 0.5 (code: tag hamza/exp01-centering),
# on the Week 1 queries (seed 42), then checks the best S on a second sample (seed 7).
#
# Needs run_week01.sh to have been run first (Swiss-Prot, DIAMOND database, seed-42 hits).
#   bash project/hamza/methods/run_exp01_centering.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ="$(cd "$HERE/.." && pwd)"
REPO="$(cd "$PROJ/../.." && pwd)"
cd "$PROJ"   # relative paths, so the run plans are portable
MAT="material"
OUT="results/exp01_centering"
PY="${PYTHON:-py}"; command -v "$PY" >/dev/null || PY=python3
THREADS="${THREADS:-8}"
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) EXE=.exe ;; *) EXE= ;; esac

(cd "$REPO" && cargo build --release --quiet)
PS="$REPO/target/release/prot-scriber$EXE"
DIAMOND="$MAT/tools/diamond/diamond$EXE"

# run <out_dir> <reference_titles.tsv> <hits.tsv> [prot-scriber options...]
run() {
  local dir="$1" ref="$2" hits="$3"; shift 3
  mkdir -p "$dir"
  [ "$ref" -ef "$dir/reference_titles.tsv" ] || cp "$ref" "$dir/reference_titles.tsv"
  "$PS" -n "$THREADS" "$@" -s "$hits" -o "$dir/prot_scriber_hrds.tsv"
  echo "== $dir $*"
  "$PY" "$HERE/f1_score.py" "$dir/reference_titles.tsv" "$dir/prot_scriber_hrds.tsv" "$hits" "$dir" \
    | grep -E '^mean_F1|precision|recall|eq_1'
}

# Seed 42, hits above 90 % identity removed (same input as results/week01_id90, the baseline)
REF42="results/week01_id90/reference_titles.tsv"
HITS42="$MAT/week01_hits_id90.tsv"
run "$OUT/seed42/quantile0.5"  "$REF42" "$HITS42" -q 0.5
run "$OUT/seed42/quantile0.75" "$REF42" "$HITS42" -q 0.75
for S in 0.1 0.2 0.3 0.4 0.5; do
  run "$OUT/seed42/share$S" "$REF42" "$HITS42" --center-at-hit-share "$S"
done

# Seed 7: a second, independent sample, to check the choice of S is not tuned to seed 42
"$PY" "$HERE/sample_queries.py" "$MAT/uniprot_sprot.fasta" 1000 7 \
  "$MAT/val_seed7_queries.fasta" "$OUT/seed7/reference_titles.tsv"
"$DIAMOND" blastp -p "$THREADS" --quiet -d "$MAT/uniprot_sprot.dmnd" -q "$MAT/val_seed7_queries.fasta" \
  -o "$MAT/val_seed7_diamond.tsv" -f 6 qseqid sseqid pident stitle
"$PY" "$HERE/filter_hits.py" "$MAT/val_seed7_diamond.tsv" "$MAT/val_seed7_hits_id90.tsv" --max-identity 90
run "$OUT/seed7/mean_baseline" "$OUT/seed7/reference_titles.tsv" "$MAT/val_seed7_hits_id90.tsv"
run "$OUT/seed7/share0.4"      "$OUT/seed7/reference_titles.tsv" "$MAT/val_seed7_hits_id90.tsv" --center-at-hit-share 0.4

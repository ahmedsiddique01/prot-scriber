#!/usr/bin/env bash
# Week 1 baseline: grade prot-scriber 0.3.0 on 1,000 random Swiss-Prot proteins with F1.
#
# Run from anywhere (Git Bash on Windows, or bash on Linux/macOS):
#   bash project/hamza/methods/run_week01.sh
#
# Needs: Python 3 (stdlib only), Rust/cargo, curl, unzip. Everything big lands in
# material/ (git-ignored); the graded tables land in results/week01/.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ="$(cd "$HERE/.." && pwd)"          # project/hamza
REPO="$(cd "$PROJ/../.." && pwd)"       # prot-scriber checkout
# Work from project/hamza with relative paths, so the run plans prot-scriber writes next to its
# output name portable paths rather than ones from this computer.
cd "$PROJ"
MAT="material"
RES="results/week01"
mkdir -p "$MAT/tools/diamond" "$RES"

PY="${PYTHON:-py}"; command -v "$PY" >/dev/null || PY=python3
N=1000
SEED=42
THREADS="${THREADS:-8}"
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) EXE=.exe ;; *) EXE= ;; esac

# 1. Swiss-Prot (the answer key and the search database)
if [ ! -f "$MAT/uniprot_sprot.fasta" ]; then
  curl -sSL -o "$MAT/uniprot_sprot.fasta.gz" \
    https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
  curl -sSL -o "$MAT/reldate.txt" \
    https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt
  gunzip -k "$MAT/uniprot_sprot.fasta.gz"
fi
head -2 "$MAT/reldate.txt"

# 2. DIAMOND 2.2.8
DIAMOND="$MAT/tools/diamond/diamond$EXE"
if [ ! -x "$DIAMOND" ]; then
  if [ -n "$EXE" ]; then
    curl -sSL -o "$MAT/tools/diamond/diamond.zip" \
      https://github.com/bbuchfink/diamond/releases/download/v2.2.8/diamond-windows.zip
    (cd "$MAT/tools/diamond" && unzip -o -q diamond.zip)
  else
    curl -sSL https://github.com/bbuchfink/diamond/releases/download/v2.2.8/diamond-linux64.tar.gz \
      | tar -xz -C "$MAT/tools/diamond"
  fi
fi
"$DIAMOND" version

# 3. prot-scriber from this checkout
(cd "$REPO" && cargo build --release --quiet)
PS="$REPO/target/release/prot-scriber$EXE"
"$PS" --version

# 4. Sample the queries (fixed seed) and write the answer key
"$PY" "$HERE/sample_queries.py" "$MAT/uniprot_sprot.fasta" "$N" "$SEED" \
  "$MAT/week01_queries.fasta" "$RES/reference_titles.tsv"

# 5. Search Swiss-Prot with DIAMOND (default settings, top 25 hits per query)
[ -f "$MAT/uniprot_sprot.dmnd" ] || "$DIAMOND" makedb --quiet --in "$MAT/uniprot_sprot.fasta" -d "$MAT/uniprot_sprot"
"$DIAMOND" blastp -p "$THREADS" --quiet -d "$MAT/uniprot_sprot.dmnd" -q "$MAT/week01_queries.fasta" \
  -o "$MAT/week01_diamond.tsv" -f 6 qseqid sseqid pident stitle

# 6. Remove each query's hit on itself
"$PY" "$HERE/filter_hits.py" "$MAT/week01_diamond.tsv" "$MAT/week01_hits_no_self.tsv"

# 7. Name every query with prot-scriber
"$PS" -n "$THREADS" -s "$MAT/week01_hits_no_self.tsv" -o "$RES/prot_scriber_hrds.tsv"

# 8. Grade with F1
"$PY" "$HERE/f1_score.py" "$RES/reference_titles.tsv" "$RES/prot_scriber_hrds.tsv" \
  "$MAT/week01_hits_no_self.tsv" "$RES"

# 9. Same again, but also without hits above 90 % identity (evaluation sketch, step 2).
#    Near-identical hits are usually the same protein in another species and give the
#    answer away. This is the baseline later changes are compared against.
RES90="results/week01_id90"
mkdir -p "$RES90"
cp "$RES/reference_titles.tsv" "$RES90/reference_titles.tsv"
"$PY" "$HERE/filter_hits.py" "$MAT/week01_diamond.tsv" "$MAT/week01_hits_id90.tsv" --max-identity 90
"$PS" -n "$THREADS" -s "$MAT/week01_hits_id90.tsv" -o "$RES90/prot_scriber_hrds.tsv"
"$PY" "$HERE/f1_score.py" "$RES90/reference_titles.tsv" "$RES90/prot_scriber_hrds.tsv" \
  "$MAT/week01_hits_id90.tsv" "$RES90"

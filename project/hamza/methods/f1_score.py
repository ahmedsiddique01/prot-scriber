"""Grade prot-scriber's descriptions (HRDs) against the reference titles with F1.

Re-implements the original R evaluation of the prot-scriber authors
(github.com/usadellab/prot-scriber, branch evaluation_R):
  - wordSet()          in R/funks.R       -> word_set()
  - fScoreCalculator() in R/evaluation.R  -> f1()
  - token blacklist    inst/blacklist_token.txt (copied to f1_blacklist_token.txt)

A title becomes a SET of lower-case words: split at - / ; \\ , : " ' . ( ) | and
whitespace, then every word that a blacklist expression wipes out completely
(protein, putative, of, and, bare numbers, ...) is dropped.

  precision = |pred & ref| / |pred|     (0 if nothing was predicted)
  recall    = |pred & ref| / |ref|
  F1        = 2 * P * R / (P + R)       (0 if P + R == 0)

A query without a prot-scriber description gets F1 = 0 (counted, not skipped).

Also computes an upper bound, "best hit title": for each query the best F1 any
single one of its (filtered) hit titles reaches. The gap between that and
prot-scriber's F1 is room for improvement: a hit had the right words but
prot-scriber did not pick them.

Usage:
  py f1_score.py <reference_titles.tsv> <prot-scriber_out.tsv> <hits.tsv> <out_dir>

Writes <out_dir>/per_query_f1.tsv and <out_dir>/summary.tsv and prints the summary.
"""

import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SPLIT_RE = re.compile(r"-|/|;|\\|,|:|\"|'|\.|\s+|\||\(|\)")


def load_blacklist(path=os.path.join(HERE, "f1_blacklist_token.txt")):
    with open(path, encoding="utf-8") as fh:
        return [re.compile(line.rstrip("\n")) for line in fh if line.strip()]


BLACKLIST = load_blacklist()


def word_set(title):
    """Same as R wordSet(): split, drop blacklisted words, lower-case, unique."""
    if not title:
        return set()
    words = set()
    for w in SPLIT_RE.split(title):
        rest = w
        for rx in BLACKLIST:
            rest = rx.sub("", rest)
        if rest.strip() != "":
            words.add(w.lower())
    return words


def f1(pred, ref):
    """Same as R fScoreCalculator() with beta = 1. Returns (F1, precision, recall)."""
    tp = len(pred & ref)
    precision = tp / len(pred) if pred else 0.0
    recall = tp / len(ref) if ref else 0.0
    score = 0.0 if precision + recall == 0 else 2 * precision * recall / (precision + recall)
    return score, precision, recall


def hit_title(stitle):
    """'sp|P1|X_Y Some name OS=...' -> 'Some name'."""
    parts = stitle.split(" ", 1)
    title = parts[1] if len(parts) == 2 else parts[0]
    return title.split(" OS=", 1)[0]


def read_tsv(path, header=True):
    with open(path, encoding="utf-8") as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    return lines[1:] if header else lines


def main(ref_path, ps_path, hits_path, out_dir):
    refs = {row[0]: row[2] for row in read_tsv(ref_path)}

    hrds = {}
    for row in read_tsv(ps_path):
        # prot-scriber output: Query-Identifier <TAB> Human-Readable-Description
        if len(row) >= 2 and row[1].strip() and row[1].strip().lower() != "unknown protein":
            hrds[row[0]] = row[1]

    hits = {}
    for q, _s, stitle in read_tsv(hits_path, header=False):
        hits.setdefault(q, []).append(hit_title(stitle))

    os.makedirs(out_dir, exist_ok=True)
    rows = []
    for q, ref_title in refs.items():
        ref = word_set(ref_title)
        hrd = hrds.get(q, "")
        score, p, r = f1(word_set(hrd), ref)
        best = max((f1(word_set(t), ref)[0] for t in hits.get(q, [])), default=0.0)
        rows.append((q, ref_title, hrd, len(hits.get(q, [])), score, p, r, best))

    with open(os.path.join(out_dir, "per_query_f1.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("query_id\treference_title\tprot_scriber_hrd\tn_hits\tF1\tprecision\trecall\tbest_hit_title_F1\n")
        for q, t, h, n, s, p, r, b in rows:
            fh.write(f"{q}\t{t}\t{h}\t{n}\t{s:.4f}\t{p:.4f}\t{r:.4f}\t{b:.4f}\n")

    n = len(rows)
    summary = [
        ("queries", n),
        ("queries_with_hits", sum(1 for r in rows if r[3] > 0)),
        ("queries_with_hrd", sum(1 for r in rows if r[2])),
        ("mean_F1", statistics.mean(r[4] for r in rows)),
        ("mean_F1_queries_with_hits", statistics.mean(r[4] for r in rows if r[3] > 0)),
        ("mean_F1_queries_with_hrd", statistics.mean(r[4] for r in rows if r[2])),
        ("median_F1", statistics.median(r[4] for r in rows)),
        ("mean_precision", statistics.mean(r[5] for r in rows)),
        ("mean_recall", statistics.mean(r[6] for r in rows)),
        ("queries_F1_eq_1", sum(1 for r in rows if r[4] >= 0.9999)),
        ("queries_F1_eq_0", sum(1 for r in rows if r[4] == 0)),
        ("mean_best_hit_title_F1", statistics.mean(r[7] for r in rows)),
    ]
    with open(os.path.join(out_dir, "summary.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("metric\tvalue\n")
        for k, v in summary:
            fh.write(f"{k}\t{v:.4f}\n" if isinstance(v, float) else f"{k}\t{v}\n")
    for k, v in summary:
        print(f"{k:24s} {v:.3f}" if isinstance(v, float) else f"{k:24s} {v}")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])

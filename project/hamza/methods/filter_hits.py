"""Turn a DIAMOND result table into prot-scriber input.

Input : DIAMOND -f 6 qseqid sseqid pident stitle   (TAB separated, no header)
Output: qseqid <TAB> sseqid <TAB> stitle            (what prot-scriber reads)

Always removes a query's hit on itself (qseqid == sseqid): the query IS in
Swiss-Prot, so its own title would give the answer away.

With --max-identity X, also removes every hit with percent identity > X
(e.g. 90). Week 1 ran without this option; it is the professor's step 2 of
the evaluation sketch and is kept here so later weeks can switch it on.

Usage:
  py filter_hits.py <diamond.tsv> <out.tsv> [--max-identity 90]
"""

import sys


def main(argv):
    if len(argv) not in (3, 5):
        sys.exit(__doc__)
    src, dst = argv[1], argv[2]
    max_id = None
    if len(argv) == 5:
        if argv[3] != "--max-identity":
            sys.exit(__doc__)
        max_id = float(argv[4])

    kept = self_hits = too_similar = 0
    with open(src, encoding="utf-8") as fin, \
            open(dst, "w", encoding="utf-8", newline="\n") as fout:
        for line in fin:
            qseqid, sseqid, pident, stitle = line.rstrip("\n").split("\t", 3)
            if qseqid == sseqid:
                self_hits += 1
                continue
            if max_id is not None and float(pident) > max_id:
                too_similar += 1
                continue
            fout.write(f"{qseqid}\t{sseqid}\t{stitle}\n")
            kept += 1
    print(f"kept {kept} hits; removed {self_hits} self hits"
          + (f" and {too_similar} hits with identity > {max_id}%" if max_id is not None else ""))


if __name__ == "__main__":
    main(sys.argv)

"""Draw a reproducible random sample of Swiss-Prot proteins to use as queries.

Writes
  - a FASTA file with the sampled sequences (the DIAMOND queries), and
  - a TSV answer key: query id <TAB> accession <TAB> reference title.

The reference title is the expert-curated Swiss-Prot name: the part of the
FASTA header between the identifier and " OS=".

Usage:
  py sample_queries.py <uniprot_sprot.fasta> <n> <seed> <out.fasta> <out_key.tsv>
"""

import random
import re
import sys

TITLE_RE = re.compile(r"^>(\S+)\s+(.*?)\s+OS=")


def read_fasta(path):
    """Yield (header_line, sequence) for each record."""
    header, seq = None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq)
                header, seq = line, []
            else:
                seq.append(line)
    if header is not None:
        yield header, "".join(seq)


def main(fasta, n, seed, out_fasta, out_key):
    records = list(read_fasta(fasta))
    rng = random.Random(seed)
    sample = rng.sample(records, n)
    with open(out_fasta, "w", encoding="utf-8", newline="\n") as fa, \
            open(out_key, "w", encoding="utf-8", newline="\n") as key:
        key.write("query_id\taccession\treference_title\n")
        for header, seq in sample:
            m = TITLE_RE.match(header)
            if not m:
                sys.exit(f"Cannot parse header: {header}")
            qid, title = m.group(1), m.group(2)
            accession = qid.split("|")[1]
            fa.write(f">{qid}\n")
            for i in range(0, len(seq), 60):
                fa.write(seq[i:i + 60] + "\n")
            key.write(f"{qid}\t{accession}\t{title}\n")
    print(f"Sampled {n} of {len(records)} Swiss-Prot records with seed {seed}")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])

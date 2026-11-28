# Ahmed's weekly work

Personal area for the prot-scriber project (TH Bingen), separate from the shared `src/`,
`assets/` and `tests/` the weekly code changes land in. Each week below links to its report and
to the commits that made the actual change.

## Week 1 (18.11.2026)

- [reports/Week01_Report.pdf](reports/Week01_Report.pdf)
- Understood the algorithm and the F1 scorer; baseline run: 1,000 Swiss-Prot proteins via
  DIAMOND self-search, average F1 = 0.863 (precision 0.877 / recall 0.858), best possible F1
  with these hits = 0.944. Found a bug: the filter rule `IPR.*` also matches names such as
  `VIPR_CARAU` (111 Swiss-Prot titles affected).
- No code changes committed this week.

## Week 3 (28.11.2026)

- [reports/Week03_Report.pdf](reports/Week03_Report.pdf)
- [notes/week03/demonstrations.txt](notes/week03/demonstrations.txt) — raw before/after command
  output for all five items.
- [notes/week03/test_results.txt](notes/week03/test_results.txt) — full test suite tail
  (141/143 passing; the 2 failures are pre-existing and unrelated).
- Implemented all five of this week's proposed algorithm changes, one commit per item/pair:
  - `2bb58fa` — item 3+4: n-grams (zinc finger, ABC) and synonyms (Greek letters, sulphate/
    sulphur) via capture-replace pairs.
  - `526cc62` — item 5: per-query typo merging (words one edit apart).
  - `620c728` — item 2: trim a dangling functional word from a chosen phrase.
  - `6f151f1` — item 1: minimum-support centering, a new opt-in `-q -1` mode (measured honestly
    as worse than the default mean on the shipped fixture — see the report for why).
- The evaluation sketch (Swiss-Prot self-search, identity > 0.9 filter, F1 vs. the query's own
  title) has not been run yet.

## Conventions

- A week's **diff** lives in its commits (`git log`/`git show <hash>`), not duplicated as a
  file here — this folder holds reports and supporting notes, not code.
- `reports/` — the weekly PDF report, one per week.
- `notes/week<NN>/` — raw command output, benchmark numbers, or anything else worth keeping
  alongside a week's report but not polished enough to be the report itself.

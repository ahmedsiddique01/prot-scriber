# LABBOOK

One entry per experiment. Each says exactly which code and data produced which result, so
any number here can be reproduced. Change one thing per entry.

---

## 2026-11-28 · Week 1 baseline: prot-scriber 0.3.0, unchanged

**Goal.** Measure how good prot-scriber's descriptions are before changing anything. Every later
change is compared against this.

### Setup

| Item | Value |
|---|---|
| prot-scriber code | this repo (`ahmedsiddique01/prot-scriber`), tag `hamza/baseline` = commit `9cc3ca1`, version 0.3.0, built with `cargo build --release` (cargo 1.99.1) |
| prot-scriber settings | defaults: UniProt filter list, centre `-q 50` (mean), 8 threads. Full settings: `results/week01/prot_scriber_hrds.tsv.plan.toml` |
| Reference database | UniProtKB/Swiss-Prot release 2026_04 (04-Nov-2026), 576,073 proteins (`material/reldate.txt`) |
| Search tool | DIAMOND 2.2.8, `blastp`, default sensitivity, default max 25 hits per query |
| Queries | 1,000 Swiss-Prot proteins, `random.sample` in Python with seed 42 (`methods/sample_queries.py`) |
| Hit filter | Each query's hit on itself removed. **No** identity filter. |
| Scoring | `methods/f1_score.py`: word-set F1, a re-implementation of `wordSet()` and `fScoreCalculator()` from the R evaluation (usadellab/prot-scriber, branch `evaluation_R`) with its token blacklist |

Command: `bash project/hamza/methods/run_week01.sh`

### Results (`results/week01/summary.tsv`)

| Metric | Value |
|---|---|
| Queries | 1,000 |
| Queries with at least one hit besides themselves | 952 |
| Queries prot-scriber named (not "unknown protein") | 932 |
| **Mean F1 over the 932 named** | **0.863** |
| Mean F1 over the 952 with hits | 0.845 |
| Mean F1 over all 1,000 (no name = 0) | 0.804 |
| Median F1 | 1.000 |
| Mean precision / recall (all 1,000) | 0.822 / 0.794 |
| F1 = 1 (every word right) | 663 (66 %) |
| F1 = 0 | 135 |
| Best single hit title, mean F1 (all 1,000 / the 952 with hits) | 0.912 / 0.958 |

Per protein: `results/week01/per_query_f1.tsv`, with the reference title, prot-scriber's name,
the number of hits, F1, precision, recall and the best F1 any single hit title reaches.

### Observations

1. **Which average you take matters.** The mean over the named proteins, 0.863, is the same as the
   Week 1 report's figure. Counting every query, with no name as 0, gives 0.804. From now on
   both are reported, and improvements are compared like for like.
2. **Where the F1 = 0 cases come from (135):**
   - 48 queries have no hit except themselves (5 have no DIAMOND hit at all; 43 hit only
     themselves). prot-scriber cannot help these, because they have nothing to learn from.
   - 20 queries have hits but get "unknown protein": no hit title has a word that scores above zero.
   - 67 are named, but with no word in common with the reference. Examples: *Patellin-3* named
     "sec protein", *Morphine 6-dehydrogenase* named "aldo keto reductase". Often the name is a
     reasonable family name, but the reference uses a protein-specific name.
3. **Room for improvement.** If prot-scriber always picked the best single hit title, mean F1 would
   be 0.912 instead of 0.804. Both numbers are probably too optimistic: no identity filter is
   applied yet, so close orthologs that carry almost the same name are among the hits.
4. **Differences from the Week 1 report.** The report graded 997 proteins and had 749 (75 %) fully
   right and a 0.944 ceiling. This run graded 932, had 663 fully right and a 0.912 ceiling. The
   sample is different (the seed of the earlier run is not recorded) and the DIAMOND settings of
   the earlier run are not recorded either. This entry is the baseline from now on, because all
   of its inputs are pinned.
5. **IPR filter bug confirmed.** UniProt filter rule `IPR.*` (`assets/filter_stitle_regexs_UniProt.txt`,
   line 32) is not anchored. It cuts `sp|P1|VIPR_CARAU VIP receptor` down to `sp|P1|V`, and the
   next rule then deletes the rest, so the hit is thrown away. This affects 108 Swiss-Prot
   2026_04 titles (checked with `prot-scriber explain --stitle`). None of them is among this run's
   hits, so fixing it will not change this baseline.
6. **Centering today.** prot-scriber centres each word's score at the mean over the query's
   distinct words (`-q 50`; `-q 0.5` would be the median). This is the starting point for the
   first improvement, centering.

### Next

- Re-run this baseline with hits above 90 % identity removed (`filter_hits.py --max-identity 90`),
  as the evaluation sketch asks, and use that as the reference for changes. Done in the next entry.
- First change: centering. Then functional words, n-grams, synonyms and typos, one per entry.

---

## 2026-11-28 · Week 1 baseline with the 90 % identity filter (**reference for all changes**)

**Goal.** Step 2 of the evaluation sketch: remove hits above 90 % identity as well. A near-identical
hit is usually the same protein in another species with the same name, so it gives the answer away.

### Setup

Everything is the same as in the previous entry: the code, Swiss-Prot 2026_04, DIAMOND 2.2.8, the
same 1,000 queries (seed 42) and the same DIAMOND output. The **only change** is the hit filter:
each query's hit on itself is removed, **and** every hit with `pident > 90` is removed
(`filter_hits.py --max-identity 90`). That takes out 4,178 of 20,352 hits; 15,179 remain.

Command: `bash project/hamza/methods/run_week01.sh` (step 9). Results: `results/week01_id90/`.

### Results

| Metric | Self hit removed | + identity > 90 % removed |
|---|---|---|
| Queries with hits left | 952 | 864 |
| Queries named | 932 | 845 |
| Mean F1, all 1,000 (no name = 0) | 0.804 | **0.715** |
| Mean F1, queries with hits | 0.845 | 0.827 |
| Mean F1, named queries | 0.863 | 0.846 |
| Mean precision / recall (all 1,000) | 0.822 / 0.794 | 0.733 / 0.704 |
| F1 = 1 | 663 | 576 |
| F1 = 0 | 135 | 225 |
| Best single hit title, mean F1 (all / with hits) | 0.912 / 0.958 | 0.812 / 0.940 |

### Observations

1. **Most of the drop comes from queries that are left with no hits at all.** 88 queries had only
   near-identical hits. Before the filter they were easy cases (mean F1 0.888). Now they have
   nothing, so they score 0. prot-scriber cannot be blamed for those.
2. **On the 864 queries that still have hits, F1 drops only a little**: 0.840 to 0.827 (paired, same
   queries). For 38 of them the name changed: 26 got worse, 7 got better and 5 stayed the same. Examples:
   - *Polycomb protein EED*: "polycomb protein eed" became "polycomb group protein fie" (1.00 to 0.40).
     The close ortholog with the same name is gone.
   - *Choline/ethanolamine kinase*: "choline ethanolamine kinase" became "choline kinase" (1.00 to 0.80).
3. **F1 = 0 cases (225):** 136 queries with no hits, 19 with hits but "unknown protein", and 70
   named with no correct word. The 70 named-but-wrong cases are what the algorithm changes can work on.
4. **Room for improvement is larger now.** For queries with hits, the best single hit title reaches
   0.940 while prot-scriber reaches 0.827, a gap of 0.113 (before the filter it was 0.958 vs 0.845).
5. **Which number to compare against.** The headline is mean F1 over all 1,000 = **0.715**. To judge an
   algorithm change, also look at the mean over queries with hits (0.827): the queries without hits
   are fixed by the data and no change to prot-scriber can affect them.

### Next

- First change: centering. Compare against this entry (0.715 / 0.827). Done in the next entry.

---

## 2026-11-28 · Experiment 1: centering

**Goal.** The professor's improvement 1: replace "subtract the mean" with a more stable centre that
gives rare, protein-specific words a negative score.

**What prot-scriber does today.** Each word gets `iic = -ln(1 - p)`, where `p` is its share of all
counted words in the query's hit titles. Its score is `iic - centre`, and the centre is the *mean*
`iic` over the query's distinct words. The mean moves whenever one word is added or removed, or
when one word is very common: one dominant word pulls the mean up and pushes other good words
below zero.

### The change (code)

New option `--center-at-hit-share S`. The default is unchanged.

- The centre is the `iic` a word would have if it appeared once in the share `S` of the hits:
  `centre = -ln(1 - S * hits / words)`, where *hits* is the number of hit titles with at least one
  counted word.
- The meaning is fixed: a word in fewer than `S` of the hits is "rare" and scores below 0.
- The centre depends only on the number of hits and words, not on what the other words are.
- A query with a single hit still keeps its whole title, because `S * 1 < 1`.
- **Fallback:** if no word reaches the line (the hits are so varied that no word is in `S` of
  them), the query falls back to the mean. Without this, every word scored below zero and only
  filler phrases were left. The first run had this flaw; see observation 4.

Files changed:
- `src/hrd/corpus.rs`: counts the hits; adds `centre_at_hit_share`, the fallback and 6 unit tests.
- `src/hrd.rs`, `src/annotation_process.rs`, `src/cli.rs`: the option, rejected outside (0, 1) and together with `-q`.
- `src/plan.rs`: the run plan records the option, so a replay uses it.
- `src/main.rs`: `--dry-run` reports it.
- `src/doc/algorithm.txt`: documents it.

Code: tag **`hamza/exp01-centering`** (commit `ef77cd8`) on branch `hamza/experiments`, on top
of `hamza/baseline` (`9cc3ca1`). Full diff: `git diff hamza/baseline hamza/exp01-centering -- src`.

**Checks.**
- `cargo test`: 106 pass, including the 6 new ones. The 2 that fail (`test_annotate_biological_sequences`,
  `test_annotate_gene_families`) fail on the unchanged code too, in a clean checkout of `9cc3ca1`,
  so they aren't caused by this change.
- Without the option, the output on the baseline input is byte-identical to `results/week01_id90`.

### Setup

The same input as the reference entry: seed-42 queries with hits above 90 % identity removed.
Validation is on a second, independent sample (seed 7, same filters) so the chosen `S` isn't
tuned to one sample. Command: `bash project/hamza/methods/run_exp01_centering.sh`.
Results: `results/exp01_centering/`.

### Results (seed 42; reference: mean centre, 0.715 / 0.827)

| Centre | Mean F1, all 1,000 | Mean F1, with hits | Precision | Recall | F1 = 1 |
|---|---|---|---|---|---|
| **mean (default, reference)** | **0.715** | **0.827** | 0.733 | 0.704 | 576 |
| median (`-q 0.5`) | 0.679 | 0.786 | 0.697 | 0.672 | 537 |
| 75th percentile (`-q 0.75`) | 0.648 | 0.750 | 0.683 | 0.632 | 515 |
| hit share 0.1 | 0.709 | 0.821 | 0.710 | 0.714 | 570 |
| hit share 0.2 | 0.712 | 0.824 | 0.717 | 0.712 | 584 |
| hit share 0.3 | 0.714 | 0.826 | 0.723 | 0.711 | 586 |
| **hit share 0.4** | **0.717** | **0.829** | 0.729 | 0.711 | 587 |
| hit share 0.5 | 0.714 | 0.826 | 0.734 | 0.704 | 578 |

**Validation (seed 7):** mean centre 0.736 / 0.841 (596 with F1 = 1); hit share 0.4 0.738 / 0.842 (602).

### Observations

1. **The hit-share centre is about as good as the mean: +0.002.** The best value, `S = 0.4`, gives
   +0.002 on seed 42 and +0.002 / +0.001 on seed 7. The direction is the same on both samples, but
   the change is small. The share value hardly matters either: 0.1 to 0.5 span 0.821 to 0.829.
2. **Simply moving the existing quantile makes it worse.** The median lets too many rare words in
   (precision drops to 0.697). The 75th percentile drops too many (recall 0.632).
3. **Names do change, but the gains and losses roughly balance out.** At `S = 0.4`:
   - Seed 42: 84 of 1,000 names change (37 better, 35 worse, 12 with the same F1).
   - Seed 7: 80 names change (34 better, 36 worse, 10 the same).

   Examples:
   - Better: *Tetraspanin-7*: "cd81 antigen" became "tetraspanin" (0 to 1).
     *Lissencephaly-1 homolog*: "platelet activating factor acetylhydrolase ib subunit" became "lissencephaly" (0 to 1).
     *Molybdate/tungstate transport system permease protein WtpB*: became "... wtpb" (0.6 to 1).
   - Worse: *Glyco-Gag protein*: "glyco gag protein" became "gag polyprotein" (1 to 0.5).
     *Polyadenylate-binding protein RBP47B*: "polyadenylate binding protein" became "oligouridylate binding protein" (0.8 to 0.4).
4. **A flaw found and fixed during the experiment.** In the first run, *Cell adhesion molecule
   DSCAML1* was named "containing protein" (F1 0.75 to 0). `prot-scriber --explain` showed why:
   - Its 23 hits are very varied (DSCAM, hemicentin, titin, phosphatases, ...), and the most common
     words are in only 5 of them (22 %).
   - With `S = 0.4` every word scored below zero, so only a filler phrase was left: non-informative
     "protein" plus the word before it, "containing".
   - The fallback to the mean (see *The change*) fixes this. That moved seed 42 from 0.715 / 0.828
     to 0.717 / 0.829.
5. **The F1 evaluation pulls against this goal.** Several gains come from keeping specific words
   (*wtpb*, *10a*, *kainate*) because the reference title has them. A centre that does what the
   professor asks, pushing specific words out, will lose points on such proteins. F1 alone can't
   show that it worked as intended.

### Decision

Keep `--center-at-hit-share` as an option and **leave the default at the mean for now**. The gain
(+0.002 on both samples) is too small to change the default on its own. The reference stays at
**0.715 / 0.827**. Next to it, `--center-at-hit-share 0.4` (0.717 / 0.829) is carried along and
retested after each later change, to see whether it adds up.

### Next

- Experiment 2: functional words (*of, and, -ing*): keep them only when the words they belong to
  stay. Evaluate with the default centre and with `--center-at-hit-share 0.4`.

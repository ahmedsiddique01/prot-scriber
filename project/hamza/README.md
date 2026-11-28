# prot-scriber evaluation (Hamza)

My work on improving prot-scriber's descriptions. Each change gets measured with the
same F1 evaluation and recorded in the [LABBOOK](docs/LABBOOK.md).

## Layout

| Folder | What is in it |
|---|---|
| `material/` | Inputs: Swiss-Prot FASTA and DIAMOND database, DIAMOND binary, search results. Mostly git-ignored because it is large and `methods/run_week01.sh` rebuilds it. |
| `methods/` | Scripts: query sampling, hit filtering, the F1 scorer, and the pipeline that runs it all. |
| `results/` | One folder per experiment with prot-scriber's output and the F1 tables. |
| `docs/` | [LABBOOK.md](docs/LABBOOK.md) (what was run, with what versions, and what came out) and [notes on the algorithm and F1](docs/week01_algorithm_and_f1.md). |

## Reproduce Week 1

From Git Bash (Windows) or bash (Linux/macOS), needs Python 3 (no extra packages), Rust and curl:

```sh
bash project/hamza/methods/run_week01.sh
```

It downloads Swiss-Prot and DIAMOND 2.2.8 into `material/`, builds prot-scriber from this
checkout, samples 1,000 proteins with seed 42, searches them against Swiss-Prot, removes each
protein's hit on itself, names them with prot-scriber, and grades the names with F1 into
`results/week01/`. It then repeats the naming and grading with hits above 90 % identity also
removed, into `results/week01_id90/`.

Check the F1 scorer on its own with `py methods/test_f1_score.py`.

## Week 1 baseline

Same 1,000 queries, two hit filters. The right-hand column, which follows the evaluation sketch,
is the reference every change is compared against.

| Metric | Self hit removed (`results/week01`) | + identity > 90 % removed (`results/week01_id90`) |
|---|---|---|
| Mean F1, all 1,000 (no name = 0) | 0.804 | **0.715** |
| Mean F1, queries with hits | 0.845 (952) | **0.827** (864) |
| Mean F1, named queries | 0.863 (932) | 0.846 (845) |
| Mean precision / recall | 0.822 / 0.794 | 0.733 / 0.704 |
| Names with every word right | 663 | 576 |
| Best single hit title, mean F1 (with hits) | 0.958 | 0.940 |

Details and caveats are in the [LABBOOK](docs/LABBOOK.md).

## Experiments

Each one is compared against the identity-filtered baseline (0.715 all / 0.827 with hits) and
checked on a second sample (seed 7).

| # | Change | Code | Mean F1 all / with hits (seed 42) | Seed 7 | Decision |
|---|---|---|---|---|---|
| 1 | Centering: new `--center-at-hit-share S`, so a word in fewer than S of the hits scores below 0 (falls back to the mean if no word reaches S) | tag `hamza/exp01-centering` (commit `ef77cd8`) | 0.717 / 0.829 at S = 0.4 (mean: 0.715 / 0.827) | 0.738 / 0.842 (mean: 0.736 / 0.841) | Kept as an option; default stays the mean |

Reproduce: `bash project/hamza/methods/run_exp01_centering.sh` (after `run_week01.sh`).

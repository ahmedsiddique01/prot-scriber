# Week 1 notes: how prot-scriber works and how we grade it

## What prot-scriber does

A newly sequenced protein is just a string of amino-acid letters with an ID. To give it a name,
you search it against proteins that already have names (with BLAST or DIAMOND) and look at what
the similar ones are called. prot-scriber automates the last part: it reads the titles of the hits
and builds one short, human-readable description (HRD) from the words the hits agree on.

Example: hits named *FERONIA*, *HERK* and *ANXUR* receptor kinases give "receptor protein kinase".

## The five steps (`prot-scriber doc algorithm`)

1. **Read** the search tables: one row per hit, with query, subject and title. E-values and bit
   scores are ignored, so every hit counts the same.
2. **Clean** each title:
   - The blacklist throws whole hits away (e.g. "uncharacterized protein").
   - The filter regexes delete parts of a title: `OS=`/`GN=` fields, IDs, guesses like "probable".
   - The capture-replace pairs rewrite what is left, after it is lower-cased.
   - Lists live in `assets/` and can be printed with `prot-scriber defaults`.
3. **Gather** all hits of a query, across all tables.
4. **Choose** a phrase:
   - Every word is counted over all the query's cleaned titles, leaving out non-informative words
     like *protein*.
   - A word that makes up the share `p` of all counted words gets the value `-ln(1 - p)`, so the
     more common the word, the higher its value.
   - **Centering:** the score is that value minus the centre, which is by default the *mean* value
     over the query's distinct words (`-q 50`). Words that are more common than typical score
     above 0, rarer ones below 0.
   - Each hit proposes the words of its title that score highest together, in order. The phrase
     with the highest total wins.
5. **Polish** the winning phrase with the polish pairs, e.g. tidy hyphens and spacing.

**Weak points**, which are what the planned improvements target:
- Every hit counts the same.
- Synonyms (`sulphur`/`sulfur`, `alpha`/`α`) and typos split the vote.
- Phrases like *zinc finger* are scored word by word.
- Function words (*of*, *and*) can be left dangling.
- The mean as a centre is not stable.
- All the rules are written by hand. One example is the unanchored `IPR.*` filter rule, which wipes
  out titles such as `VIPR_CARAU` (108 Swiss-Prot titles).

## The F1 score

We compare prot-scriber's name with the correct (expert-curated Swiss-Prot) name **as sets of words**.

**Turning a title into a word set** (same as `wordSet()` in the original R evaluation):
1. Split at `- / ; \ , : " ' . ( ) |` and whitespace.
2. Drop words that carry no meaning: *protein, putative, family, domain, of, and, or*, bare
   numbers, and so on (`methods/f1_blacklist_token.txt`).
3. Lower-case the rest and remove duplicates.

**Counting:**
- True positive (TP): a word in both names.
- False positive (FP): a word only prot-scriber wrote.
- False negative (FN): a correct word prot-scriber missed.
- True negative: not used. Words that are in neither name are endless, so they can't be counted.

| Measure | Question it answers | Formula |
|---|---|---|
| Precision | Of the words prot-scriber wrote, how many are right? | TP / (TP + FP) |
| Recall | Of the correct words, how many did it find? | TP / (TP + FN) |
| F1 | Both at once: high only if the name is right **and** complete | 2·P·R / (P + R) |

F1 is the *harmonic* mean, so it is pulled towards the weaker of the two. A name that is short
and correct (high P, low R), or long and full of noise (low P, high R), both score low.

**Example.** Correct: *Receptor-like protein kinase FERONIA*, which gives {receptor, kinase, feronia}.
prot-scriber: *receptor protein kinase*, which gives {receptor, kinase}.
TP = 2, FP = 0, FN = 1, so P = 2/2 = 1.00, R = 2/3 = 0.67 and **F1 = 0.80**.

Note that *feronia* is a protein-specific word. Dropping such words is what prot-scriber is meant to
do, but F1 against the original title counts it as a miss. Keep this in mind when judging the
centering change.

## How the evaluation runs (`methods/run_week01.sh`)

1. Take 1,000 random Swiss-Prot proteins with a fixed seed (42). Their curated titles are the answer key.
2. Search them against all of Swiss-Prot with DIAMOND.
3. Remove each protein's hit on itself, otherwise the answer is in the hits. The evaluation sketch
   also asks to remove hits above 90 % identity; `filter_hits.py --max-identity 90` does that and
   will be used from now on.
4. Run prot-scriber on the remaining hits.
5. Score every protein with F1, average, and compare against the previous run.

## Planned improvements, one at a time

1. **Centering**: a more stable centre than the mean, so rare, protein-specific words score below 0.
2. **Functional words** (*and, of, -ing*): keep them only when the words around them stay.
3. **N-grams**: treat *zinc finger* as one word.
4. **Synonyms**: normalise with capture-replace pairs (`ph`→`f`, `alpha`→`α`, `ABC`→`ATP-binding cassette`), e.g. from GO terms.
5. **Typos**: within a query's hits, treat words one letter apart as the same word.

Each one: change the code, evaluate, write a LABBOOK entry, then move to the next.

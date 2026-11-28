//! The word statistics a human readable description is chosen by.
//!
//! A corpus is a bag of words with their counts. From it comes each word's inverse information
//! content, the constant those are centered at, and so the score that decides whether a word is
//! worth having in a description at all.
//!
//! It is one type because there is more than one thing a corpus can be counted over -- today the
//! hits of the one protein being annotated, and nothing else -- and the statistics must not differ
//! between them.

use crate::default::{CENTER_AT_MEAN, CENTER_AT_MINIMUM_SUPPORT};
use crate::hrd::description::matches_any_regex;
use crate::hrd::stats::{mean, quantile};
use regex::Regex;
use std::collections::HashMap;

/// Words and how often each was seen, together with the total number of words seen.
///
/// Counts, not frequencies: counts of two corpora add, probabilities do not, and a count stays
/// true when a corpus is pruned or extended while a probability silently stops being one.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Corpus {
    counts: HashMap<String, u64>,
    tokens: u64,
    /// How many descriptions contributed at least one counted word: the number of hits that had
    /// something to say. `centre_at_hit_share` draws its line relative to it.
    descriptions: u64,
}

impl Corpus {
    /// Count one occurrence of `word`.
    ///
    /// Nothing here decides what is worth counting; the caller does, because what counts as a word
    /// and whether it is informative are properties of the text the corpus is made from, not of
    /// the statistics.
    pub fn observe(&mut self, word: &str) {
        match self.counts.get_mut(word) {
            Some(count) => *count += 1,
            None => {
                self.counts.insert(word.to_string(), 1);
            }
        }
        self.tokens += 1;
    }

    /// Count every informative word of one description.
    ///
    /// A word already counted has passed the non-informative expressions in a past call, so it is
    /// not tested against them again -- which matters, because that test is a scan over a list of
    /// regular expressions and this is called once per word of every description there is.
    ///
    /// # Arguments
    ///
    /// * `words` - The description, split into words.
    /// * `non_informative` - The expressions that recognise a word carrying no meaning of its own.
    ///   Such a word is not counted at all: it is worth a fixed minimum wherever it stands, so it
    ///   has no frequency to speak of.
    pub fn observe_description(&mut self, words: &[String], non_informative: &[Regex]) {
        let mut counted_any = false;
        for word in words {
            if self.knows(word) || !matches_any_regex(word, non_informative) {
                self.observe(word);
                counted_any = true;
            }
        }
        if counted_any {
            self.descriptions += 1;
        }
    }

    /// Whether `word` has been seen.
    pub fn knows(&self, word: &str) -> bool {
        self.counts.contains_key(word)
    }

    /// How often `word` was seen; zero if it never was.
    pub fn count(&self, word: &str) -> u64 {
        self.counts.get(word).copied().unwrap_or(0)
    }

    /// Whether nothing has been seen.
    pub fn is_empty(&self) -> bool {
        self.counts.is_empty()
    }

    /// The inverse information content of `word`, `-ln(1 - p)` for `p` the share of the corpus's
    /// words that this word is. `None` for a word the corpus never saw.
    ///
    /// Note that this grows with `p`: a word that is common here is worth more, which is what
    /// finding the description these hits agree on requires. It is not a measure of how
    /// informative the word is in general, which grows the other way.
    ///
    /// A corpus of a single distinct word has no distribution to speak of -- that word is all of
    /// it -- and `-ln(1 - 1)` is infinite, so it is worth a flat one.
    pub fn iic(&self, word: &str) -> Option<f64> {
        if !self.knows(word) {
            return None;
        }
        Some(if self.counts.len() > 1 {
            let p = self.count(word) as f64 / self.tokens as f64;
            -f64::log(1. - p, std::f64::consts::E)
        } else {
            1.0
        })
    }

    /// The constant the scores are centered at: the `tau`-th quantile of the inverse information
    /// contents, taken over the distinct words rather than over their occurrences; their mean if
    /// `tau` is `CENTER_AT_MEAN`; or `minimum_support_centre` if `tau` is
    /// `CENTER_AT_MINIMUM_SUPPORT`.
    ///
    /// This constant is the whole of the selection -- a word is worth having exactly when its
    /// inverse information content is above it -- so where it is put is where the line between a
    /// word worth saying and a word not worth saying is drawn.
    ///
    /// Zero when every word was seen equally often, because then every word is worth the same and
    /// centering would leave nothing at all above the line -- EXCEPT under
    /// `CENTER_AT_MINIMUM_SUPPORT`, which is checked first and returns before this rule can apply.
    /// A query whose every word happens to be tied at count one is the exact case that mode exists
    /// to exclude, not rescue: every one of them is still a single hit's own word, which is "rare,
    /// and thus likely protein-specific" whether or not it happens to tie with the query's other
    /// single-hit words. See `minimum_support_centre`, which decides this case entirely on its own.
    ///
    /// # Arguments
    ///
    /// * `tau` - The quantile, between zero and one; `CENTER_AT_MEAN` for the mean; or
    ///   `CENTER_AT_MINIMUM_SUPPORT` for a fixed, occurrence-based floor.
    pub fn centre(&self, tau: f64) -> f64 {
        if tau == CENTER_AT_MINIMUM_SUPPORT {
            return self.minimum_support_centre();
        }
        if self.counts.is_empty() || self.counts.values().min() == self.counts.values().max() {
            return 0.0;
        }
        if tau != CENTER_AT_MEAN && !(0.0..=1.0).contains(&tau) {
            panic!(
                "\n\nCannot compute quantile {:?} because it is not a valid value between zero and one (inclusive), the literal {} for the mean, or the literal {} for the minimum-support floor.\n\n",
                tau, CENTER_AT_MEAN, CENTER_AT_MINIMUM_SUPPORT
            );
        }
        let mut iics: Vec<f64> = self
            .counts
            .keys()
            .map(|word| self.iic(word).unwrap())
            .collect();
        // SORTED BEFORE EITHER BRANCH, so this depends on the SET of values and never on the order
        // `HashMap` hands them over -- which `RandomState` seeds afresh for every map, so it is a
        // different order in every process. `quantile` would sort anyway; `mean` is Welford's
        // method and would not, and floating point addition is not associative. The resulting
        // one-ULP shift in the centre flips the exact-equality tie-break downstream, because the
        // centre IS the zero crossing for word scores.
        //
        // One sort covers the whole path: each word's inverse information content is computed on
        // its own, and the token total it divides by is a sum of integer counts, exact in f64 in
        // any order.
        iics.sort_by(f64::total_cmp);
        if tau == CENTER_AT_MEAN {
            mean(&iics)
        } else {
            quantile(&mut iics, tau)
        }
    }

    /// The inverse information content a word would have if it were counted exactly TWICE among
    /// this corpus's word-tokens -- `CENTER_AT_MINIMUM_SUPPORT`'s alternative to the mean or a
    /// quantile.
    ///
    /// Unlike either of those, this does not depend on what the OTHER distinct words of this
    /// corpus happen to be worth, nor on how many hits or distinct words there are besides the one
    /// being scored: it is a fixed function of `self.tokens` alone, because a word counted `c`
    /// times always has share `c / self.tokens` whatever else was counted. A word counted once
    /// therefore always scores below this centre, one counted twice always scores exactly at it,
    /// and one counted three or more times always scores above it -- which is the "assign negative
    /// scores to rare words" this centring mode exists for: a word a SINGLE hit could have
    /// contributed on its own is rare by construction, not merely rare relative to whatever this
    /// query's other words happen to look like.
    ///
    /// Zero when there are not even two tokens to centre two occurrences against, the same
    /// "nothing to centre on" answer the all-tied-counts case in `centre` already gives.
    fn minimum_support_centre(&self) -> f64 {
        if self.tokens <= 2 {
            return 0.0;
        }
        let p = 2.0 / self.tokens as f64;
        -f64::log(1. - p, std::f64::consts::E)
    }

    /// What each word is worth: its inverse information content less the centre, so that a word
    /// commoner than the centre scores above zero and a rarer one below.
    ///
    /// # Arguments
    ///
    /// * `tau` - The quantile to centre at; see `centre`.
    pub fn scores(&self, tau: f64) -> HashMap<String, f64> {
        self.scores_around(self.centre(tau))
    }

    /// A centre that does not move with the other words: the inverse information content a word
    /// would have if it occurred once in `share` of the hits, i.e. `-ln(1 - share * n / tokens)`
    /// for `n` hits that contributed a counted word.
    ///
    /// The mean (or a quantile) of the words' own values shifts whenever one word is added, removed
    /// or very dominant, and so flips other words across the line. This centre depends only on how
    /// many hits there are and how many words they hold. Its meaning is fixed: a word seen in fewer
    /// than `share` of the hits is rare, i.e. specific to some of them, and scores below zero; a
    /// word seen in more of them scores above.
    ///
    /// A single hit is never centred away: `share * 1 < 1`, so every word it holds scores above
    /// zero and it is described by its whole cleaned title, as with the mean. Words seen equally
    /// often are not centred either, for the same reason as in `centre`.
    ///
    /// # Arguments
    ///
    /// * `share` - Between zero and one (both exclusive): the share of hits a word must be seen in
    ///   to score above zero.
    pub fn centre_at_hit_share(&self, share: f64) -> f64 {
        if !(share > 0.0 && share < 1.0) {
            panic!(
                "\n\nCannot centre at hit share {:?}: it must lie between zero and one (both exclusive).\n\n",
                share
            );
        }
        if self.counts.is_empty() || self.counts.values().min() == self.counts.values().max() {
            return 0.0;
        }
        // Every counted hit adds at least one token, so tokens >= descriptions and the fraction
        // below stays under `share`, well away from the pole of the logarithm at one:
        let p = share * self.descriptions as f64 / self.tokens as f64;
        -f64::ln(1. - p)
    }

    /// What each word is worth against the centre `centre_at_hit_share` puts at `share`.
    ///
    /// Unless no word at all reaches that line -- hits so diverse that none of their words is seen
    /// in `share` of them. Then every informative word would score below zero, and only a phrase
    /// of non-informative words ('containing protein') could still be proposed. Such a query falls
    /// back to the mean, as without this option.
    pub fn scores_at_hit_share(&self, share: f64) -> HashMap<String, f64> {
        let centre = self.centre_at_hit_share(share);
        let any_above = self.counts.keys().any(|word| self.iic(word).unwrap() > centre);
        if any_above {
            self.scores_around(centre)
        } else {
            self.scores(CENTER_AT_MEAN)
        }
    }

    fn scores_around(&self, centre: f64) -> HashMap<String, f64> {
        self.counts
            .keys()
            .map(|word| (word.clone(), self.iic(word).unwrap() - centre))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_abs_diff_eq;
    use pretty_assertions::assert_eq;

    /// A corpus of the given counts, built the way a file used to be read back into one.
    ///
    /// Was `Corpus::of_counts`, and went with the corpus verb: nothing in a run ever built a corpus
    /// from counts, only from descriptions. It stays here because the test below needs a FRESH
    /// `HashMap` each time -- a clone copies the `RandomState` and every copy then iterates alike,
    /// which is the trap that once shipped a test proving nothing -- and building these by
    /// `observe` would be five million calls per corpus.
    fn of_counts<I: IntoIterator<Item = (String, u64)>>(counts: I) -> Corpus {
        let mut corpus = Corpus::default();
        for (word, count) in counts {
            corpus.tokens += count;
            *corpus.counts.entry(word).or_insert(0) += count;
        }
        corpus
    }

    fn corpus_of(words: &[&str]) -> Corpus {
        let mut corpus = Corpus::default();
        for word in words {
            corpus.observe(word);
        }
        corpus
    }

    #[test]
    fn a_corpus_counts_words_and_their_occurrences() {
        let corpus = corpus_of(&["protein", "kinase", "protein"]);
        assert_eq!(2, corpus.count("protein"));
        assert_eq!(1, corpus.count("kinase"));
        assert_eq!(0, corpus.count("receptor"));
        assert!(corpus.knows("protein"));
        assert!(!corpus.knows("receptor"));
        assert_eq!(2, corpus.counts.len());
        assert_eq!(3, corpus.tokens);

        let nothing = Corpus::default();
        assert!(nothing.is_empty());
        assert_eq!(0, nothing.tokens);
    }

    #[test]
    fn what_a_word_is_worth_grows_with_how_common_it_is() {
        let corpus = corpus_of(&["protein", "protein", "protein", "kinase"]);
        // -ln(1 - 3/4) and -ln(1 - 1/4):
        assert_abs_diff_eq!(1.386294, corpus.iic("protein").unwrap(), epsilon = 1e-6);
        assert_abs_diff_eq!(0.287682, corpus.iic("kinase").unwrap(), epsilon = 1e-6);
        assert!(corpus.iic("protein").unwrap() > corpus.iic("kinase").unwrap());
        assert_eq!(None, corpus.iic("receptor"));
    }

    #[test]
    fn a_corpus_of_one_word_gives_it_a_flat_one() {
        // Because `-ln(1 - 1)` is infinite, and there is nothing to compare the word against:
        let corpus = corpus_of(&["protein", "protein"]);
        assert_eq!(Some(1.0), corpus.iic("protein"));
    }

    #[test]
    fn words_seen_equally_often_are_not_centered() {
        // Centering them would put every one of them at zero, and the description would be empty:
        let corpus = corpus_of(&["protein", "kinase", "receptor"]);
        assert_eq!(0.0, corpus.centre(0.5));
        assert_eq!(0.0, Corpus::default().centre(0.5));
        for score in corpus.scores(0.5).values() {
            assert!(*score > 0.0);
        }
    }

    #[test]
    fn a_word_commoner_than_the_centre_scores_above_zero_and_a_rarer_one_below() {
        let corpus = corpus_of(&[
            "kinase",
            "kinase",
            "kinase",
            "kinase",
            "receptor",
            "receptor",
            "receptor",
            "protein",
            "protein",
            "phytosulfokine",
        ]);
        let scores = corpus.scores(0.5);
        assert_abs_diff_eq!(0.289909, corpus.centre(0.5), epsilon = 1e-6);
        assert_abs_diff_eq!(0.220916, scores["kinase"], epsilon = 1e-6);
        assert_abs_diff_eq!(0.066766, scores["receptor"], epsilon = 1e-6);
        assert_abs_diff_eq!(-0.066766, scores["protein"], epsilon = 1e-6);
        assert_abs_diff_eq!(-0.184549, scores["phytosulfokine"], epsilon = 1e-6);
    }

    #[test]
    fn the_centre_can_be_the_mean_instead_of_a_quantile() {
        let corpus = corpus_of(&["kinase", "kinase", "receptor", "protein"]);
        let iics: Vec<f64> = ["kinase", "receptor", "protein"]
            .iter()
            .map(|word| corpus.iic(word).unwrap())
            .collect();
        assert_abs_diff_eq!(
            iics.iter().sum::<f64>() / 3.0,
            corpus.centre(CENTER_AT_MEAN),
            epsilon = 1e-12
        );
    }

    /// A corpus built the way annotation builds it: one `observe_description` per hit title.
    fn corpus_of_hits(hits: &[&[&str]]) -> Corpus {
        let mut corpus = Corpus::default();
        for hit in hits {
            let words: Vec<String> = hit.iter().map(|w| w.to_string()).collect();
            corpus.observe_description(&words, &[]);
        }
        corpus
    }

    #[test]
    fn only_descriptions_with_a_counted_word_are_hits_that_count() {
        let not_informative = [Regex::new("^protein$").unwrap()];
        let mut corpus = Corpus::default();
        corpus.observe_description(&["protein".to_string()], &not_informative);
        assert_eq!(0, corpus.descriptions);
        corpus.observe_description(&["kinase".to_string(), "protein".to_string()], &not_informative);
        assert_eq!(1, corpus.descriptions);
    }

    #[test]
    fn at_hit_share_a_word_in_few_hits_scores_below_zero() {
        // Four hits. 'kinase' is in all of them, 'receptor' in three, 'feronia' in one only:
        let corpus = corpus_of_hits(&[
            &["receptor", "kinase", "feronia"],
            &["receptor", "kinase"],
            &["receptor", "kinase"],
            &["kinase"],
        ]);
        // 8 tokens, 4 hits; at share 0.5 the line is a word seen twice: -ln(1 - 0.5 * 4 / 8)
        assert_abs_diff_eq!(-f64::ln(1.0 - 2.0 / 8.0), corpus.centre_at_hit_share(0.5), epsilon = 1e-12);
        let scores = corpus.scores_at_hit_share(0.5);
        assert!(scores["kinase"] > 0.0);
        assert!(scores["receptor"] > 0.0);
        assert!(scores["feronia"] < 0.0);
    }

    #[test]
    fn at_hit_share_the_centre_does_not_move_with_a_dominant_word() {
        // The same rare word, once next to a modest common word and once next to a dominant one.
        // The mean is dragged up by the dominant word; the hit share centre is not, beyond the
        // tokens it adds.
        let modest = corpus_of_hits(&[&["kinase", "rare"], &["kinase"], &["kinase"], &["kinase"]]);
        let dominant = corpus_of_hits(&[
            &["kinase", "kinase", "kinase", "rare"],
            &["kinase", "kinase", "kinase"],
            &["kinase", "kinase", "kinase"],
            &["kinase", "kinase", "kinase"],
        ]);
        for corpus in [&modest, &dominant] {
            assert!(corpus.scores_at_hit_share(0.5)["rare"] < 0.0);
            assert!(corpus.scores_at_hit_share(0.5)["kinase"] > 0.0);
        }
    }

    #[test]
    fn at_hit_share_a_single_hit_keeps_its_whole_title() {
        let corpus = corpus_of_hits(&[&["receptor", "receptor", "kinase"]]);
        for score in corpus.scores_at_hit_share(0.9).values() {
            assert!(*score > 0.0);
        }
    }

    #[test]
    fn at_hit_share_hits_too_diverse_for_the_line_fall_back_to_the_mean() {
        // Five hits, no word in more than two of them: at share 0.6 none would score above zero.
        let corpus = corpus_of_hits(&[
            &["cell", "adhesion", "dscam"],
            &["cell", "adhesion", "dscam"],
            &["hemicentin"],
            &["titin"],
            &["sidekick"],
        ]);
        assert!(corpus
            .counts
            .keys()
            .all(|w| corpus.iic(w).unwrap() <= corpus.centre_at_hit_share(0.6)));
        assert_eq!(corpus.scores(CENTER_AT_MEAN), corpus.scores_at_hit_share(0.6));
        assert!(corpus.scores_at_hit_share(0.6)["dscam"] > 0.0);
    }

    #[test]
    #[should_panic(expected = "Cannot centre at hit share")]
    fn a_hit_share_outside_zero_to_one_is_a_mistake_worth_stopping_for() {
        corpus_of(&["kinase", "kinase", "receptor"]).centre_at_hit_share(1.0);
    }

    /// A word counted exactly twice always sits at `CENTER_AT_MINIMUM_SUPPORT`'s centre, whatever
    /// else the corpus holds besides it -- unlike the mean or a quantile, which move when the
    /// corpus's other words do.
    #[test]
    fn minimum_support_centres_on_a_word_counted_exactly_twice() {
        // 10 tokens total, "receptor" counted twice: p = 2/10 = 0.2, iic = -ln(0.8).
        let corpus = corpus_of(&[
            "kinase", "kinase", "kinase", "kinase", "kinase", "kinase",
            "receptor", "receptor",
            "protein", "phytosulfokine",
        ]);
        let expected_centre = -f64::log(1.0 - 2.0 / 10.0, std::f64::consts::E);
        assert_abs_diff_eq!(expected_centre, corpus.centre(CENTER_AT_MINIMUM_SUPPORT), epsilon = 1e-12);
        let scores = corpus.scores(CENTER_AT_MINIMUM_SUPPORT);
        // Counted twice: exactly at the centre.
        assert_abs_diff_eq!(0.0, scores["receptor"], epsilon = 1e-12);
        // Counted once: below it, whatever its raw iic looks like relative to the OTHER words --
        // this is the point of the mode, so both single-occurrence words are checked.
        assert!(scores["protein"] < 0.0);
        assert!(scores["phytosulfokine"] < 0.0);
        // Counted six times: above it.
        assert!(scores["kinase"] > 0.0);
    }

    /// The centre is a fixed function of the token total alone: two corpora that agree on how many
    /// tokens there are, but disagree on everything else about them, still agree on this centre.
    #[test]
    fn minimum_support_centre_does_not_depend_on_the_other_words_of_the_corpus() {
        let ten_tokens_a = corpus_of(&[
            "kinase", "kinase", "kinase", "kinase", "kinase", "kinase",
            "receptor", "receptor", "protein", "phytosulfokine",
        ]);
        let ten_tokens_b = corpus_of(&[
            "x", "x", "x", "x", "x", "x", "x", "x",
            "y", "z",
        ]);
        assert_eq!(
            ten_tokens_a.centre(CENTER_AT_MINIMUM_SUPPORT),
            ten_tokens_b.centre(CENTER_AT_MINIMUM_SUPPORT)
        );
    }

    /// Fewer than two tokens total falls back to zero: there is no meaningful "twice" to centre on.
    #[test]
    fn minimum_support_centre_of_too_few_tokens_is_zero() {
        assert_eq!(0.0, Corpus::default().centre(CENTER_AT_MINIMUM_SUPPORT));
        assert_eq!(0.0, corpus_of(&["kinase"]).centre(CENTER_AT_MINIMUM_SUPPORT));
    }

    #[test]
    #[should_panic(expected = "not a valid value between zero and one")]
    fn a_quantile_outside_zero_to_one_is_a_mistake_worth_stopping_for() {
        corpus_of(&["kinase", "kinase", "receptor"]).centre(1.5);
    }

    /// The centre must depend on the SET of inverse information contents and never on the order
    /// they arrive in -- and they arrive in the order of a `HashMap`, which `RandomState` seeds
    /// afresh for every map.
    ///
    /// This is the half of the 20.08.2026 reproducibility fix that the refactor lost. It was a
    /// sort inside `word_scores_quantile`, a function this module replaced; `quantile` still sorts
    /// (in place, by necessity), but `mean` is Welford's incremental method, floating point
    /// addition is not associative, and `CENTER_AT_MEAN` -- the shipped default -- is the branch
    /// that takes the mean. A one-ULP shift in the centre is not cosmetic: the centre IS the zero crossing
    /// for word scores, so a word sitting on it changes side and the description changes with it.
    /// Measured on a `corpus-dispersion` build 02.09.2026: two runs of one binary over one input
    /// disagreed on 6 of 1215 gene families.
    ///
    /// SEPARATE CORPORA, NEVER A CLONE. A clone copies the `RandomState`, so every copy iterates
    /// identically and the test passes unsorted -- exactly the trap that shipped a test proving
    /// nothing when this was first fixed. `Corpus::of_counts` builds a fresh map each time, and
    /// Rust seeds each new map from a thread-local counter, so these thirty-two really do differ.
    #[test]
    fn the_centre_does_not_depend_on_the_order_the_words_are_iterated_in() {
        // Enough words, with counts spread widely enough, that the summands differ in the low bits
        // -- two or three words of similar frequency would sum the same in any order.
        let counts: Vec<(String, u64)> = (1..=257u64)
            .map(|i| (format!("word{:03}", i), i * i + 7))
            .collect();

        let first = of_counts(counts.clone()).centre(CENTER_AT_MEAN);
        for round in 1..32 {
            assert_eq!(
                first,
                of_counts(counts.clone()).centre(CENTER_AT_MEAN),
                "the centre moved between two corpora holding identical counts (round {round}); \
                 it is being computed over a HashMap's iteration order"
            );
        }
    }
}

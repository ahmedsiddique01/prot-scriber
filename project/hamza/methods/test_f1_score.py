"""Checks for f1_score.py. Run: py methods/test_f1_score.py"""

from f1_score import f1, hit_title, word_set


def test_report_example():
    # Week 1 report, section 3.
    ref = word_set("Receptor-like protein kinase FERONIA")
    pred = word_set("receptor protein kinase")
    assert ref == {"receptor", "kinase", "feronia"}, ref
    assert pred == {"receptor", "kinase"}, pred
    score, p, r = f1(pred, ref)
    assert p == 1.0 and abs(r - 2 / 3) < 1e-9 and abs(score - 0.8) < 1e-9


def test_filler_words_and_numbers_dropped():
    assert word_set("Putative uncharacterized protein 3 of family") == set()
    assert word_set("5'-nucleotidase domain-containing protein 3") == {"nucleotidase"}


def test_empty_prediction_scores_zero():
    assert f1(set(), {"kinase"}) == (0.0, 0.0, 0.0)


def test_hit_title():
    assert hit_title("sp|P1|ADH1_ARATH Alcohol dehydrogenase 1 OS=Arabidopsis OX=3702") == "Alcohol dehydrogenase 1"


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)

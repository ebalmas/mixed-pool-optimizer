from mixed_pool_optimizer.metrics import hamming, balance_metrics, distance_metrics, score


def make_item(name, i7, i5, weight=1.0, lib_type="10X"):
    return {"type": lib_type, "name": name, "i7": i7, "i5": i5, "weight": weight}


def test_hamming():
    assert hamming("ACGT", "ACGT") == 0
    assert hamming("ACGT", "TCGA") == 2


def test_balance_perfectly_balanced_single_cycle():
    # 4 items, one of each base at position 0 -> zero deviation there.
    items = [
        make_item("a", "ACGT", "AAAA"),
        make_item("b", "CCGT", "CCCC"),
        make_item("c", "GCGT", "GGGG"),
        make_item("d", "TCGT", "TTTT"),
    ]
    worst, sumsq, missing, rows = balance_metrics(items)
    # cycle 0 of i7 is A,C,G,T -> perfectly balanced
    cycle0 = [r for r in rows if r[0] == "i7" and r[1] == 1][0]
    assert cycle0[-1] == 0.0


def test_balance_respects_weight():
    # Two items sharing the same base at a cycle but very different weights
    # should shift the frequency away from 25% for the rare bases.
    items = [
        make_item("heavy", "AAAA", "AAAA", weight=100.0),
        make_item("light1", "CAAA", "AAAA", weight=1.0),
        make_item("light2", "GAAA", "AAAA", weight=1.0),
        make_item("light3", "TAAA", "AAAA", weight=1.0),
    ]
    worst, sumsq, missing, rows = balance_metrics(items)
    # cycle 1 (index 0) heavily dominated by A -> should be far from balanced
    cycle0 = [r for r in rows if r[0] == "i7" and r[1] == 1][0]
    assert cycle0[-1] > 0.5


def test_distance_metrics_and_score_smoke():
    items = [
        make_item("a", "AAAAAAAAAA", "AAAAAAAAAA"),
        make_item("b", "CCCCCCCCCC", "CCCCCCCCCC"),
        make_item("c", "GGGGGGGGGG", "GGGGGGGGGG"),
        make_item("d", "TTTTTTTTTT", "TTTTTTTTTT"),
    ]
    min7, min5, minc, dtotal = distance_metrics(items)
    assert min7 == 10
    val, met = score(items)
    assert isinstance(val, float)

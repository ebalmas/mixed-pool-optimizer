import pytest

from mixed_pool_optimizer.optimizer import TypePool, build_type_pools, search


def make_candidates(prefix, n, lib_type="10X"):
    bases = "ACGT"
    out = []
    for i in range(n):
        # deterministic, distinct 10bp sequences
        seq = "".join(bases[(i + k) % 4] for k in range(10))
        out.append({"type": lib_type, "name": f"{prefix}{i}", "i7": seq, "i5": seq, "weight": 1.0})
    return out


def test_type_pool_rejects_too_many_requested():
    candidates = make_candidates("c", 3)
    with pytest.raises(ValueError):
        TypePool(label="10X", candidates=candidates, n=5, fixed_names=[])


def test_type_pool_rejects_unknown_fixed_name():
    candidates = make_candidates("c", 3)
    with pytest.raises(ValueError):
        TypePool(label="10X", candidates=candidates, n=2, fixed_names=["not-here"])


def test_type_pool_rejects_duplicate_fixed_name():
    candidates = make_candidates("c", 3)
    with pytest.raises(ValueError):
        TypePool(label="10X", candidates=candidates, n=2, fixed_names=["c0", "c0"])


def test_type_pool_rejects_too_many_fixed():
    candidates = make_candidates("c", 3)
    with pytest.raises(ValueError):
        TypePool(label="10X", candidates=candidates, n=1, fixed_names=["c0", "c1"])


def test_type_pool_splits_fixed_and_free():
    candidates = make_candidates("c", 5)
    pool = TypePool(label="10X", candidates=candidates, n=3, fixed_names=["c0"])
    assert [x["name"] for x in pool.fixed] == ["c0"]
    assert pool.n_free() == 2
    assert all(x["name"] != "c0" for x in pool.free)


def test_search_end_to_end_small():
    data_by_type = {
        "10X": make_candidates("tenx", 6, "10X"),
        "PIPseq": make_candidates("pip", 4, "PIPseq"),
    }
    n_by_type = {"10X": 2, "PIPseq": 2}
    fixed_by_type = {"10X": ["tenx0"], "PIPseq": []}
    pools = build_type_pools(data_by_type, n_by_type, fixed_by_type)
    best = search(pools, iterations=200, top=5, seed=1)
    assert len(best) > 0
    val, met, items = best[0]
    assert len(items) == 4
    names = {x["name"] for x in items}
    assert "tenx0" in names  # the fixed index must always be present


def test_search_requires_at_least_two_libraries():
    data_by_type = {"10X": make_candidates("tenx", 3, "10X")}
    pools = build_type_pools(data_by_type, {"10X": 1}, {"10X": []})
    with pytest.raises(ValueError):
        search(pools, iterations=10, top=5, seed=1)

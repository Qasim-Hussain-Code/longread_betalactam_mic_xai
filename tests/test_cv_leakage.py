import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from longread_betalactam_mic_xai import phylo_splits as ps  # noqa: E402


def test_blocked_folds_never_split_a_lineage():
    y = np.array([0, 1] * 20)
    groups = np.repeat(np.arange(8), 5)
    for tr, te in ps.blocked_folds(y, groups, n_splits=4):
        assert not (set(groups[tr]) & set(groups[te])), "lineage leaked across the split"


def test_every_isolate_is_tested_once():
    y = np.array([0, 1] * 20)
    groups = np.repeat(np.arange(8), 5)
    tested = np.concatenate([te for _, te in ps.blocked_folds(y, groups, n_splits=4)])
    assert sorted(tested) == list(range(40))


def test_random_folds_do_leak_lineages():
    # this is the point of the comparison, so assert the inflated split really
    # is inflated rather than quietly identical
    y = np.array([0, 1] * 20)
    groups = np.repeat(np.arange(8), 5)
    leaked = any(
        set(groups[tr]) & set(groups[te]) for tr, te in ps.random_folds(y, n_splits=4)
    )
    assert leaked


def test_fewer_groups_than_folds_is_handled():
    y = np.array([0, 1, 0, 1, 0, 1])
    groups = np.array(["a", "a", "b", "b", "c", "c"])
    folds = ps.blocked_folds(y, groups, n_splits=5)
    assert len(folds) <= 3
    for tr, te in folds:
        assert not (set(groups[tr]) & set(groups[te]))


def test_single_class_test_folds_are_dropped():
    y = np.array([0, 0, 0, 0, 1, 1])
    folds = [(np.array([4, 5]), np.array([0, 1])), (np.array([0, 1]), np.array([4, 5]))]
    assert ps.usable_folds(folds, y) == []


def test_singleton_fraction():
    assert ps.singleton_fraction(["a", "a", "b", "b"]) == 0.0
    assert ps.singleton_fraction(["a", "b", "c", "d"]) == 1.0
    assert ps.singleton_fraction(["a", "a", "b", "c"]) == 0.5


def test_permutation_keeps_class_balance():
    y = np.array([0, 1, 1, 0, 1, 0, 1, 1])
    groups = np.array(["a"] * 4 + ["b"] * 4)
    perm = ps.permute_within(y, groups, rng=np.random.default_rng(1))
    assert perm.sum() == y.sum()
    # and keeps each block's own balance
    assert perm[:4].sum() == y[:4].sum()
    assert perm[4:].sum() == y[4:].sum()

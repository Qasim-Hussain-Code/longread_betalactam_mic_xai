# the two splits, random and blocked
# the gap between them is the leakage
import numpy as np
from sklearn.model_selection import GroupKFold, StratifiedKFold


def random_folds(y, n_splits=5, seed=0):
    # the optimistic split, for comparison only
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    return list(skf.split(np.zeros(len(y)), y))


def blocked_folds(y, groups, n_splits=5):
    # no lineage crosses the fold boundary
    groups = np.asarray(groups)
    n_groups = len(set(groups))
    if n_groups < n_splits:
        n_splits = max(2, n_groups)
    gkf = GroupKFold(n_splits=n_splits)
    return list(gkf.split(np.zeros(len(y)), y, groups=groups))


def usable_folds(folds, y, min_per_class=1):
    # drop folds with one class in test
    y = np.asarray(y)
    out = []
    for tr, te in folds:
        if len(set(y[te])) < 2:
            continue
        if min(np.bincount(y[te].astype(int), minlength=2)) < min_per_class:
            continue
        if len(set(y[tr])) < 2:
            continue
        out.append((tr, te))
    return out


def singleton_fraction(groups):
    # how much blocking can bite
    # all singletons means no blocking
    groups = list(groups)
    counts = {}
    for g in groups:
        counts[g] = counts.get(g, 0) + 1
    singles = sum(1 for g in groups if counts[g] == 1)
    return singles / len(groups) if groups else float("nan")


def permute_within(y, groups=None, rng=None):
    # shuffle labels for the negative control
    # shuffled inside the blocks
    rng = rng or np.random.default_rng()
    y = np.asarray(y)
    if groups is None:
        return rng.permutation(y)
    groups = np.asarray(groups)
    out = y.copy()
    for g in set(groups):
        idx = np.where(groups == g)[0]
        out[idx] = rng.permutation(y[idx])
    return out
